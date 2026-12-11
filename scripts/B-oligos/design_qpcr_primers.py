#!/usr/bin/env python3
"""Design RT-qPCR primer pairs for the TFEB report (human, RefSeq-anchored).

Usage (project root, interpreter .venv-plasmid, isolated mode):
    python -I scripts/B-oligos/design_qpcr_primers.py design     # candidates
    python -I scripts/B-oligos/blast_specificity.py primers      # NCBI BLAST
    python -I scripts/B-oligos/design_qpcr_primers.py finalize   # choose + verify

Assays
  * 12 endogenous genes: amplicon 70-150 bp, Tm 58-62 C, crossing at least one
    exon-exon junction; genomic product size is computed from the genomic record
    (the exon join of the genomic record must equal the RefSeq mRNA exactly).
  * TFEB-3UTR: amplicon wholly in the 3' UTR of NM_007162.3 (one exon; no intron
    to cross, so RNA-only claims need no-RT controls). Kept clear of the siRNA
    window (UTR positions >= SIRNA_WINDOW_START) so a cut site never lies inside the amplicon.
  * TFEB-CDS-shared: both primers inside CDS positions 1-1428 (present in every
    construct), pair crosses an intron; detects endogenous mRNA and the intronless transgene.
  * TFEB-junction: forward primer in the vector upstream of the TFEB start,
    reverse primer in the TFEB CDS; amplifies only the transgene.
Thermodynamics: primer3-py (SantaLucia 1998), Primer-BLAST-style salts (oligo_common.SALT).
"""

import bisect
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I removes the script directory from sys.path

import primer3

from oligo_common import (GENES, NCBI, OUT, ROOT, SALT, cds_interval, eutils, exon_blocks, fetch, find_all,
                          genomic_map, insilico_pcr, mrna_to_genomic, read_record, revcomp, sha256, write_json)

LEN_RANGE = (18, 24)
TM_RANGE = (58.0, 62.0)
GC_RANGE = (40.0, 60.0)
AMP_RANGE = (70, 150)
PAIR_TM_DIFF = 2.0
HAIRPIN_TM_MAX = 45.0
DIMER_DG_MIN = -8.0       # kcal/mol, homodimer and heterodimer
END_DG_MIN = -5.0         # kcal/mol, 3'-end stability of a dimer
JUNCTION_5P_MIN, JUNCTION_3P_MIN, JUNCTION_3P_MAX = 7, 4, 8   # Primer-BLAST defaults
MIN_GENOMIC_PRODUCT = 1000  # a pair with no junction-spanning primer must give a genomic product at least this long
SIRNA_WINDOW_START = 2001   # TFEB mRNA position (1-based) from which the 3' UTR siRNA targets are drawn
CANDIDATES_PER_ASSAY = 3

CONSTRUCT_FILES = (
    ["设计/construct.gb"]
    + [f"设计/controls-v2/{n}" for n in ("pEGFP-N1-annotated.gb", "TFEB-WT-EGFP.gb", "TFEB-S142A-EGFP.gb",
                                          "TFEB-S211A-EGFP.gb", "TFEB-S142A-S211A-EGFP.gb")]
    + [f"设计/research-v3/{n}" for n in ("TFEB-3A-EGFP.gb", "TFEB-3T-EGFP.gb", "TFEB-WT-untagged.gb",
                                          "TFEB-3A-untagged.gb", "TFEB-3T-untagged.gb")]
    + [f"设计/linker-v4/{n}" for n in ("TFEB-WT-linker.gb", "TFEB-3A-linker.gb")]
)
TFEB_VARIANTS = ["NM_007162.3", "NM_001167827", "NM_001271944", "NM_001271945", "NM_001271943"]


# ---------------------------------------------------------------- primer filters
def gc_percent(seq):
    return 100.0 * sum(seq.count(b) for b in "GC") / len(seq)


def has_bad_repeat(seq):
    """Reject runs of 4+ identical bases and dinucleotide repeats of 4+ units."""
    return bool(re.search(r"(A{4,}|C{4,}|G{4,}|T{4,})", seq) or re.search(r"(..)\1{3,}", seq))


def gc_clamp_ok(seq):
    """3' base is G/C and the last five bases hold 1-3 G/C."""
    n = sum(seq[-5:].count(b) for b in "GC")
    return seq[-1] in "GC" and 1 <= n <= 3


def thermo(seq):
    hp = primer3.calc_hairpin(seq, **SALT)
    hd = primer3.calc_homodimer(seq, **SALT)
    end = primer3.calc_end_stability(seq, seq, **SALT)
    return dict(hairpin_tm=round(hp.tm, 2) if hp.structure_found else None,
                homodimer_dg=round(hd.dg / 1000, 2), homodimer_end_dg=round(end.dg / 1000, 2))


def thermo_ok(th):
    return ((th["hairpin_tm"] is None or th["hairpin_tm"] < HAIRPIN_TM_MAX)
            and th["homodimer_dg"] > DIMER_DG_MIN and th["homodimer_end_dg"] > END_DG_MIN)


def enumerate_primers(seq, lo=0, hi=None):
    """All acceptable primers whose footprint lies in seq[lo:hi] (0-based, end exclusive)."""
    hi = len(seq) if hi is None else hi
    fwd, rev = [], []
    for length in range(LEN_RANGE[0], LEN_RANGE[1] + 1):
        for start in range(lo, hi - length + 1):
            site = seq[start:start + length]
            if set(site) - set("ACGT"):
                continue
            gc = gc_percent(site)
            if not GC_RANGE[0] <= gc <= GC_RANGE[1]:
                continue
            tm = primer3.calc_tm(site, **SALT)
            if not TM_RANGE[0] <= tm <= TM_RANGE[1]:
                continue
            for strand, primer in (("+", site), ("-", revcomp(site))):
                if not gc_clamp_ok(primer) or has_bad_repeat(primer):
                    continue
                th = thermo(primer)
                if not thermo_ok(th):
                    continue
                item = dict(seq=primer, strand=strand, start=start, end=start + length, length=length,
                            tm=round(tm, 2), gc=round(gc, 1), **th)
                (fwd if strand == "+" else rev).append(item)
    return fwd, rev


def unique_in(seq, primer):
    """Primer (and its 3' 12-mer) bind exactly once on either strand of seq."""
    count = len(find_all(seq, primer)) + len(find_all(seq, revcomp(primer)))
    tail = primer[-12:]
    tail_count = len(find_all(seq, tail)) + len(find_all(seq, revcomp(tail)))
    return count == 1 and tail_count == 1


def junction_overlap(exons, start, end, strand):
    """(5'-side nt, 3'-side nt) if the footprint spans exactly one exon junction, else None."""
    junctions = [b for _, b in exons[:-1] if start < b < end]
    if len(junctions) != 1:
        return None
    j = junctions[0]
    left, right = j - start, end - j
    return (left, right) if strand == "+" else (right, left)


def junction_ok(span):
    return span[0] >= JUNCTION_5P_MIN and JUNCTION_3P_MIN <= span[1] <= JUNCTION_3P_MAX


def pair_dimers(f, r):
    het = primer3.calc_heterodimer(f["seq"], r["seq"], **SALT)
    e1 = primer3.calc_end_stability(f["seq"], r["seq"], **SALT)
    e2 = primer3.calc_end_stability(r["seq"], f["seq"], **SALT)
    return round(het.dg / 1000, 2), round(min(e1.dg, e2.dg) / 1000, 2)


def pair_ok_thermo(f, r):
    het, cross = pair_dimers(f, r)
    return het > DIMER_DG_MIN and cross > END_DG_MIN, het, cross


def iter_pairs(fwd, rev):
    """Yield (f, r) with amplicon size inside AMP_RANGE, forward upstream of reverse."""
    rev_sorted = sorted(rev, key=lambda x: x["end"])
    ends = [x["end"] for x in rev_sorted]
    for f in fwd:
        i = bisect.bisect_left(ends, f["start"] + AMP_RANGE[0])
        j = bisect.bisect_right(ends, f["start"] + AMP_RANGE[1])
        for r in rev_sorted[i:j]:
            if r["start"] > f["end"]:  # primers must not overlap
                yield f, r


def diverse_top(pairs, n=CANDIDATES_PER_ASSAY):
    """Best n pairs, preferring ones whose primer footprints do not overlap earlier choices.

    A second pass fills any remaining slots with pairs that merely differ in both
    primer sequences, so every assay keeps as many fallbacks as the region allows.
    """
    def overlaps(a, b):
        return a["start"] < b["end"] and b["start"] < a["end"]

    chosen = []
    for strict in (True, False):
        for p in pairs:
            if len(chosen) == n:
                break
            if p in chosen:
                continue
            if strict:
                clash = any(overlaps(p["forward"], c["forward"]) or overlaps(p["reverse"], c["reverse"]) for c in chosen)
            else:
                clash = any(p["forward"]["seq"] == c["forward"]["seq"] or p["reverse"]["seq"] == c["reverse"]["seq"]
                            for c in chosen)
            if not clash:
                chosen.append(p)
    return chosen


def base_score(f, r, size):
    return (abs(f["tm"] - 60) + abs(r["tm"] - 60) + abs(f["tm"] - r["tm"]) + abs(size - 100) / 20.0)


def pack(f, r, size, record, score, extra):
    het, cross = pair_dimers(f, r)
    amplicon = str(record.seq).upper()[f["start"]:r["end"]]
    assert amplicon.startswith(f["seq"]) and revcomp(amplicon).startswith(r["seq"])
    out = dict(forward=f, reverse=r, amplicon_bp=size, amplicon=amplicon, heterodimer_dg=het, cross_end_dg=cross,
               score=round(score, 3), **extra)
    return out


# ---------------------------------------------------------------- endogenous genes
def design_endogenous(symbol, accession):
    record = read_record(fetch(accession))
    seq = str(record.seq).upper()
    exons = exon_blocks(record)
    cds = cds_interval(record)
    genomic, parts, offset = genomic_map(symbol, record)
    fwd, rev = enumerate_primers(seq)
    fwd = [x for x in fwd if unique_in(seq, x["seq"])]
    rev = [x for x in rev if unique_in(seq, x["seq"])]
    pairs, rejected = [], dict(no_junction=0, thermo=0, tm_diff=0, genomic_short=0, bad_anchor=0)
    for f, r in iter_pairs(fwd, rev):
        size = r["end"] - f["start"]
        if abs(f["tm"] - r["tm"]) > PAIR_TM_DIFF:
            rejected["tm_diff"] += 1
            continue
        if not any(f["start"] < b < r["end"] for _, b in exons[:-1]):
            rejected["no_junction"] += 1
            continue
        fj = junction_overlap(exons, f["start"], f["end"], "+")
        rj = junction_overlap(exons, r["start"], r["end"], "-")
        spans = [x for x in (fj, rj) if x]
        # A primer that contains a junction must anchor Primer-BLAST-style on both sides;
        # a primer that crosses two junctions is not accepted.
        multi = any(len([b for _, b in exons[:-1] if p["start"] < b < p["end"]]) > 1 for p in (f, r))
        if multi or any(not junction_ok(s) for s in spans):
            rejected["bad_anchor"] += 1
            continue
        genomic_product = None
        if not spans:
            try:
                g1 = mrna_to_genomic(parts, f["start"], offset)
                g2 = mrna_to_genomic(parts, r["end"] - 1, offset)
            except ValueError:  # footprint in an unaligned terminal base: no genomic site to size
                rejected["genomic_short"] += 1
                continue
            genomic_product = abs(g2 - g1) + 1
            if genomic_product < MIN_GENOMIC_PRODUCT:
                rejected["genomic_short"] += 1
                continue
        ok, _, _ = pair_ok_thermo(f, r)
        if not ok:
            rejected["thermo"] += 1
            continue
        in_cds = f["start"] >= cds[0] and r["end"] <= cds[1]
        score = base_score(f, r, size) - (0.5 if spans else 0.0) + (0.0 if in_cds else 0.5)
        pairs.append(pack(f, r, size, record, score, dict(
            forward_junction=fj, reverse_junction=rj, spans_junction=bool(spans), genomic_product_bp=genomic_product,
            junctions_in_amplicon=sum(1 for _, b in exons[:-1] if f["start"] < b < r["end"]), in_cds=in_cds,
            f_exon=next(i for i, (a, b) in enumerate(exons, 1) if a <= f["start"] < b),
            r_exon=next(i for i, (a, b) in enumerate(exons, 1) if a <= r["end"] - 1 < b))))
    pairs.sort(key=lambda p: p["score"])
    return dict(symbol=symbol, accession=record.id, mrna_nt=len(seq), n_forward=len(fwd), n_reverse=len(rev),
                n_pairs=len(pairs), rejected=rejected, candidates=diverse_top(pairs))


# ---------------------------------------------------------------- TFEB assays
def tfeb_templates():
    recs = {}
    for acc in TFEB_VARIANTS:
        rec = read_record(fetch(acc))
        recs[rec.id] = rec
    return recs


def run_pcr_panel(fwd, rev):
    """Exact in-silico PCR of a pair against every TFEB variant and every construct file."""
    panel = {}
    for acc, rec in tfeb_templates().items():
        prods = insilico_pcr(str(rec.seq).upper(), fwd, rev)
        panel[acc] = [dict(start_1based=s + 1, end=e, bp=e - s) for s, e, _ in prods]
    for rel in CONSTRUCT_FILES:
        rec = read_record(ROOT / rel)
        seq = str(rec.seq).upper()
        prods = insilico_pcr(seq, fwd, rev)
        panel[rel] = [dict(start_1based=s + 1, end=e, bp=e - s) for s, e, _ in prods]
        # a primer pair could also amplify across the circular origin; also test the wrapped sequence
        wrapped = insilico_pcr(seq + seq[:300], fwd, rev)
        assert len(wrapped) == len(prods), (rel, "product across the circular origin")
    return panel


def design_tfeb_3utr():
    record = read_record(fetch("NM_007162.3"))
    seq = str(record.seq).upper()
    cds = cds_interval(record)
    utr_start = cds[1]                      # 0-based; mRNA positions 1734.. (1-based) are 3' UTR
    lo, hi = utr_start + 7, SIRNA_WINDOW_START - 1   # stay off the stop-codon region; stop before the siRNA window
    fwd, rev = enumerate_primers(seq, lo, hi)
    fwd = [x for x in fwd if unique_in(seq, x["seq"])]
    rev = [x for x in rev if unique_in(seq, x["seq"])]
    pairs = []
    for f, r in iter_pairs(fwd, rev):
        size = r["end"] - f["start"]
        if abs(f["tm"] - r["tm"]) > PAIR_TM_DIFF:
            continue
        ok, _, _ = pair_ok_thermo(f, r)
        if not ok:
            continue
        pairs.append(pack(f, r, size, record, base_score(f, r, size), dict(
            region="3' UTR of NM_007162.3 (single exon)", genomic_product_bp=None, spans_junction=False)))
    pairs.sort(key=lambda p: p["score"])
    # Keep only pairs present in all five RefSeq TFEB variants and absent from every construct.
    kept = []
    for p in pairs:
        panel = run_pcr_panel(p["forward"]["seq"], p["reverse"]["seq"])
        variants_hit = [a for a in panel if a.startswith("NM_") and len(panel[a]) == 1]
        constructs_hit = [a for a in panel if not a.startswith("NM_") and panel[a]]
        if len(variants_hit) == len(TFEB_VARIANTS) and not constructs_hit and all(
                panel[a][0]["bp"] == p["amplicon_bp"] for a in variants_hit):
            p["insilico_panel"] = panel
            kept.append(p)
        if len(diverse_top(kept)) == CANDIDATES_PER_ASSAY:
            break
    return dict(symbol="TFEB-3UTR", accession="NM_007162.3", n_pairs=len(pairs), candidates=diverse_top(kept))


def design_tfeb_cds_shared():
    record = read_record(fetch("NM_007162.3"))
    seq = str(record.seq).upper()
    exons = exon_blocks(record)
    cds = cds_interval(record)
    _, parts, offset = genomic_map("TFEB", record)
    lo, hi = cds[0], cds[0] + 1428            # TFEB CDS without its stop codon: the part shared by every construct
    fwd, rev = enumerate_primers(seq, lo, hi)
    fwd = [x for x in fwd if unique_in(seq, x["seq"])]
    rev = [x for x in rev if unique_in(seq, x["seq"])]
    pairs = []
    for f, r in iter_pairs(fwd, rev):
        size = r["end"] - f["start"]
        if abs(f["tm"] - r["tm"]) > PAIR_TM_DIFF or not any(f["start"] < b < r["end"] for _, b in exons[:-1]):
            continue
        fj = junction_overlap(exons, f["start"], f["end"], "+")
        rj = junction_overlap(exons, r["start"], r["end"], "-")
        spans = [x for x in (fj, rj) if x]
        multi = any(len([b for _, b in exons[:-1] if p["start"] < b < p["end"]]) > 1 for p in (f, r))
        if multi or any(not junction_ok(s) for s in spans):
            continue
        genomic_product = None
        if not spans:
            genomic_product = abs(mrna_to_genomic(parts, r["end"] - 1, offset) - mrna_to_genomic(parts, f["start"], offset)) + 1
            if genomic_product < MIN_GENOMIC_PRODUCT:
                continue
        ok, _, _ = pair_ok_thermo(f, r)
        if not ok:
            continue
        pairs.append(pack(f, r, size, record, base_score(f, r, size) - (0.5 if spans else 0.0), dict(
            region="TFEB CDS (shared with every construct)", genomic_product_bp=genomic_product,
            spans_junction=bool(spans), forward_junction=fj, reverse_junction=rj)))
    pairs.sort(key=lambda p: p["score"])
    kept = []
    for p in pairs[:400]:
        panel = run_pcr_panel(p["forward"]["seq"], p["reverse"]["seq"])
        # Detects the transgene in every construct that carries TFEB, and the endogenous v1 mRNA;
        # never the EGFP-only parental vector.
        tfeb_constructs = [a for a in panel if not a.startswith("NM_") and "pEGFP-N1-annotated" not in a]
        cons_ok = all(len(panel[a]) == 1 and panel[a][0]["bp"] == p["amplicon_bp"] for a in tfeb_constructs)
        parental_clear = not panel["设计/controls-v2/pEGFP-N1-annotated.gb"]
        v1 = panel["NM_007162.3"]
        if cons_ok and parental_clear and len(v1) == 1:
            p["insilico_panel"] = panel
            p["variants_detected_same_size"] = sorted(a for a in panel if a.startswith("NM_")
                                                       and len(panel[a]) == 1 and panel[a][0]["bp"] == p["amplicon_bp"])
            kept.append(p)
    # Prefer pairs that detect all five variants (annotated differences in exon content), then score.
    kept.sort(key=lambda p: (-len(p["variants_detected_same_size"]), p["score"]))
    return dict(symbol="TFEB-CDS-shared", accession="NM_007162.3", n_pairs=len(pairs), candidates=diverse_top(kept))


def design_tfeb_junction():
    construct = read_record(ROOT / "设计/construct.gb")
    seq = str(construct.seq).upper()
    atg = seq.find("ATGGCGTCACGCATAGGGTTGC")      # TFEB start; the designed 22-nt annealing segment
    assert atg == 630 and seq.count("ATGGCGTCACGCATAGGGTTGC") == 1   # 631 in 1-based coordinates
    hindiii = seq.find("AAGCTT")
    assert hindiii == 621                                           # 622 in 1-based coordinates
    fwd, _ = enumerate_primers(seq, 420, hindiii)            # vector side: end of CMV + retained MCS, before HindIII
    _, rev = enumerate_primers(seq, atg, atg + 120)          # TFEB CDS start region
    fwd = [x for x in fwd if unique_in(seq, x["seq"])]
    rev = [x for x in rev if unique_in(seq, x["seq"])]
    pairs = []
    for f, r in iter_pairs(fwd, rev):
        size = r["end"] - f["start"]
        if abs(f["tm"] - r["tm"]) > PAIR_TM_DIFF:
            continue
        ok, _, _ = pair_ok_thermo(f, r)
        if not ok:
            continue
        pairs.append(pack(f, r, size, construct, base_score(f, r, size), dict(
            region="CMV/MCS vector side to TFEB CDS 5' end", genomic_product_bp=None, spans_junction=True)))
    pairs.sort(key=lambda p: p["score"])
    kept = []
    for p in pairs[:300]:
        panel = run_pcr_panel(p["forward"]["seq"], p["reverse"]["seq"])
        endogenous_clear = all(not panel[a] for a in panel if a.startswith("NM_"))
        parental_clear = not panel["设计/controls-v2/pEGFP-N1-annotated.gb"]
        cons = [a for a in panel if not a.startswith("NM_") and "pEGFP-N1-annotated" not in a]
        same = all(len(panel[a]) == 1 and panel[a][0]["bp"] == p["amplicon_bp"] for a in cons)
        if endogenous_clear and parental_clear and same:
            p["insilico_panel"] = panel
            kept.append(p)
    return dict(symbol="TFEB-junction", accession="设计/construct.gb", n_pairs=len(pairs), candidates=diverse_top(kept))


# ---------------------------------------------------------------- driver
def blast_passes(assay, entry, amplicon_bp):
    """BLAST acceptance: target-gene product of the designed size and no other predicted product.

    TFEB-junction targets a vector junction, so it must give no product on any
    human RefSeq RNA at all.
    """
    if assay == "TFEB-junction":
        return not entry["on_target_products"] and not entry["off_target_products"]
    sizes = {p["size"] for p in entry["on_target_products"]}
    return amplicon_bp in sizes and not entry["off_target_products"]


def describe_span(c):
    """One-line statement of what the pair spans (from the exon annotation)."""
    if c.get("region") and "3' UTR" in c["region"]:
        return "3' UTR of NM_007162.3 (single exon; no intron to span)"
    if c.get("region", "").startswith("CMV/MCS"):
        return ("forward primer in the vector (retained MCS, upstream of HindIII); reverse primer in the TFEB CDS; "
                "the amplicon crosses the HindIII-ACC-ATG vector-insert junction")
    parts = []
    for tag, key in (("forward", "forward_junction"), ("reverse", "reverse_junction")):
        j = c.get(key)
        if j:
            parts.append(f"{tag} primer spans an exon-exon junction ({j[0]} nt on its 5' side, {j[1]} nt on its 3' side)")
    if not parts:
        parts.append("primers in different exons")
    if c.get("genomic_product_bp"):
        parts.append(f"genomic product {c['genomic_product_bp']} bp")
    return "; ".join(parts)


def cmd_finalize():
    candidates = json.loads((OUT / "qpcr-candidates.json").read_text(encoding="utf-8"))
    blast = json.loads((OUT / "blast" / "primer-specificity.json").read_text(encoding="utf-8"))
    rows, notes = [], {}
    for assay, info in candidates["assays"].items():
        entries = {e["candidate"]: e for e in blast["assays"][assay]}
        chosen = None
        for i, c in enumerate(info["candidates"], 1):
            e = entries[i]
            assert e["forward"] == c["forward"]["seq"] and e["reverse"] == c["reverse"]["seq"], (assay, i)
            if blast_passes(assay, e, c["amplicon_bp"]):
                chosen = (i, c, e)
                break
        if chosen is None:
            notes[assay] = "no candidate passed BLAST; design must be rerun with new candidates"
            continue
        i, c, e = chosen
        detected = sorted({(p["accession"], p["size"]) for p in e["on_target_products"]})
        rows.append(dict(
            assay_id=assay, gene=assay.split("-")[0] if assay.startswith("TFEB") else assay,
            template=info["accession"], candidate_rank=i,
            forward_5to3=c["forward"]["seq"], reverse_5to3=c["reverse"]["seq"],
            forward_nt=c["forward"]["length"], reverse_nt=c["reverse"]["length"],
            forward_tm_C=c["forward"]["tm"], reverse_tm_C=c["reverse"]["tm"],
            forward_gc_pct=c["forward"]["gc"], reverse_gc_pct=c["reverse"]["gc"],
            amplicon_bp=c["amplicon_bp"], forward_pos_1based=c["forward"]["start"] + 1,
            reverse_pos_1based=c["reverse"]["end"], spans=describe_span(c),
            genomic_product_bp=c.get("genomic_product_bp") or "",
            blast_on_target="; ".join(f"{a}:{s}" for a, s in detected) or "none",
            blast_off_target=len(e["off_target_products"]),
            status="designed in silico; BLAST-screened; not tested at the bench"))
    cols = list(rows[0].keys())
    with (OUT / "qpcr_primers.tsv").open("w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in cols) + "\n")
    write_json(OUT / "qpcr-selection.json", dict(chosen=rows, notes=notes))
    print(f"{len(rows)} assays selected; unresolved: {notes or 'none'}")


def cmd_design():
    OUT.mkdir(parents=True, exist_ok=True)
    result = {"created_utc": datetime.now(timezone.utc).isoformat(), "assays": {}}
    for symbol, accession in GENES.items():
        if symbol == "TFEB":
            continue
        print("designing", symbol, flush=True)
        result["assays"][symbol] = design_endogenous(symbol, accession)
        r0 = result["assays"][symbol]
        print(f"  {r0['accession']}: {r0['n_pairs']} pairs, {len(r0['candidates'])} kept, rejected {r0['rejected']}", flush=True)
    for name, func in (("TFEB-3UTR", design_tfeb_3utr), ("TFEB-CDS-shared", design_tfeb_cds_shared),
                       ("TFEB-junction", design_tfeb_junction)):
        print("designing", name, flush=True)
        result["assays"][name] = func()
        print(f"  {result['assays'][name]['n_pairs']} pairs, {len(result['assays'][name]['candidates'])} kept", flush=True)
    result["parameters"] = dict(length=LEN_RANGE, tm=TM_RANGE, gc=GC_RANGE, amplicon=AMP_RANGE, pair_tm_diff=PAIR_TM_DIFF,
                                hairpin_tm_max=HAIRPIN_TM_MAX, dimer_dg_min=DIMER_DG_MIN, end_dg_min=END_DG_MIN,
                                junction_anchor=(JUNCTION_5P_MIN, JUNCTION_3P_MIN, JUNCTION_3P_MAX),
                                min_genomic_product=MIN_GENOMIC_PRODUCT, salt=SALT, sirna_window_start=SIRNA_WINDOW_START,
                                primer3_py=primer3.__version__)
    write_json(OUT / "qpcr-candidates.json", result)
    print("wrote", OUT / "qpcr-candidates.json")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "design"
    if mode == "design":
        cmd_design()
    elif mode == "finalize":
        cmd_finalize()
    else:
        raise SystemExit(__doc__)
