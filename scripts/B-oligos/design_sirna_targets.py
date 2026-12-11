#!/usr/bin/env python3
"""Computational siRNA target selection for the TFEB report (human RefSeq 3' UTRs).

Usage (project root, interpreter .venv-plasmid, isolated mode):
    python -I scripts/B-oligos/design_sirna_targets.py design      # ranked candidates
    python -I scripts/B-oligos/blast_specificity.py sirna          # NCBI BLAST
    python -I scripts/B-oligos/design_sirna_targets.py finalize    # pick two per gene

All sequences are COMPUTATIONALLY DESIGNED and NOT experimentally validated.
Targets lie in the 3' UTR so a coding-only rescue cDNA is resistant by construction.

Hard filters on the 19-nt target (mRNA sense, DNA letters)
  * GC 30-52 % (TFEB: up to 60 %, tier 5, because its 3' UTR is GC-rich); no run of 4+ identical bases (AAAA, CCCC, GGGG, TTTT); no run of 4+ G/C;
    no stretch of more than 9 G/C; no hairpin (sense strand, primer3 Tm < 20 C);
  * guide 5' end A/U (target position 19 is A/T); Ui-Tei tiers: tier 1 also needs position 1 G/C
    (sense 5' end) and >= 4 A/T among positions 13-19; tier 2 needs >= 3 A/T there; tier 3 neither;
  * binds exactly once in its own RefSeq record, and (TFEB only) is present in all five
    RefSeq TFEB variants and occurs on neither strand of any construct (the transgene
    is coding-only);
  * lies outside every qPCR amplicon candidate of the same gene.
Ranking: Ui-Tei tier, then Reynolds-style score (8 criteria), then position. Candidates are >= 40 nt apart (19 nt, i.e. non-overlapping, for RPTOR and TFE3, and every site for TFEB, whose 3' UTRs gave few BLAST-clean sites).
"""

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I removes the script directory from sys.path

import primer3

from oligo_common import (GENES, OUT, ROOT, SALT, cds_interval, fetch, find_all, read_record, revcomp, sha256,
                          write_json)
from design_qpcr_primers import CONSTRUCT_FILES, TFEB_VARIANTS

SIRNA_GENES = ["TFEB", "RPTOR", "RICTOR", "PRKAA1", "PRKAA2", "TFE3"]
CANDIDATES_PER_GENE = {"TFEB": 40, "RPTOR": 40, "TFE3": 40}   # genes whose 3' UTR gave few BLAST-clean sites
DEFAULT_CANDIDATES = 24
MIN_SPACING = {"RPTOR": 19, "TFE3": 19, "TFEB": 1}   # nt between candidate starts; default below
DEFAULT_SPACING = 40
UTR_SKIP = 20         # skip the first nt of the 3' UTR (stop-codon neighbourhood)
POLYA_SKIP = 40       # skip the last nt of the transcript (poly(A) region)


def gc_percent(seq):
    return 100.0 * sum(seq.count(b) for b in "GC") / len(seq)


def longest_gc_stretch(seq):
    best = run = 0
    for b in seq:
        run = run + 1 if b in "GC" else 0
        best = max(best, run)
    return best


def reynolds_score(t):
    """Eight Reynolds-style criteria on the 19-nt sense target (1-based positions)."""
    gc = gc_percent(t)
    hairpin = primer3.calc_hairpin(t, **SALT)
    score = 0
    score += 30 <= gc <= 52
    score += sum(1 for b in t[14:19] if b in "AT") >= 3          # >= 3 A/U at 15-19
    score += not (hairpin.structure_found and hairpin.tm >= 20)    # no internal repeat/hairpin
    score += t[18] == "A"                                          # A at 19
    score += t[2] == "A"                                           # A at 3
    score += t[9] == "T"                                           # U at 10
    score += t[18] not in "GC"                                     # not G/C at 19
    score += t[12] != "G"                                          # not G at 13
    return int(score)


RELAX_GC_FOR = {"TFEB"}   # its 3' UTR is GC-rich: only 14 of ~540 sites have GC <= 52 %
GC_RELAXED_MAX = 60.0


def rule_tier(t, symbol=None):
    """0 if a hard filter fails, else 1 (all Ui-Tei rules), 2, 3 (relaxed) or 4 (minimal).

    Hard: GC 30-52 %, no 4-runs, no G/C stretch >= 4, no hairpin (Tm < 20 C). With guide 5' end
    A/U (target position 19 is A/T): tier 1 adds sense 5' G/C (position 1) and >= 4 A/T in 13-19,
    tier 2 needs >= 3 A/T in 13-19, tier 3 neither. Tier 4 drops the guide-5' A/U requirement and is
    used only to widen the pool when a 3' UTR has few sites. Tier 5 (only for genes in RELAX_GC_FOR)
    allows GC 52-60 % and G/C stretches up to 5. BLAST is the decisive gate.
    """
    gc = gc_percent(t)
    if any(run in t for run in ("AAAA", "CCCC", "GGGG", "TTTT")):
        return 0
    relaxed = symbol in RELAX_GC_FOR and 52.0 < gc <= GC_RELAXED_MAX
    if not (30.0 <= gc <= 52.0 or relaxed):
        return 0
    if longest_gc_stretch(t) >= (6 if relaxed else 4):
        return 0
    hairpin = primer3.calc_hairpin(t, **SALT)
    if hairpin.structure_found and hairpin.tm >= 20:
        return 0
    if relaxed:
        return 5            # GC 52-60 %: used only for genes listed in RELAX_GC_FOR
    if t[18] not in "AT":
        return 4
    at = sum(1 for b in t[12:19] if b in "AT")
    if t[0] in "GC" and at >= 4:
        return 1
    return 2 if at >= 3 else 3


def exclusion_zones(symbol):
    """mRNA intervals (0-based) of every qPCR amplicon candidate of this gene."""
    path = OUT / "qpcr-candidates.json"
    if not path.exists():
        return []
    assays = json.loads(path.read_text(encoding="utf-8"))["assays"]
    zones = []
    for name, info in assays.items():
        if name == symbol or (symbol == "TFEB" and name in ("TFEB-3UTR", "TFEB-CDS-shared")):
            zones += [(c["forward"]["start"], c["reverse"]["end"]) for c in info["candidates"]]
    return zones


def design_gene(symbol):
    record = read_record(fetch(GENES[symbol]))
    seq = str(record.seq).upper()
    cds = cds_interval(record)
    lo = cds[1] + UTR_SKIP
    hi = len(seq) - POLYA_SKIP
    zones = exclusion_zones(symbol)
    if symbol == "TFEB":
        variants = {a: str(read_record(fetch(a)).seq).upper() for a in TFEB_VARIANTS}
        constructs = {rel: str(read_record(ROOT / rel).seq).upper() for rel in CONSTRUCT_FILES}
    found = []
    for start in range(lo, hi - 19 + 1):
        t = seq[start:start + 19]
        tier = rule_tier(t, symbol)
        if not tier:
            continue
        if any(start < b and a < start + 19 for a, b in zones):
            continue
        if len(find_all(seq, t)) != 1 or find_all(seq, revcomp(t)):
            continue
        if symbol == "TFEB":
            if any(len(find_all(v, t)) != 1 for v in variants.values()):
                continue
            if any(find_all(c, t) or find_all(c, revcomp(t)) for c in constructs.values()):
                continue
        found.append(dict(start=start, target19=t, gc=round(gc_percent(t), 1), reynolds=reynolds_score(t), tier=tier))
    found.sort(key=lambda c: (c["tier"], -c["reynolds"], c["start"]))
    chosen = []
    spacing = MIN_SPACING.get(symbol, DEFAULT_SPACING)
    cap = CANDIDATES_PER_GENE.get(symbol, DEFAULT_CANDIDATES)
    for c in found:
        if all(abs(c["start"] - d["start"]) >= spacing for d in chosen):
            chosen.append(c)
        if len(chosen) == cap:
            break
    utr_len = len(seq) - cds[1]
    for i, c in enumerate(chosen, 1):
        c["id"] = f"si{symbol}-{i}"
        c["mrna_start_1based"] = c["start"] + 1
        c["mrna_end_1based"] = c["start"] + 19
        c["utr_start_1based"] = c["start"] - cds[1] + 1
        c["region"] = "3' UTR"
        c["sense_5to3"] = c["target19"].replace("T", "U") + "dTdT"
        c["antisense_5to3"] = revcomp(c["target19"]).replace("T", "U") + "dTdT"
    return dict(symbol=symbol, accession=record.id, cds_1based=[cds[0] + 1, cds[1]], utr_nt=utr_len,
                n_passing=len(found), candidates=chosen)


def cmd_design():
    out = dict(created_utc=datetime.now(timezone.utc).isoformat(), genes={}, primer3_py=primer3.__version__,
               rules=__doc__)
    for symbol in SIRNA_GENES:
        out["genes"][symbol] = design_gene(symbol)
        g = out["genes"][symbol]
        print(symbol, g["accession"], "3'UTR", g["utr_nt"], "passing", g["n_passing"], "kept", len(g["candidates"]))
    write_json(OUT / "sirna-candidates.json", out)


def cmd_finalize():
    """Pick two non-overlapping targets per gene, fewest BLAST flags first, and write sirna_targets.tsv.

    Order: guide-strand flags, then passenger-strand flags, then Ui-Tei tier, Reynolds score, position.
    A target with residual guide flags is kept only when fewer than two clean, non-overlapping
    candidates exist; its flags are written to the table.
    """
    candidates = json.loads((OUT / "sirna-candidates.json").read_text(encoding="utf-8"))
    blast = json.loads((OUT / "blast" / "sirna-specificity.json").read_text(encoding="utf-8"))
    rows, unresolved = [], {}
    for symbol, info in candidates["genes"].items():
        pool = []
        for c in info["candidates"]:
            b = blast["targets"][c["id"]]
            assert b["target19"] == c["target19"]
            if b["own_gene_transcripts"] < 1:
                continue            # BLAST must recover the intended gene
            pool.append((len(b["off_target_flags"]), len(b["passenger_flags"]), c["tier"], -c["reynolds"], c["start"], c, b))
        pool.sort(key=lambda x: x[:5])
        picked = []
        for item in pool:
            if any(abs(item[5]["start"] - p[5]["start"]) < 19 for p in picked):
                continue
            picked.append(item)
            if len(picked) == 2:
                break
        if len(picked) < 2:
            unresolved[symbol] = f"only {len(picked)} candidates available"
        for n, (nflag, npass, tier, _, _, c, b) in enumerate(sorted(picked, key=lambda x: x[5]["start"]), 1):
            residual = "; ".join(f"{f['gene']} {f['accession']} {f['identities']}/19 ({f['rule']})" for f in b["off_target_flags"])
            rows.append(dict(
                id=f"si{symbol}-{n}", candidate_id=c["id"], gene=symbol, refseq=info["accession"], region=c["region"],
                mrna_start_1based=c["mrna_start_1based"], mrna_end_1based=c["mrna_end_1based"],
                utr_start_1based=c["utr_start_1based"], target19_5to3_DNA=c["target19"], sense_5to3=c["sense_5to3"],
                antisense_5to3=c["antisense_5to3"], gc_pct=c["gc"], ui_tei_tier=tier, reynolds_score=c["reynolds"],
                own_gene_transcripts_in_blast=b["own_gene_transcripts"], blast_guide_flags=nflag,
                blast_passenger_flags=npass, residual_guide_flags=residual or "none",
                note=("present once in all five RefSeq TFEB variants; absent from every construct; " if symbol == "TFEB" else "")
                     + "computationally designed; not experimentally validated"))
    rows.append(dict(id="siNC", candidate_id="", gene="control", refseq="", region="", mrna_start_1based="",
                     mrna_end_1based="", utr_start_1based="", target19_5to3_DNA="", sense_5to3="", antisense_5to3="",
                     gc_pct="", ui_tei_tier="", reynolds_score="", own_gene_transcripts_in_blast="",
                     blast_guide_flags="", blast_passenger_flags="", residual_guide_flags="",
                     note="non-targeting control duplex from the vendor, with a datasheet sequence checked against "
                          "human RefSeq RNA before use; no sequence is specified here"))
    cols = list(rows[0].keys())
    with (OUT / "sirna_targets.tsv").open("w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in cols) + "\n")
    write_json(OUT / "sirna-selection.json", dict(chosen=rows, unresolved=unresolved))
    print(f"{len(rows) - 1} siRNA targets selected; unresolved: {unresolved or 'none'}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "design":
        cmd_design()
    elif mode == "finalize":
        cmd_finalize()
    else:
        raise SystemExit(__doc__)
