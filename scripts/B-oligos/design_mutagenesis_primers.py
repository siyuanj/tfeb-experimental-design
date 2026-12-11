#!/usr/bin/env python3
"""Design back-to-back Q5 site-directed mutagenesis primers and verify them by simulation.

Run from the repository root with the shared plasmid interpreter, for example
    "/Volumes/Work/课程/10-18 分子生物学实验/.venv-plasmid/bin/python" -I scripts/B-oligos/design_mutagenesis_primers.py

Design rule (back-to-back, whole-plasmid PCR followed by kinase-ligase-DpnI
treatment): the 5' end of the forward primer is the first edited base, the
reverse primer ends (5') at the base before it, and the two primers do not
overlap. The forward primer carries the edited bases (and up to 12 matching flank bases) at its 5' end.
Every edit is defined on the accepted WT fusion (pEGFP-N1-TFEB-Bv1, 6,134 bp).
Each primer is then amplified in silico on its template; the circularised
product must be identical (up to rotation and strand) to the independently
built construct file in the design record.

This is a computational design check. No primer has been tested in the lab.
"""

import hashlib
import json
import re
import sys
from pathlib import Path

import primer3
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "设计/oligos-v5"
# Same Tm model as the cloning primers in the report (Q5 conditions).
TM_CONDITIONS = dict(mv_conc=50.0, dv_conc=2.0, dntp_conc=0.8, dna_conc=500.0)
TM_WINDOW = (64.0, 74.0)      # annealing-segment Tm; the PCR annealing step is 65 C with a 62/65/68 C fallback
TM_OPTIMUM = 68.0
ANNEAL_LEN = (18, 32)
GC_MAX = 80.0                  # template is GC-rich around the C-terminal cluster
STRUCTURE_TM_MAX = 60.0        # hairpin/homodimer must melt >= 5 C below the annealing step
MAX_FLANK = 12                 # matching bases allowed 5' of the first edited base

GB = {
    "WT-EGFP": "设计/construct.gb",
    "S142A-EGFP": "设计/controls-v2/TFEB-S142A-EGFP.gb",
    "S211A-EGFP": "设计/controls-v2/TFEB-S211A-EGFP.gb",
    "S142A-S211A-EGFP": "设计/controls-v2/TFEB-S142A-S211A-EGFP.gb",
    "3A-EGFP": "设计/research-v3/TFEB-3A-EGFP.gb",
    "3T-EGFP": "设计/research-v3/TFEB-3T-EGFP.gb",
    "WT-untagged": "设计/research-v3/TFEB-WT-untagged.gb",
    "3A-untagged": "设计/research-v3/TFEB-3A-untagged.gb",
    "3T-untagged": "设计/research-v3/TFEB-3T-untagged.gb",
    "WT-linker": "设计/linker-v4/TFEB-WT-linker.gb",
    "3A-linker": "设计/linker-v4/TFEB-3A-linker.gb",
}

# Edits on WT-EGFP coordinates (1-based, inclusive): replace [start, end] by "new".
# Cluster primers end at or before base 2058, so they also anneal on shortened templates.
EDITS = {
    "S142A": dict(start=1054, end=1056, new="GCC"),
    "S211A": dict(start=1261, end=1263, new="GCC"),
    "3A": dict(start=2026, end=2037, new="GCCGCCTTCGCC"),
    "3T": dict(start=2026, end=2037, new="ACCACCTTCACC"),
    "UNTAG": dict(start=2059, end=2799, new="TGA"),
    "LINKER": dict(start=2080, end=2799, new="TAA"),
}
# Primer pair -> edit; reverse primers are shared by the two cluster edits.
PAIRS = {
    "S142A": dict(edit="S142A", fwd="TFEB-S142A-F", rev="TFEB-S142A-R"),
    "S211A": dict(edit="S211A", fwd="TFEB-S211A-F", rev="TFEB-S211A-R"),
    "3A": dict(edit="3A", fwd="TFEB-3A-F", rev="TFEB-S466-R"),
    "3T": dict(edit="3T", fwd="TFEB-3T-F", rev="TFEB-S466-R"),
    "UNTAG": dict(edit="UNTAG", fwd="TFEB-untag-F", rev="TFEB-untag-R"),
    "LINKER": dict(edit="LINKER", fwd="TFEB-linker-F", rev="TFEB-linker-R"),
}
# Reactions: (job id, template, pair, expected product construct)
JOBS = [
    ("J01", "WT-EGFP", "S142A", "S142A-EGFP"),
    ("J02", "WT-EGFP", "S211A", "S211A-EGFP"),
    ("J03", "S142A-EGFP", "S211A", "S142A-S211A-EGFP"),
    ("J04", "WT-EGFP", "3A", "3A-EGFP"),
    ("J05", "WT-EGFP", "3T", "3T-EGFP"),
    ("J06", "WT-EGFP", "UNTAG", "WT-untagged"),
    ("J07", "3A-EGFP", "UNTAG", "3A-untagged"),
    ("J08", "3T-EGFP", "UNTAG", "3T-untagged"),
    ("J09", "WT-EGFP", "LINKER", "WT-linker"),
    ("J10", "3A-EGFP", "LINKER", "3A-linker"),
]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rc(seq):
    return str(Seq(seq).reverse_complement())


def tm(seq):
    return primer3.calc_tm(seq, **TM_CONDITIONS)


def gc(seq):
    return 100.0 * sum(seq.count(b) for b in "GC") / len(seq)


def canonical(circular):
    """Smallest rotation over both strands: equal circular molecules compare equal."""
    best = None
    for strand in (circular, rc(circular)):
        doubled = strand + strand
        n = len(strand)
        # Booth-free but adequate for ~6 kb: compare candidate rotations lazily.
        i = min(range(n), key=lambda k: doubled[k:k + 40])
        ties = [k for k in range(n) if doubled[k:k + 40] == doubled[i:i + 40]]
        rot = min(doubled[k:k + n] for k in ties)
        best = rot if best is None or rot < best else best
    return best


def load(name):
    record = SeqIO.read(ROOT / GB[name], "genbank")
    seq = str(record.seq).upper()
    assert set(seq) <= set("ACGT")
    return seq


def structure_tms(seq):
    """Melting temperatures of the most stable hairpin and homodimer (None when absent)."""
    hp = primer3.calc_hairpin(seq, **TM_CONDITIONS)
    hd = primer3.calc_homodimer(seq, **TM_CONDITIONS)
    return (hp.tm if hp.structure_found else None), (hd.tm if hd.structure_found else None)


def gc_clamp(seq):
    tail = seq[-5:]
    return seq[-1] in "GC" and 1 <= sum(tail.count(b) for b in "GC") <= 4


def hairpin_leaves_3prime_free(full, hp, k=5):
    """True when the hairpin persists unchanged after removing the last 5 bases.

    A 5'-end hairpin that does not need the 3'-terminal bases leaves the primer
    able to anneal and extend, so it is tolerated even above STRUCTURE_TM_MAX.
    """
    trimmed = primer3.calc_hairpin(full[:-k], **TM_CONDITIONS)
    return trimmed.structure_found and trimmed.tm >= hp - 0.5


def penalty(anneal, full):
    """Return (penalty, ok). Structures must melt well below the 65 C annealing step."""
    t = tm(anneal)
    hp, hd = structure_tms(full)
    hp_ok = hp is None or hp <= STRUCTURE_TM_MAX or hairpin_leaves_3prime_free(full, hp)
    ok = (TM_WINDOW[0] <= t <= TM_WINDOW[1] and gc(anneal) <= GC_MAX and gc_clamp(anneal)
          and not re.search(r"(A{4,}|C{4,}|G{4,}|T{4,})", full[-10:])
          and hp_ok and (hd is None or hd <= STRUCTURE_TM_MAX))
    score = (abs(t - TM_OPTIMUM) + max(0.0, gc(anneal) - 70.0) / 5.0 + 0.05 * len(full)
             + (hp or 0) / 40.0 + (hd or 0) / 40.0)
    return score, ok


def best(candidates):
    """candidates: list of (key, full_primer, annealing_segment); return the best acceptable one."""
    scored = []
    for key, full, anneal in candidates:
        score, ok = penalty(anneal, full)
        if ok:
            scored.append((score, key, full, anneal))
    if not scored:
        raise RuntimeError("No acceptable primer")
    return min(scored, key=lambda x: x[0])


def flank_for(shift, start):
    return start - 1 - shift  # 0-based index where the forward primer begins


def design(wt):
    """Return {primer name: dict} designed on the WT-EGFP template."""
    primers = {}

    def forward_candidates(edit, shift):
        start, end, new = edit["start"], edit["end"], edit["new"]
        old = wt[start - 1:end]
        p0 = flank_for(shift, start)
        if len(old) == len(new):
            tail_len = max(i for i, (a, b) in enumerate(zip(old, new)) if a != b) + 1
            anneal_start = start - 1 + tail_len
        else:
            tail_len = len(new)
            anneal_start = end
        limit = 2058 if start < 2059 else len(wt)  # cluster/site primers must also fit shortened templates
        out = []
        for n in range(ANNEAL_LEN[0], ANNEAL_LEN[1] + 1):
            if anneal_start + n > limit:
                break
            anneal = wt[anneal_start:anneal_start + n]
            lead = wt[p0:start - 1] + new[:tail_len]
            out.append((shift, lead + anneal, anneal, lead, anneal_start + 1))
        return out

    def reverse_candidates(start, shift):
        p0 = flank_for(shift, start)  # reverse primer 5' end is the base before p0
        return [(shift, rc(wt[p0 - n:p0]), rc(wt[p0 - n:p0]), "", p0) for n in range(ANNEAL_LEN[0], ANNEAL_LEN[1] + 1)]

    groups = [("S142A", ["S142A"], "TFEB-S142A-R"), ("S211A", ["S211A"], "TFEB-S211A-R"),
              ("CLUSTER", ["3A", "3T"], "TFEB-S466-R"), ("UNTAG", ["UNTAG"], "TFEB-untag-R"),
              ("LINKER", ["LINKER"], "TFEB-linker-R")]
    for gname, pair_keys, rev_name in groups:
        edit = EDITS[PAIRS[pair_keys[0]]["edit"]]
        substitution = len(wt[edit["start"] - 1:edit["end"]]) == len(edit["new"])
        shifts = range(0, MAX_FLANK + 1) if substitution else [0]
        best_group = None
        for shift in shifts:
            try:
                r_score, _, r_full, r_anneal = best([(c[0], c[1], c[2]) for c in reverse_candidates(edit["start"], shift)])
                f_picks = []
                for pk in pair_keys:
                    fe = EDITS[PAIRS[pk]["edit"]]
                    cands = forward_candidates(fe, shift)
                    f_score, _, f_full, f_anneal = best([(c[0], c[1], c[2]) for c in cands])
                    detail = next(c for c in cands if c[1] == f_full)
                    f_picks.append((pk, f_score, f_full, f_anneal, detail))
            except RuntimeError:
                continue
            total = r_score + sum(x[1] for x in f_picks) + abs(tm(r_anneal) - tm(f_picks[0][3])) / 2.0
            if best_group is None or total < best_group[0]:
                best_group = (total, shift, r_full, r_anneal, f_picks)
        if best_group is None:
            raise RuntimeError(f"No acceptable primer pair for {gname}")
        _, shift, r_full, r_anneal, f_picks = best_group
        p0 = flank_for(shift, edit["start"])
        primers[rev_name] = dict(direction="reverse", lead="", anneal=r_anneal, edit=gname,
                                 five_prime_base_top=p0)  # top-strand base just before the forward 5' end
        for pk, _, f_full, f_anneal, detail in f_picks:
            primers[PAIRS[pk]["fwd"]] = dict(direction="forward", lead=detail[3], anneal=f_anneal, edit=PAIRS[pk]["edit"],
                                             anneal_first_base=detail[4], flank_bases=shift)
    return primers


def find_unique_site(template, anneal, forward):
    """Locate the exact annealing site; require exactly one on either strand."""
    site = anneal if forward else rc(anneal)
    n = len(site)
    doubled = template + template[:n - 1]
    hits_top = [m.start() for m in re.finditer(f"(?={site})", doubled) if m.start() < len(template)]
    other = rc(site)
    hits_bottom = [m.start() for m in re.finditer(f"(?={other})", doubled) if m.start() < len(template)]
    assert len(hits_top) == 1 and not hits_bottom, (anneal, hits_top, hits_bottom)
    return hits_top[0]


def three_prime_check(template, anneal, forward, k=12):
    """The 3' 12-mer must be unique on both strands of the template."""
    end = anneal[-k:]
    s = end if forward else rc(end)
    both = template + template[:k - 1]
    count = len(re.findall(f"(?={s})", both)) + len(re.findall(f"(?={rc(s)})", both))
    return count


def simulate(template, fwd, rev):
    """Whole-plasmid PCR product of back-to-back primers, circularised.

    Product = forward primer + template from the end of its annealing site to the end
    of the reverse annealing site + reverse complement of the reverse primer's tail.
    """
    n = len(template)
    f_full = fwd["lead"] + fwd["anneal"]
    r_full = rev["lead"] + rev["anneal"]
    f_site = find_unique_site(template, fwd["anneal"], True)
    f_end = f_site + len(fwd["anneal"])
    r_site = find_unique_site(template, rev["anneal"], False)  # top-strand start
    r_end = r_site + len(rev["anneal"])
    doubled = template + template
    if r_end <= f_end:
        r_end += n
    body = doubled[f_end:r_end]
    linear = f_full + body + rc(rev["lead"])
    return linear, dict(f_site_1based=f_site + 1, r_site_end_1based=(r_end - 1) % n + 1)


def main():
    wt = load("WT-EGFP")
    assert len(wt) == 6134
    primers = design(wt)
    expected = {name: load(name) for name in GB}
    for name, seq in expected.items():
        print(f"{name:18s} {len(seq)} bp", file=sys.stderr)
    jobs = []
    for job_id, template_name, pair_key, product_name in JOBS:
        pair = PAIRS[pair_key]
        fwd, rev = primers[pair["fwd"]], primers[pair["rev"]]
        template = expected[template_name]
        linear, sites = simulate(template, fwd, rev)
        match = canonical(linear) == canonical(expected[product_name])
        # The two primers must be back-to-back: product ends join without gaps or overlaps.
        jobs.append(dict(
            job=job_id, template=template_name, forward=pair["fwd"], reverse=pair["rev"],
            product=product_name, template_bp=len(template), product_bp=len(linear),
            expected_bp=len(expected[product_name]), identical_to_design_file=bool(match), **sites,
            fwd_3prime_12mer_sites=three_prime_check(template, fwd["anneal"], True),
            rev_3prime_12mer_sites=three_prime_check(template, rev["anneal"], False),
        ))
        assert match, job_id
        assert jobs[-1]["fwd_3prime_12mer_sites"] == 1 and jobs[-1]["rev_3prime_12mer_sites"] == 1, job_id
    # Negative controls: the simulator must reject a wrong edit and a primer with a template mismatch.
    wrong = dict(primers["TFEB-S142A-F"], lead="GTGCTCCCAATGGC")  # S142 codon GCC changed to GGC
    wrong_linear, _ = simulate(expected["WT-EGFP"], wrong, primers["TFEB-S142A-R"])
    negatives = dict(
        wrong_edit_product_differs_from_design=canonical(wrong_linear) != canonical(expected["S142A-EGFP"]),
    )
    mismatched = dict(primers["TFEB-S142A-R"], anneal=primers["TFEB-S142A-R"]["anneal"][:-1] + "T")
    try:
        simulate(expected["WT-EGFP"], primers["TFEB-S142A-F"], mismatched)
        negatives["reverse_primer_with_3prime_mismatch_has_exact_site"] = True
    except AssertionError:
        negatives["reverse_primer_with_3prime_mismatch_has_exact_site"] = False
    assert negatives["wrong_edit_product_differs_from_design"]
    assert negatives["reverse_primer_with_3prime_mismatch_has_exact_site"] is False
    rows = []
    for name, p in primers.items():
        full = p["lead"] + p["anneal"]
        hp = primer3.calc_hairpin(full, **TM_CONDITIONS)
        rows.append(dict(
            name=name, direction=p["direction"], sequence_5to3=full, five_prime_nonannealing=p["lead"], annealing_5to3=p["anneal"],
            length_nt=len(full), annealing_nt=len(p["anneal"]), annealing_tm_c=round(tm(p["anneal"]), 2),
            annealing_gc_percent=round(gc(p["anneal"]), 1), edit=p["edit"],
            hairpin_tm_c=round(hp.tm, 1) if hp.structure_found else None,
            hairpin_3prime_free=(None if not hp.structure_found else bool(
                hp.tm <= STRUCTURE_TM_MAX or hairpin_leaves_3prime_free(full, hp.tm))),
            homodimer_dg_kcal=round(primer3.calc_homodimer(full, **TM_CONDITIONS).dg / 1000, 2),
        ))
    pair_dg = {}
    for key, pair in PAIRS.items():
        f = primers[pair["fwd"]]; r = primers[pair["rev"]]
        pair_dg[f"{pair['fwd']}/{pair['rev']}"] = round(primer3.calc_heterodimer(
            f["lead"] + f["anneal"], r["lead"] + r["anneal"], **TM_CONDITIONS).dg / 1000, 2)
    worst_het = min(pair_dg.values())
    header = ["name", "direction", "sequence_5to3", "five_prime_nonannealing", "annealing_5to3", "length_nt", "annealing_nt",
              "annealing_tm_c", "annealing_gc_percent", "edit", "hairpin_tm_c", "hairpin_3prime_free", "homodimer_dg_kcal"]
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "mutagenesis_primers.tsv").open("w", encoding="utf-8") as handle:
        handle.write("\t".join(header) + "\n")
        for r in rows:
            handle.write("\t".join("" if r[h] is None else str(r[h]) for h in header) + "\n")
    job_header = list(jobs[0].keys())
    with (OUT / "mutagenesis_jobs.tsv").open("w", encoding="utf-8") as handle:
        handle.write("\t".join(job_header) + "\n")
        for j in jobs:
            handle.write("\t".join(str(j[h]) for h in job_header) + "\n")
    record = dict(
        status="passed" if all(j["identical_to_design_file"] for j in jobs) else "failed",
        scope="In-silico design and whole-plasmid PCR simulation; no primer has been tested in the laboratory",
        tm_conditions=TM_CONDITIONS, primer3_py=primer3.__version__,
        filters=dict(annealing_tm_c=TM_WINDOW, annealing_nt=ANNEAL_LEN, gc_percent_max=GC_MAX,
                     structure_tm_max_c=STRUCTURE_TM_MAX, max_matching_flank_nt=MAX_FLANK,
                     rule="3' end G/C with 1-4 G/C in the last five bases, no 4-base homopolymer in the last 10 bases"),
        forward_reverse_heterodimer_dg_kcal=pair_dg, worst_forward_reverse_heterodimer_dg_kcal=worst_het,
        negative_controls=negatives, jobs=jobs, primers=rows,
        inputs={name: dict(path=GB[name], sha256=sha256(ROOT / GB[name]), bp=len(seq)) for name, seq in expected.items()},
        script_sha256=sha256(__file__),
    )
    (OUT / "mutagenesis_verification.json").write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n",
                                                       encoding="utf-8")
    print(json.dumps({"status": record["status"], "primers": len(rows), "jobs": len(jobs)}))
    for r in rows:
        print(f"{r['name']:16s} {r['length_nt']:3d} nt  anneal {r['annealing_nt']} nt Tm {r['annealing_tm_c']}  "
              f"GC {r['annealing_gc_percent']}  {r['sequence_5to3']}")
    for j in jobs:
        print(j["job"], j["template"], "+", j["forward"], j["reverse"], "->", j["product"], j["product_bp"], j["identical_to_design_file"])


if __name__ == "__main__":
    main()
