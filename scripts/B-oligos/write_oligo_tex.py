#!/usr/bin/env python3
"""Write LaTeX table bodies and value macros for the oligonucleotide tables of the report.

Run from the repository root after the design scripts in this folder:
    "/Volumes/Work/课程/10-18 分子生物学实验/.venv-plasmid/bin/python" -I scripts/B-oligos/write_oligo_tex.py

Reads only the tab-separated design tables and verification JSON files under
设计/oligos-v5/ and 设计/reporter-v5/; writes 报告/sections/gen-*.tex and
报告/sections/oligo-values.tex. Nothing is typed by hand, so the sequences in the
PDF are the sequences that were simulated.
"""

import csv
import json
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DESIGN = ROOT / "设计/oligos-v5"
REPORTER = ROOT / "设计/reporter-v5"
SECTIONS = ROOT / "报告/sections"


def tsv(path):
    with Path(path).open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def oligo(seq):
    return r"\oligo{" + seq + "}"


def oligo_long(seq):
    """Sequence that may break across lines (58-nt reporter oligos)."""
    return r"\oligoseq{" + seq + "}"


def one_decimal(text):
    """Round a table value half-up to one decimal (avoids binary-float surprises such as 59.05)."""
    return str(Decimal(text).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def thousands(n):
    return f"{int(n):,}"


def write(name, text):
    (SECTIONS / name).write_text(text, encoding="utf-8")


def write_rows(name, lines):
    """Write table rows without the final row terminator.

    A row-ending double backslash as the last token of an \\input file makes the
    following \\bottomrule fail ("Misplaced \\noalign"), so the host file puts the final
    double backslash after the \\input command instead.
    """
    assert lines[-1].endswith("\\\\")
    body = lines[:-1] + [lines[-1][:-2]]
    write(name, "\n".join(body) + "\n")


def sdm_tables():
    rows = tsv(DESIGN / "mutagenesis_primers.tsv")
    order = ["TFEB-S142A-F", "TFEB-S142A-R", "TFEB-S211A-F", "TFEB-S211A-R", "TFEB-3A-F", "TFEB-3T-F",
             "TFEB-S466-R", "TFEB-untag-F", "TFEB-untag-R", "TFEB-linker-F", "TFEB-linker-R"]
    by = {r["name"]: r for r in rows}
    assert set(order) == set(by)
    lines = []
    for name in order:
        r = by[name]
        lead = r["five_prime_nonannealing"]
        seq = (oligo(lead) + r"\,|\," if lead else "") + oligo(r["annealing_5to3"])
        lines.append(f"{name} & {seq} & {r['length_nt']} & {r['annealing_tm_c']} & {r['annealing_gc_percent']}\\\\")
    write_rows("gen-sdm-primers.tex", lines)
    jobs = tsv(DESIGN / "mutagenesis_jobs.tsv")
    names = {"WT-EGFP": "WT--EGFP", "S142A-EGFP": "S142A--EGFP", "S211A-EGFP": "S211A--EGFP",
             "S142A-S211A-EGFP": "S142A/S211A--EGFP", "3A-EGFP": "3A--EGFP", "3T-EGFP": "3T--EGFP",
             "WT-untagged": "WT, untagged", "3A-untagged": "3A, untagged", "3T-untagged": "3T, untagged",
             "WT-linker": "WT, linker-only", "3A-linker": "3A, linker-only"}
    lines = []
    for j in jobs:
        assert j["identical_to_design_file"] == "True"
        lines.append(f"{j['job']} & {names[j['template']]} & {j['forward']} & {j['reverse']} & "
                     f"{names[j['product']]} & {thousands(j['product_bp'])}\\\\")
    write_rows("gen-sdm-reactions.tex", lines)
    verification = json.loads((DESIGN / "mutagenesis_verification.json").read_text(encoding="utf-8"))
    assert verification["status"] == "passed"
    return verification


def reporter_tables():
    rows = tsv(REPORTER / "reporter_oligos.tsv")
    lines = []
    for r in rows:
        lines.append(f"{r['name']} & {oligo_long(r['sequence_5to3'])} & {r['length_nt']}\\\\")
    verification = json.loads((REPORTER / "reporter_verification.json").read_text(encoding="utf-8"))
    lines.append(r"\midrule")
    for pname, info in verification["screening_primers"].items():
        lines.append(f"{pname} & {oligo(info['sequence_5to3'])} & {info['length_nt']}\\\\")
    write_rows("gen-reporter-oligos.tex", lines)
    return verification


QPCR_NAMES = {"TFEB-3UTR": r"TFEB 3$'$ UTR", "TFEB-CDS-shared": r"TFEB CDS (shared)", "TFEB-junction": r"TFEB vector junction"}


def qpcr_note(r):
    """Short template/specificity note derived from the design table fields (underscores escaped)."""
    return _qpcr_note(r).replace("_", r"\_")


def _qpcr_note(r):
    spans, template = r["spans"], r["template"]
    if r["assay_id"] == "TFEB-junction":
        return r"construct B-v1; vector--TFEB junction, transgene only"
    if "forward primer spans" in spans:
        return f"{template}; F spans exon junction"
    if "reverse primer spans" in spans:
        return f"{template}; R spans exon junction"
    if spans.startswith("primers in different exons"):
        return f"{template}; exons differ, genomic product {thousands(r['genomic_product_bp'])} bp"
    if "3' UTR" in spans:
        return rf"{template} 3$'$ UTR; single exon, no-RT control required"
    raise ValueError(spans)


def qpcr_table():
    rows = tsv(DESIGN / "qpcr_primers.tsv")
    lines = []
    for r in rows:
        assert r["blast_off_target"] == "0" and r["status"].startswith("designed in silico")
        gene = QPCR_NAMES.get(r["assay_id"]) or r"\textit{" + r["gene"] + "}"
        primers = r"F\,\oligo{" + r["forward_5to3"] + r"}\newline R\,\oligo{" + r["reverse_5to3"] + "}"
        tm = f"{one_decimal(r['forward_tm_C'])} / {one_decimal(r['reverse_tm_C'])}"
        lines.append(f"{gene} & {primers} & {tm} & {r['amplicon_bp']} & {qpcr_note(r)}\\\\")
    write_rows("gen-qpcr.tex", lines)
    return rows


def sirna_table():
    rows = tsv(DESIGN / "sirna_targets.tsv")
    lines = []
    for r in rows:
        if r["id"] == "siNC":
            continue
        assert r["target19_5to3_DNA"] and r["antisense_5to3"].endswith("dTdT")
        flags = f"{r['blast_guide_flags']} / {r['blast_passenger_flags']}"
        pos = f"{r['refseq']}, {r['mrna_start_1based']}--{r['mrna_end_1based']}".replace("_", r"\_")
        lines.append(f"{r['id']} & {oligo(r['target19_5to3_DNA'])} & {pos} & {r['gc_pct']} & {flags}\\\\")
    write_rows("gen-sirna.tex", lines)
    return rows


def main():
    sdm = sdm_tables()
    rep = reporter_tables()
    qpcr = qpcr_table()
    sirna = sirna_table()
    c = rep["constructs"]["pGL3P-4xCLEAR"]
    macros = [
        r"% Generated by scripts/B-oligos/write_oligo_tex.py; do not edit by hand.",
        rf"\newcommand{{\ReporterBp}}{{{thousands(c['length_bp'])}}}",
        rf"\newcommand{{\ReporterVectorBp}}{{{thousands(rep['vector']['length_bp'])}}}",
        rf"\newcommand{{\ReporterPCRempty}}{{{rep['screening_pcr_bp']['pGL3-Promoter']}}}",
        rf"\newcommand{{\ReporterPCRfour}}{{{rep['screening_pcr_bp']['pGL3P-4xCLEAR']}}}",
        rf"\newcommand{{\ReporterPCRthree}}{{{rep['copy_number_pcr_bp']['3']}}}",
        rf"\newcommand{{\ReporterPCRfive}}{{{rep['copy_number_pcr_bp']['5']}}}",
        rf"\newcommand{{\ReporterSpacer}}{{{rep['motif']['spacer']}}}",
        rf"\newcommand{{\ReporterPayloadBp}}{{{c['payload_bp']}}}",
        rf"\newcommand{{\QpcrAssays}}{{{len(qpcr)}}}",
        rf"\newcommand{{\SirnaTargets}}{{{sum(1 for r in sirna if r['id'] != 'siNC')}}}",
    ]
    write("oligo-values.tex", "\n".join(macros) + "\n")
    print(json.dumps({"sdm_status": sdm["status"], "reporter_status": rep["status"]}))


if __name__ == "__main__":
    main()
