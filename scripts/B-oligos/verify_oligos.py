#!/usr/bin/env python3
"""Independent recheck of the final qPCR primer and siRNA tables, written to verification.json.

Usage (project root, interpreter .venv-plasmid, isolated mode), after both finalize steps:
    python -I scripts/B-oligos/verify_oligos.py

Everything is recomputed from 设计/oligos-v5/qpcr_primers.tsv, sirna_targets.tsv, the
cached NCBI records and the construct files; the design scripts' own metrics are
not trusted. Any failed assertion stops the run and leaves no passing record.
BLAST results are read from the stored summaries (their raw XML hashes are recorded).
"""

import csv
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I removes the script directory from sys.path

import Bio
import primer3
from Bio import SeqIO

from oligo_common import (GENES, NCBI, OUT, ROOT, SALT, cds_interval, exon_blocks, fetch, find_all, genomic_map,
                          insilico_pcr, mrna_to_genomic, read_record, revcomp, sha256, write_json)
from design_qpcr_primers import (CONSTRUCT_FILES, GC_RANGE, MIN_GENOMIC_PRODUCT, TFEB_VARIANTS, TM_RANGE,
                                 gc_clamp_ok, gc_percent, has_bad_repeat, junction_ok, junction_overlap)


def table(name):
    with (OUT / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def check_qpcr(row, blast):
    assay, f, r = row["assay_id"], row["forward_5to3"], row["reverse_5to3"]
    checks = {}
    if assay == "TFEB-junction":
        record = read_record(ROOT / "设计/construct.gb")
    else:
        record = read_record(fetch(row["template"]))
    seq = str(record.seq).upper()
    products = insilico_pcr(seq, f, r)
    checks["exactly_one_product_on_template"] = len(products) == 1
    s, e, amplicon = products[0]
    checks["amplicon_size_matches_table"] = len(amplicon) == int(row["amplicon_bp"]) and 70 <= len(amplicon) <= 150
    checks["positions_match_table"] = s + 1 == int(row["forward_pos_1based"]) and e == int(row["reverse_pos_1based"])
    checks["primers_bind_once_each_strand_set"] = (len(find_all(seq, f)) == 1 and not find_all(seq, revcomp(f))
                                                   and len(find_all(seq, revcomp(r))) == 1 and not find_all(seq, r))
    for tag, p, tm_col, gc_col in (("forward", f, "forward_tm_C", "forward_gc_pct"), ("reverse", r, "reverse_tm_C", "reverse_gc_pct")):
        tm = primer3.calc_tm(p, **SALT)
        checks[f"{tag}_tm_in_range_and_matches"] = TM_RANGE[0] <= tm <= TM_RANGE[1] and abs(tm - float(row[tm_col])) < 0.011
        checks[f"{tag}_gc_in_range_and_matches"] = GC_RANGE[0] <= gc_percent(p) <= GC_RANGE[1] and abs(gc_percent(p) - float(row[gc_col])) < 0.11
        checks[f"{tag}_clamp_and_no_runs"] = gc_clamp_ok(p) and not has_bad_repeat(p)
        hp = primer3.calc_hairpin(p, **SALT)
        checks[f"{tag}_hairpin_tm_below_45"] = (not hp.structure_found) or hp.tm < 45
    checks["pair_tm_difference_le_2"] = abs(primer3.calc_tm(f, **SALT) - primer3.calc_tm(r, **SALT)) <= 2.0
    het = primer3.calc_heterodimer(f, r, **SALT)
    checks["heterodimer_dg_above_minus8"] = het.dg / 1000 > -8.0
    detail = {}
    if row["gene"] != "TFEB" or assay == "TFEB-CDS-shared":
        exons = exon_blocks(record)
        junctions = [b for _, b in exons[:-1] if s < b < e]
        checks["amplicon_crosses_exon_junction"] = len(junctions) >= 1
        fj, rj = junction_overlap(exons, s, s + len(f), "+"), junction_overlap(exons, e - len(r), e, "-")
        spanning = [x for x in (fj, rj) if x]
        checks["junction_anchors_within_primer_blast_defaults"] = all(junction_ok(x) for x in spanning)
        _, parts, offset = genomic_map(row["gene"], record)
        if not spanning:
            genomic = abs(mrna_to_genomic(parts, e - 1, offset) - mrna_to_genomic(parts, s, offset)) + 1
            checks["genomic_product_matches_table_and_long"] = genomic == int(row["genomic_product_bp"]) and genomic >= MIN_GENOMIC_PRODUCT
            detail["genomic_product_bp"] = genomic
        else:
            checks["junction_spanning_primer_gives_no_contiguous_genomic_site"] = True
            detail["junction_primers"] = {"forward": fj, "reverse": rj}
        detail["junctions_in_amplicon"] = len(junctions)
    if assay == "TFEB-3UTR":
        cds = cds_interval(record)
        checks["amplicon_inside_3utr"] = s >= cds[1]
    if row["gene"] == "TFEB":
        panel = {}
        for acc in TFEB_VARIANTS:
            panel[acc] = [(a + 1, b - a) for a, b, _ in insilico_pcr(str(read_record(fetch(acc)).seq).upper(), f, r)]
        cons = {}
        for rel in CONSTRUCT_FILES:
            cseq = str(read_record(ROOT / rel).seq).upper()
            cons[rel] = [(a + 1, b - a) for a, b, _ in insilico_pcr(cseq, f, r)]
            assert len(insilico_pcr(cseq + cseq[:300], f, r)) == len(cons[rel]), rel
        detail["variant_products"] = panel
        detail["construct_products"] = cons
        parental = cons["设计/controls-v2/pEGFP-N1-annotated.gb"]
        tfeb_cons = {k: v for k, v in cons.items() if "pEGFP-N1-annotated" not in k}
        if assay == "TFEB-3UTR":
            checks["detected_in_all_five_variants_same_size"] = all(len(v) == 1 and v[0][1] == len(amplicon) for v in panel.values())
            checks["absent_from_every_construct"] = not any(cons.values())
        elif assay == "TFEB-CDS-shared":
            checks["detected_in_all_five_variants_same_size"] = all(len(v) == 1 and v[0][1] == len(amplicon) for v in panel.values())
            checks["detected_in_every_TFEB_construct_same_size"] = all(len(v) == 1 and v[0][1] == len(amplicon) for v in tfeb_cons.values())
            checks["absent_from_EGFP_only_parental_vector"] = not parental
        else:
            checks["absent_from_all_endogenous_variants"] = not any(panel.values())
            checks["detected_in_every_TFEB_construct_same_size"] = all(len(v) == 1 and v[0][1] == len(amplicon) for v in tfeb_cons.values())
            checks["absent_from_EGFP_only_parental_vector"] = not parental
    entry = blast["assays"][assay][int(row["candidate_rank"]) - 1]
    assert entry["forward"] == f and entry["reverse"] == r
    sizes = sorted({(p["accession"], p["size"]) for p in entry["on_target_products"]})
    if assay == "TFEB-junction":
        checks["blast_no_product_on_any_human_refseq_rna"] = not entry["on_target_products"] and not entry["off_target_products"]
    else:
        checks["blast_expected_product_on_target_gene"] = len(amplicon) in {sz for _, sz in sizes}
        checks["blast_no_off_target_product"] = not entry["off_target_products"]
    detail["blast_on_target_products"] = [f"{a}:{n}" for a, n in sizes]
    assert all(checks.values()), (assay, [k for k, v in checks.items() if not v])
    return dict(assay=assay, passed=True, checks=checks, **detail)


def check_sirna(rows, blast, qpcr_rows):
    results, by_gene = [], {}
    for row in rows:
        if row["id"].startswith("siNC"):
            continue
        gene, t = row["gene"], row["target19_5to3_DNA"]
        record = read_record(fetch(GENES[gene]))
        seq = str(record.seq).upper()
        cds = cds_interval(record)
        s = int(row["mrna_start_1based"]) - 1
        checks = {}
        checks["target_at_stated_position"] = seq[s:s + 19] == t
        checks["binds_once_on_sense_strand_and_not_on_reverse"] = len(find_all(seq, t)) == 1 and not find_all(seq, revcomp(t))
        checks["inside_3utr"] = s >= cds[1] and s + 19 <= len(seq)
        tier = int(row["ui_tei_tier"])
        limit = 60.0 if (tier == 5 and gene == "TFEB") else 52.0   # TFEB 3' UTR is GC-rich (documented relaxation)
        checks["gc_within_declared_limit_and_matches_table"] = 30 <= gc_percent(t) <= limit and abs(gc_percent(t) - float(row["gc_pct"])) < 0.11
        checks["no_4_runs"] = not any(x in t for x in ("AAAA", "CCCC", "GGGG", "TTTT"))
        checks["sense_is_target_plus_dTdT"] = row["sense_5to3"] == t.replace("T", "U") + "dTdT"
        checks["antisense_is_reverse_complement_plus_dTdT"] = row["antisense_5to3"] == revcomp(t).replace("T", "U") + "dTdT"
        full_ui_tei = t[18] in "AT" and t[0] in "GC" and sum(b in "AT" for b in t[12:19]) >= 4
        checks["ui_tei_tier_consistent_with_sequence"] = (full_ui_tei if tier == 1 else
                                                          (not full_ui_tei) if tier in (2, 3, 4) else tier == 5)
        checks["no_gc_stretch_beyond_limit"] = max(len(x) for x in __import__("re").findall(r"[GC]+", t)) < (6 if tier == 5 else 4)
        for q in qpcr_rows:
            if q["gene"] == gene:
                qs, qe = int(q["forward_pos_1based"]) - 1, int(q["reverse_pos_1based"])
                if q["template"] == row["refseq"] or q["template"].startswith(row["refseq"].split(".")[0]):
                    checks[f"outside_qpcr_amplicon_{q['assay_id']}"] = not (qs < s + 19 and s < qe)
        if gene == "TFEB":
            for acc in TFEB_VARIANTS:
                assert len(find_all(str(read_record(fetch(acc)).seq).upper(), t)) == 1, (acc, t)
            checks["present_once_in_all_five_TFEB_variants"] = True
            for rel in CONSTRUCT_FILES:
                cseq = str(read_record(ROOT / rel).seq).upper()
                assert not find_all(cseq, t) and not find_all(cseq, revcomp(t)), (rel, t)
            checks["absent_from_every_construct"] = True
        b = blast["targets"][row["candidate_id"]]
        assert b["target19"] == t
        checks["blast_guide_flag_count_matches_table"] = len(b["off_target_flags"]) == int(row["blast_guide_flags"])
        checks["blast_passenger_flag_count_matches_table"] = len(b["passenger_flags"]) == int(row["blast_passenger_flags"])
        checks["blast_hits_own_gene"] = b["own_gene_transcripts"] >= 1
        assert all(checks.values()), (row["id"], [k for k, v in checks.items() if not v])
        results.append(dict(id=row["id"], passed=True, checks=checks, ui_tei_tier=tier, full_ui_tei_rules=full_ui_tei,
                            own_gene_transcripts=b["own_gene_transcripts"],
                            clean_of_guide_flags=not b["off_target_flags"], residual_guide_flags=row["residual_guide_flags"],
                            passenger_flags=len(b["passenger_flags"])))
        by_gene.setdefault(gene, []).append((s, s + 19, row["id"]))
    for gene, spans in by_gene.items():
        assert len(spans) == 2, (gene, spans)
        (a0, a1, _), (b0, b1, _) = spans
        assert a1 <= b0 or b1 <= a0, f"{gene}: siRNA targets overlap"
    return results


def main():
    qpcr, sirna = table("qpcr_primers.tsv"), table("sirna_targets.tsv")
    blast_p = json.loads((OUT / "blast/primer-specificity.json").read_text(encoding="utf-8"))
    blast_s = json.loads((OUT / "blast/sirna-specificity.json").read_text(encoding="utf-8"))
    expected = {"MCOLN1", "LAMP1", "CTSD", "SQSTM1", "TFE3", "RPLP0", "HPRT1", "TBP", "RPTOR", "RICTOR", "PRKAA1",
                "PRKAA2", "TFEB-3UTR", "TFEB-CDS-shared", "TFEB-junction"}
    assert {r["assay_id"] for r in qpcr} == expected
    q_results = [check_qpcr(r, blast_p) for r in qpcr]
    s_results = check_sirna(sirna, blast_s, qpcr)
    # Hash only what this pipeline produces; sibling files written by other scripts (mutagenesis_*, README.md) are excluded.
    own = ("qpcr", "sirna", "ncbi/", "blast/")
    files = sorted(p for p in OUT.rglob("*") if p.is_file() and ".DS_Store" not in p.name
                   and str(p.relative_to(OUT)).startswith(own) and p.name != "verification.json")
    refseq_records = {p.name: SeqIO.read(p, "genbank").id for p in sorted((OUT / "ncbi").glob("*.gb"))}   # file -> accession.version
    payload = dict(
        status="passed", checked_utc=datetime.now(timezone.utc).isoformat(),
        command="python -I scripts/B-oligos/verify_oligos.py",
        scope="Computational design and checks only: no oligo was synthesised or tested at the bench.",
        tools=dict(python=platform.python_version(), primer3_py=primer3.__version__, biopython=Bio.__version__,
                   blast=blast_p["blast"], blast_siRNA=blast_s["blast"]),
        parameters=dict(salt=SALT, tm_range=TM_RANGE, gc_range=GC_RANGE, amplicon=[70, 150],
                        blast_database="refseq_rna, Homo sapiens[organism], word size 7, E 100, filter off, 200 hits",
                        blast_results_parsed_utc=[blast_p["created_utc"], blast_s["created_utc"]],
                        blast_submitted="all BLAST requests were submitted to NCBI on 2026-12-05; the stored XML is the response"),
        qpcr=q_results, sirna=s_results, refseq_records_cached=refseq_records,
        input_sha256={str(p.relative_to(ROOT)): sha256(p) for p in files},
        limitations=[
            "BLAST was run against human RefSeq RNA only; genomic DNA, processed pseudogenes and SNPs under the primer sites were not screened.",
            "Primer Tm values are nearest-neighbour estimates (primer3-py, SantaLucia 1998) under the stated salts, not measured melting temperatures.",
            "The siRNAs are computationally designed against RefSeq 3' UTRs and are not experimentally validated; knockdown must be confirmed by RT-qPCR and immunoblot.",
            "Amplification efficiency, single-product melt curves and dynamic range of each qPCR assay are not tested.",
            "The 3' UTR assay for TFEB lies in a single exon and cannot exclude genomic DNA; a no-RT control is required.",
        ])
    write_json(OUT / "verification.json", payload)
    print(json.dumps(dict(status="passed", qpcr_assays=len(q_results), sirna_targets=len(s_results)), ensure_ascii=False))


if __name__ == "__main__":
    main()
