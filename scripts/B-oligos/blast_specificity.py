#!/usr/bin/env python3
"""NCBI remote BLAST specificity checks for the qPCR primers and siRNA targets.

Usage (project root, interpreter .venv-plasmid, isolated mode):
    python -I scripts/B-oligos/blast_specificity.py primers   # submit (if needed) and analyse
    python -I scripts/B-oligos/blast_specificity.py sirna
    python -I scripts/B-oligos/blast_specificity.py primers-batches   # fallback if the single request stalls

One combined multi-FASTA request per task type is sent to blastn against
refseq_rna restricted to Homo sapiens (word size 7, E 100, no low-complexity
filter, 200 hits per query), the short-query settings Primer-BLAST uses in spirit.
Only the oligo sequences are sent to NCBI. Raw XML is stored under
设计/oligos-v5/blast/ and is never resubmitted when present, so analysis can be
rerun offline. Submission blocks until NCBI answers (minutes to tens of
minutes); run it in the background.

Primer rule (as in the Sftpc project): an amplicon is predicted where a forward
and a reverse primer both align to one transcript, each reaching its own 3'
terminal base with <= 2 mismatches (unaligned bases count), in the right
orientation and <= 4000 nt apart. Products on transcripts of the target gene
are on-target; any other transcript is off-target.

siRNA rule: a 19-nt target is flagged on a non-target transcript if the
alignment covers >= 17 of 19 bases (<= 2 mismatches, unaligned bases count) or
if target positions 12-18 (the guide seed, guide nt 2-8) match exactly and the
total identity is >= 16/19 (the seed rule applies to plus-orientation sites only).
Plus-orientation sites (the transcript carries the target sense sequence, so the
GUIDE strand can pair with it) are "off_target_flags" and decide selection.
Minus-orientation sites (the transcript carries the reverse complement, so the
PASSENGER strand could pair with it) are reported as "passenger_flags" and used
only to rank candidates, because the Ui-Tei/Reynolds asymmetry rules favour guide loading.
"""

import gzip
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I removes the script directory from sys.path

from Bio import __version__ as biopython_version
from Bio.Blast import NCBIWWW, NCBIXML

from oligo_common import OUT, sha256, write_json

BLAST = OUT / "blast"
MAX_MISMATCH = 2
MAX_AMPLICON = 4000
SYMBOL = re.compile(r"\(([A-Za-z0-9\-\.]+)\)(?:,? (?:transcript variant|mRNA|non-coding|partial|misc)|,)")


def submit(name, queries):
    """Send {name: sequence} as one request and cache the XML; return the XML path."""
    xml_path = BLAST / f"{name}.xml.gz"   # gzip keeps the raw NCBI XML small enough to track
    BLAST.mkdir(parents=True, exist_ok=True)
    fasta = "".join(f">{k}\n{v}\n" for k, v in queries.items())
    query_path = BLAST / f"{name}-query.fasta"
    if xml_path.exists():
        assert query_path.exists() and query_path.read_text(encoding="utf-8") == fasta, (
            f"{xml_path.name} belongs to a different query set; move it aside before resubmitting")
    query_path.write_text(fasta, encoding="utf-8")
    if not xml_path.exists():
        print(f"submitting {len(queries)} queries ...", flush=True)
        handle = NCBIWWW.qblast("blastn", "refseq_rna", fasta, entrez_query="Homo sapiens[organism]",
                                word_size=7, expect=100, filter="F", hitlist_size=200, megablast=False)
        with gzip.GzipFile(xml_path, "wb", compresslevel=9, mtime=0) as out:   # mtime=0: reproducible bytes
            out.write(handle.read().encode("utf-8"))
        print("received", xml_path, flush=True)
    return xml_path


def parse(xml_path, queries):
    with gzip.open(xml_path, "rt", encoding="utf-8") as fh:
        records = list(NCBIXML.parse(fh))
    assert len(records) == len(queries), (len(records), len(queries))
    out = {}
    for (name, seq), rec in zip(queries.items(), records):
        assert rec.query_length == len(seq), name
        out[name] = rec
    return out


def gene_of(title):
    match = SYMBOL.search(title)
    return match.group(1) if match else None


def primer_sites(record, primer):
    """Alignments reaching the primer 3' end with <= MAX_MISMATCH mismatches."""
    n = len(primer)
    for aln in record.alignments:
        for hsp in aln.hsps:
            q_lo, q_hi = sorted((hsp.query_start, hsp.query_end))
            mismatches = (n - (q_hi - q_lo + 1)) + (hsp.align_length - hsp.identities)
            if q_hi < n or mismatches > MAX_MISMATCH:
                continue
            lo, hi = sorted((hsp.sbjct_start, hsp.sbjct_end))
            yield dict(accession=aln.accession, title=aln.hit_def[:140], gene=gene_of(aln.hit_def),
                       strand="plus" if hsp.sbjct_start <= hsp.sbjct_end else "minus", start=lo, end=hi,
                       mismatches=mismatches)


def predicted_products(sites_f, sites_r):
    products = []
    for a in sites_f:
        for b in sites_r:
            if a["accession"] != b["accession"]:
                continue
            if a["strand"] == "plus" and b["strand"] == "minus" and 0 < b["end"] - a["start"] + 1 <= MAX_AMPLICON:
                products.append(dict(accession=a["accession"], gene=a["gene"], title=a["title"],
                                     size=b["end"] - a["start"] + 1, mismatches=[a["mismatches"], b["mismatches"]]))
            if a["strand"] == "minus" and b["strand"] == "plus" and 0 < a["end"] - b["start"] + 1 <= MAX_AMPLICON:
                products.append(dict(accession=a["accession"], gene=a["gene"], title=a["title"],
                                     size=a["end"] - b["start"] + 1, mismatches=[a["mismatches"], b["mismatches"]]))
    return products


def parse_primer_blast(queries):
    """Use the single combined request; fall back to stored batch requests if that was never answered.

    The batch fallback exists because NCBI can leave a large request queued for an hour or more; the
    batches are submitted with `blast_specificity.py primers-batches` and cover the same query list.
    """
    single = BLAST / "primers.xml.gz"
    batches = sorted(BLAST.glob("primers-batch*.xml.gz"))
    if single.exists() or not batches:
        return parse(submit("primers", queries), queries)
    records = {}
    for xml in batches:
        names = [line[1:] for line in (BLAST / xml.name.replace(".xml.gz", "-query.fasta")).read_text(encoding="utf-8").splitlines()
                 if line.startswith(">")]
        part = {n: queries[n] for n in names}
        records.update(parse(xml, part))
    assert list(records) and set(records) == set(queries), "batches do not cover the query list"
    return {n: records[n] for n in queries}


def cmd_primer_batches(size=22):
    """Submit the primer queries as several smaller requests (fallback)."""
    candidates = json.loads((OUT / "qpcr-candidates.json").read_text(encoding="utf-8"))
    queries = {}
    for assay, info in candidates["assays"].items():
        for i, cand in enumerate(info["candidates"], 1):
            queries[f"{assay}.c{i}.F"], queries[f"{assay}.c{i}.R"] = cand["forward"]["seq"], cand["reverse"]["seq"]
    names = list(queries)
    for n in range(0, len(names), size):
        part = {k: queries[k] for k in names[n:n + size]}
        submit(f"primers-batch{n // size + 1}", part)


def cmd_primers():
    candidates = json.loads((OUT / "qpcr-candidates.json").read_text(encoding="utf-8"))
    queries, plan = {}, {}
    for assay, info in candidates["assays"].items():
        for i, cand in enumerate(info["candidates"], 1):
            fn, rn = f"{assay}.c{i}.F", f"{assay}.c{i}.R"
            queries[fn], queries[rn] = cand["forward"]["seq"], cand["reverse"]["seq"]
            plan[(assay, i)] = (fn, rn)
    records = parse_primer_blast(queries)
    summary = dict(created_utc=datetime.now(timezone.utc).isoformat(), database="refseq_rna",
                   entrez_query="Homo sapiens[organism]", biopython=biopython_version,
                   blast=next(iter(records.values())).application + " " + next(iter(records.values())).version,
                   rule=dict(max_mismatch=MAX_MISMATCH, max_amplicon=MAX_AMPLICON),
                   request_mode="single request" if (BLAST / "primers.xml.gz").exists() else "stored batch requests (fallback)",
                   xml_sha256={p.name: sha256(p) for p in sorted(BLAST.glob("primers*.xml.gz"))},
                   query_sha256={p.name: sha256(p) for p in sorted(BLAST.glob("primers*-query.fasta"))}, assays={})
    for (assay, i), (fn, rn) in plan.items():
        sites_f = list(primer_sites(records[fn], queries[fn]))
        sites_r = list(primer_sites(records[rn], queries[rn]))
        prods = predicted_products(sites_f, sites_r)
        target = assay.split("-")[0] if assay.startswith("TFEB") else assay
        on = [p for p in prods if p["gene"] == target]
        off = [p for p in prods if p["gene"] != target]
        entry = dict(candidate=i, forward=queries[fn], reverse=queries[rn], forward_sites=len(sites_f),
                     reverse_sites=len(sites_r), on_target_products=on, off_target_products=off,
                     listing={k: dict(alignments=len(records[k].alignments),
                                      max_listed_e=max((min(h.expect for h in a.hsps) for a in records[k].alignments), default=None))
                              for k in (fn, rn)})
        summary["assays"].setdefault(assay, []).append(entry)
    write_json(BLAST / "primer-specificity.json", summary)
    for assay, entries in summary["assays"].items():
        for e in entries:
            sizes = sorted({(p["accession"], p["size"]) for p in e["on_target_products"]})
            print(f"{assay:16s} c{e['candidate']} on-target {len(e['on_target_products'])} off-target {len(e['off_target_products'])}"
                  f" {[f'{a}:{s}' for a, s in sizes][:6]}")


def identity_vector(hsp, n):
    """Per-position identity of a 19-mer query along the alignment (False if unaligned or mismatched)."""
    vec = [False] * n
    qpos = min(hsp.query_start, hsp.query_end) - 1
    for qc, mc in zip(hsp.query, hsp.match):
        if qc != "-":
            if mc == "|":
                vec[qpos] = True
            qpos += 1
    return vec


def cmd_sirna():
    candidates = json.loads((OUT / "sirna-candidates.json").read_text(encoding="utf-8"))
    queries = {}
    for gene, info in candidates["genes"].items():
        for cand in info["candidates"]:
            queries[cand["id"]] = cand["target19"]
    records = parse(submit("sirna", queries), queries)
    summary = dict(created_utc=datetime.now(timezone.utc).isoformat(), database="refseq_rna",
                   entrez_query="Homo sapiens[organism]", biopython=biopython_version,
                   blast=next(iter(records.values())).application + " " + next(iter(records.values())).version,
                   xml_sha256=sha256(BLAST / "sirna.xml.gz"), query_sha256=sha256(BLAST / "sirna-query.fasta"), targets={})
    for gene, info in candidates["genes"].items():
        for cand in info["candidates"]:
            rec, seq = records[cand["id"]], cand["target19"]
            flagged, passenger, own = [], [], []
            for aln in rec.alignments:
                symbol = gene_of(aln.hit_def)
                for hsp in aln.hsps:
                    vec = identity_vector(hsp, len(seq))
                    n_id = sum(vec)
                    seed = all(vec[11:18])                        # target positions 12-18 (1-based)
                    strand = "plus" if hsp.sbjct_start <= hsp.sbjct_end else "minus"
                    near = (len(seq) - n_id) <= MAX_MISMATCH
                    seed_hit = seed and n_id >= 16 and strand == "plus"
                    if not (near or seed_hit):
                        continue
                    item = dict(accession=aln.accession, gene=symbol, title=aln.hit_def[:120], strand=strand,
                                identities=n_id, seed_match=seed, rule="<=2 mismatches" if near else "seed+>=16/19")
                    if symbol == gene:
                        own.append(item)
                    elif strand == "plus":
                        flagged.append(item)
                    else:
                        passenger.append(item)
            summary["targets"][cand["id"]] = dict(gene=gene, target19=seq, own_gene_transcripts=len(own),
                                                  off_target_flags=flagged, passenger_flags=passenger,
                                                  listing=dict(alignments=len(rec.alignments),
                                                               max_listed_e=max((min(h.expect for h in a.hsps) for a in rec.alignments), default=None)))
    write_json(BLAST / "sirna-specificity.json", summary)
    for tid, e in summary["targets"].items():
        print(f"{tid:14s} own {e['own_gene_transcripts']:2d} passenger flags {len(e['passenger_flags']):3d} off-target flags {len(e['off_target_flags'])}"
              f" {[(f['gene'], f['accession'], f['identities']) for f in e['off_target_flags']][:4]}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "primers":
        cmd_primers()
    elif mode == "primers-batches":
        cmd_primer_batches()
    elif mode == "sirna":
        cmd_sirna()
    else:
        raise SystemExit(__doc__)
