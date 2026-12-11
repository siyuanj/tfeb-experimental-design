"""Shared helpers for the oligo design scripts (NCBI retrieval, hashing, in-silico PCR).

All network access goes through fetch(); records are cached under
设计/oligos-v5/ncbi/ and never overwritten, so a rerun reproduces the same
inputs. Only accession numbers are sent to NCBI.
"""

import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "设计/oligos-v5"
NCBI = OUT / "ncbi"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "tfeb-oligo-design"  # generic client name; no personal details are sent
_LAST = [0.0]

# Primer-BLAST-style conditions used throughout (50 mM monovalent, 1.5 mM Mg2+,
# 0.6 mM dNTP, 50 nM oligo); primer3-py applies the SantaLucia 1998 parameters.
MAX_UNALIGNED = 5  # tolerated terminal mRNA bases without a genomic counterpart
SALT = dict(mv_conc=50.0, dv_conc=1.5, dntp_conc=0.6, dna_conc=50.0)

# Human mRNA accessions to resolve to their current RefSeq version.
GENES = {
    "MCOLN1": "NM_020533", "LAMP1": "NM_005561", "CTSD": "NM_001909",
    "SQSTM1": "NM_003900", "TFE3": "NM_006521", "RPLP0": "NM_001002",
    "HPRT1": "NM_000194", "TBP": "NM_003194", "RPTOR": "NM_020761",
    "RICTOR": "NM_152756", "PRKAA1": "NM_006251", "PRKAA2": "NM_006252",
    "TFEB": "NM_007162.3",
}


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256(path):
    return sha256_bytes(Path(path).read_bytes())


def _throttle():
    wait = 0.4 - (time.time() - _LAST[0])
    if wait > 0:
        time.sleep(wait)
    _LAST[0] = time.time()


def eutils(endpoint, **params):
    """GET an E-utilities endpoint with a polite delay and one retry."""
    params["tool"] = TOOL
    url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
    for attempt in range(3):
        _throttle()
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                return response.read()
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2 + 3 * attempt)


def fetch(accession, name=None, **extra):
    """Return the cached GenBank text of an accession, downloading it once."""
    path = NCBI / ((name or accession) + ".gb")
    if not path.exists():
        params = dict(db="nuccore", id=accession, rettype="gb", retmode="text")
        params.update(extra)
        data = eutils("efetch.fcgi", **params)
        assert data.startswith(b"LOCUS"), data[:200]
        NCBI.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return path


def read_record(path):
    return SeqIO.read(path, "genbank")


def exon_blocks(record):
    """Exon intervals of an mRNA record as (start0, end0) tuples on the mRNA."""
    exons = sorted((int(f.location.start), int(f.location.end)) for f in record.features if f.type == "exon")
    if not exons:
        raise ValueError(f"{record.id} has no exon features")
    assert exons[0][0] == 0 and exons[-1][1] == len(record.seq), (record.id, exons[:2], exons[-1])
    assert all(a[1] == b[0] for a, b in zip(exons, exons[1:])), f"{record.id}: exons do not tile the mRNA"
    return exons


def cds_interval(record):
    cds = [f for f in record.features if f.type == "CDS"]
    assert len(cds) == 1
    return int(cds[0].location.start), int(cds[0].location.end)


def revcomp(seq):
    return str(Seq(seq).reverse_complement())


def find_all(seq, sub):
    """All (possibly overlapping) start positions of sub in seq."""
    out, i = [], seq.find(sub)
    while i >= 0:
        out.append(i)
        i = seq.find(sub, i + 1)
    return out


def insilico_pcr(template, fwd, rev, max_size=4000):
    """Exact-match products of a primer pair on one strand of a linear template.

    Returns a list of (start0, end0_exclusive, amplicon) for fwd matching the
    given strand and rev matching its reverse complement downstream; the
    reverse-strand orientation is covered by calling with the reverse
    complement of the template.
    """
    products = []
    rc = revcomp(rev)
    for s in find_all(template, fwd):
        for e in find_all(template, rc):
            end = e + len(rc)
            if s < end and end - s <= max_size:
                products.append((s, end, template[s:end]))
    return products


def write_json(path, payload):
    Path(path).write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def version_of(record):
    return record.id  # e.g. NM_020533.3


# Gene-span coordinates on the GRCh38 primary assembly (NCBI Gene esummary,
# retrieved 2026-12-05). Regions are fetched in gene orientation, so a minus-
# strand gene is read 5'->3' along the record.
GENOMIC = {
    "MCOLN1": ("NC_000019.10", 7522623, 7534008, 1), "LAMP1": ("NC_000013.11", 113297238, 113323671, 1),
    "CTSD": ("NC_000011.10", 1752754, 1763926, 2), "SQSTM1": ("NC_000005.10", 179806392, 179838077, 1),
    "TFE3": ("NC_000023.11", 49028725, 49043356, 2), "RPLP0": ("NC_000012.12", 120196698, 120201110, 2),
    "HPRT1": ("NC_000023.11", 134460164, 134500667, 1), "TBP": ("NC_000006.12", 170554368, 170572858, 1),
    "RPTOR": ("NC_000017.11", 80544837, 80966367, 1), "RICTOR": ("NC_000005.10", 38937919, 39074398, 2),
    "PRKAA1": ("NC_000005.10", 40759388, 40798373, 2), "PRKAA2": ("NC_000001.11", 56645313, 56715334, 1),
    "TFEB": ("NC_000006.12", 41683977, 41736222, 2),
}


def genomic_record(symbol):
    acc, lo, hi, strand = GENOMIC[symbol]
    name = f"{symbol}_genomic_{acc}_{lo}-{hi}_{'minus' if strand == 2 else 'plus'}"
    return read_record(fetch(acc, name=name, seq_start=lo, seq_stop=hi, strand=strand))


def genomic_map(symbol, mrna_record):
    """Return (genomic record, exon parts, unaligned_5p_nt).

    The exon join extracted from the genomic record must equal the RefSeq mRNA,
    except that up to MAX_UNALIGNED terminal mRNA bases may lack a genomic
    counterpart (RefSeq keeps such bases when they do not align). Any other
    difference raises, because genomic product sizes would then be unreliable.
    """
    genomic = genomic_record(symbol)
    wanted = mrna_record.id
    hits = [f for f in genomic.features if f.type == "mRNA" and wanted in f.qualifiers.get("transcript_id", [])]
    assert len(hits) == 1, (symbol, wanted, len(hits))
    spliced = str(hits[0].extract(genomic.seq)).upper()
    mrna = str(mrna_record.seq).upper()
    if spliced == mrna:
        offset = 0
    elif mrna.startswith(spliced) and len(mrna) - len(spliced) <= MAX_UNALIGNED:
        offset = 0
    elif mrna.endswith(spliced) and len(mrna) - len(spliced) <= MAX_UNALIGNED:
        offset = len(mrna) - len(spliced)
    else:
        raise AssertionError(f"{symbol}: genomic exon join differs from {wanted}")
    parts = [(int(p.start), int(p.end)) for p in hits[0].location.parts]
    assert all(p.strand == 1 for p in hits[0].location.parts)
    return genomic, parts, offset


def mrna_to_genomic(parts, pos, offset=0):
    """Map a 0-based mRNA position to a 0-based position in the genomic record."""
    pos -= offset
    if pos < 0:
        raise ValueError("position lies in an unaligned 5' terminal base")
    walked = 0
    for start, end in parts:
        if pos < walked + (end - start):
            return start + (pos - walked)
        walked += end - start
    raise ValueError("position lies in an unaligned 3' terminal base")
