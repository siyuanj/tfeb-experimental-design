#!/usr/bin/env python3
"""Design a 4xCLEAR firefly-luciferase reporter and its mutant control in pGL3-Promoter.

Run from the repository root:
    "/Volumes/Work/课程/10-18 分子生物学实验/.venv-plasmid/bin/python" -I scripts/B-oligos/design_clear_reporter.py

Inputs (NCBI records saved under 资料/序列/): pGL3-Promoter U47298.2 and pRL-TK AF025846.2.
Design: four copies of the 10-bp palindromic CLEAR motif GTCACGTGAC (the motif used in the
published 4xCLEAR luciferase reporter, Addgene #66800) separated by short spacers are cloned
as annealed oligonucleotides between the unique NheI and XhoI sites upstream of the SV40
promoter. A matched mutant array replaces the CACGTG E-box core. Every sequence below is
checked by simulation; no oligonucleotide or plasmid has been tested in the laboratory.
"""

import hashlib
import itertools
import json
import re
from pathlib import Path

import primer3
from Bio import SeqIO
from Bio.Restriction import Analysis, RestrictionBatch
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "设计/reporter-v5"
VECTOR = ROOT / "资料/序列/U47298.2.gb"
RENILLA = ROOT / "资料/序列/AF025846.2.gb"
CLEAR = "GTCACGTGAC"
CLEAR_MUT = "GTCAATATAC"   # CACGTG core replaced; the flanking GTCA...AC is kept
# Diagnostic-PCR conditions used elsewhere in the report (OneTaq colony PCR).
SCREEN_TM = dict(mv_conc=50.0, dv_conc=1.8, dntp_conc=0.8, dna_conc=200.0)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rc(seq):
    return str(Seq(seq).reverse_complement())


def ebox_cores(seq):
    """Positions of every CANNTG hexamer (E-box) in seq."""
    return [m.start() for m in re.finditer(r"(?=CA..TG)", seq)]


def choose_spacer(core):
    """First 6-mer (lexicographic over ACGT) satisfying the stated spacer rules."""
    banned = ["GCTAGC", "CTCGAG", "CCCGGG", "GGTACC", "GAGCTC", "ACGCGT", "AGATCT"]
    for tup in itertools.product("ACGT", repeat=6):
        sp = "".join(tup)
        if sp.count("G") + sp.count("C") != 2 or re.search(r"(.)\1\1", sp):
            continue
        array = sp.join([core] * 4)
        if any(b in array for b in banned):
            continue
        # no E-box other than those inside the motif copies (none in the mutant array)
        expected = 4 if core == CLEAR else 0
        if len(ebox_cores(array)) != expected:
            continue
        return sp
    raise RuntimeError("no spacer")


def main():
    rec = SeqIO.read(VECTOR, "genbank")
    vec = str(rec.seq).upper()
    assert len(vec) == 5010 and rec.id == "U47298.2"
    batch = RestrictionBatch(["NheI", "XhoI", "SmaI", "KpnI", "SacI", "MluI", "BglII"])
    cuts = {str(e): [p for p in sites] for e, sites in Analysis(batch, rec.seq, linear=False).full().items()}
    assert len(cuts["NheI"]) == 1 and len(cuts["XhoI"]) == 1 and len(cuts["SmaI"]) == 1
    nhe_cut = cuts["NheI"][0] - 1   # Biopython reports the 1-based first base after the cut
    xho_cut = cuts["XhoI"][0] - 1
    assert vec[nhe_cut - 1:nhe_cut + 5] == "GCTAGC" and vec[xho_cut - 1:xho_cut + 5] == "CTCGAG"
    removed = vec[nhe_cut:xho_cut]            # 11 nt between the two cut points (contains SmaI)
    spacer = choose_spacer(CLEAR)
    assert choose_spacer(CLEAR_MUT) == spacer
    constructs = {}
    oligos = []
    for name, core in (("pGL3P-4xCLEAR", CLEAR), ("pGL3P-4xCLEAR-mut", CLEAR_MUT)):
        payload = spacer.join([core] * 4)
        top = "CTAGC" + payload + "C"                       # 5' CTAG overhang (NheI), ends with C of XhoI C^TCGAG
        bottom = rc(top[4:] + "TCGA")                       # 5' TCGA overhang (XhoI)
        assert len(top) == len(bottom)
        # Annealed duplex: both strands must pair over top[4:] and bottom[4:]
        assert rc(bottom[4:]) == top[4:]
        assert top[:4] == "CTAG" and bottom[:4] == "TCGA"
        final = vec[:nhe_cut] + top + vec[xho_cut:]
        # Cohesive ends must pair with the vector's own ends: the insert's top overhang equals the
        # bases removed from the NheI side, and its bottom overhang pairs with the vector's XhoI overhang.
        assert top[:4] == vec[nhe_cut:nhe_cut + 4]
        assert rc(bottom) == top[4:] + vec[xho_cut:xho_cut + 4]
        constructs[name] = dict(seq=final, payload=payload, top=top, bottom=bottom)
        oligos += [dict(name=f"{name}-top", sequence_5to3=top), dict(name=f"{name}-bottom", sequence_5to3=bottom)]
    # Checks on every final plasmid
    pcr = {}
    primer_sites = {}
    for f in rec.features:
        if f.type == "primer_bind":
            label = f.qualifiers["note"][0]
            if "RV primer3" in label:
                primer_sites["RVprimer3"] = (int(f.location.start), int(f.location.end), str(f.extract(rec.seq)).upper())
            if "GL primer2" in label:
                primer_sites["GLprimer2"] = (int(f.location.start), int(f.location.end), str(f.extract(rec.seq)).upper())  # minus-strand feature: extract() is already 5'->3'
    rv = primer_sites["RVprimer3"][2]
    gl = primer_sites["GLprimer2"][2]  # as written on the bottom strand, 5'->3'
    assert rv == "CTAGCAAAATAGGCTGTCCC" and gl == "CTTTATGTTTTTGGCGTCTTCCA"
    luc = next(f for f in rec.features if f.type == "CDS" and f.location.start == 279)
    luc_seq = str(luc.extract(rec.seq)).upper()
    checks = {}
    for name, c in {"pGL3-Promoter": dict(seq=vec), **constructs}.items():
        seq = c["seq"]
        n = len(seq)
        # PCR: RVprimer3 forward (top strand), GLprimer2 reverse (binds top strand as rc)
        fwd_pos = [m.start() for m in re.finditer(f"(?={rv})", seq + seq[:len(rv) - 1]) if m.start() < n]
        rev_site = rc(gl)
        rev_pos = [m.start() for m in re.finditer(f"(?={rev_site})", seq + seq[:len(rev_site) - 1]) if m.start() < n]
        assert len(fwd_pos) == 1 and len(rev_pos) == 1
        size = (rev_pos[0] + len(rev_site) - fwd_pos[0]) % n
        pcr[name] = size
        analysis = {str(e): len(p) for e, p in Analysis(batch, Seq(seq), linear=False).full().items()}
        # luc+ ORF must be intact and still in frame after the shift
        shift = n - len(vec)
        luc_new = seq[279 + shift:1932 + shift]
        checks[name] = dict(length_bp=n, nhei_xhoi_sites=(analysis["NheI"], analysis["XhoI"]), smai_sites=analysis["SmaI"],
                            luc_orf_identical=luc_new == luc_seq, ebox_hexamers_in_payload=(
                                len(ebox_cores(c["payload"])) if "payload" in c else None))
        assert luc_new == luc_seq
    assert checks["pGL3P-4xCLEAR"]["smai_sites"] == 0 and checks["pGL3P-4xCLEAR"]["nhei_xhoi_sites"] == (1, 1)
    assert checks["pGL3P-4xCLEAR-mut"]["ebox_hexamers_in_payload"] == 0
    assert checks["pGL3P-4xCLEAR"]["ebox_hexamers_in_payload"] == 4
    # Primer thermodynamics for the two sequencing/screening primers
    prim = {}
    for pname, seq in (("RVprimer3", rv), ("GLprimer2", gl)):
        hp = primer3.calc_hairpin(seq, **SCREEN_TM)
        hd = primer3.calc_homodimer(seq, **SCREEN_TM)
        prim[pname] = dict(sequence_5to3=seq, length_nt=len(seq), tm_c=round(primer3.calc_tm(seq, **SCREEN_TM), 1),
                           gc_percent=round(100 * sum(seq.count(b) for b in "GC") / len(seq), 1),
                           hairpin_tm_c=round(hp.tm, 1) if hp.structure_found else None,
                           homodimer_tm_c=round(hd.tm, 1) if hd.structure_found else None,
                           site_source="GenBank U47298.2 primer_bind feature (Promega RV primer 3 / GL primer 2)")
    # Heterodimer between the two primers
    het = primer3.calc_heterodimer(rv, gl, **SCREEN_TM)
    OUT.mkdir(parents=True, exist_ok=True)
    # GenBank outputs: shift original features and add the CLEAR copies
    for name, c in constructs.items():
        seq = c["seq"]
        delta = len(seq) - len(vec)
        record = SeqRecord(Seq(seq), id=name, name=name[:16].replace("-", "_"),
                           description=f"{name} reporter (pGL3-Promoter U47298.2 with NheI-XhoI insert; computational design)",
                           annotations={"molecule_type": "DNA", "topology": "circular"})
        for f in rec.features:
            s, e = int(f.location.start), int(f.location.end)
            if f.type == "source":
                continue
            if f.type == "misc_feature":    # multiple cloning site: extend over the insert
                s2, e2 = s, e + delta
            elif s >= xho_cut:
                s2, e2 = s + delta, e + delta
            elif e <= nhe_cut:
                s2, e2 = s, e
            else:
                continue
            record.features.append(SeqFeature(FeatureLocation(s2, e2, f.location.strand), type=f.type, qualifiers=dict(f.qualifiers)))
        core = CLEAR if name == "pGL3P-4xCLEAR" else CLEAR_MUT
        pos = nhe_cut + 5
        for k in range(4):
            a = pos + k * (len(core) + len(spacer))
            assert seq[a:a + len(core)] == core
            record.features.append(SeqFeature(FeatureLocation(a, a + len(core), 1), type="protein_bind",
                                              qualifiers={"label": [("CLEAR" if core == CLEAR else "CLEAR-mut") + f" copy {k + 1}"],
                                                          "note": ["design choice; consensus GTCACGTGAC" if core == CLEAR else "E-box core CACGTG replaced by ATAT"]}))
        SeqIO.write(record, OUT / f"{name}.gb", "genbank")
        (OUT / f"{name}.fasta").write_text(f">{name} {len(seq)} bp\n{seq}\n", encoding="utf-8")
    # Table
    rows = [dict(name=o["name"], sequence_5to3=o["sequence_5to3"], length_nt=len(o["sequence_5to3"]),
                 notes="5' end carries CTAG (NheI overhang)" if o["name"].endswith("top") else "5' end carries TCGA (XhoI overhang)")
            for o in oligos]
    with (OUT / "reporter_oligos.tsv").open("w", encoding="utf-8") as h:
        h.write("name\tsequence_5to3\tlength_nt\tnotes\n")
        for r in rows:
            h.write(f"{r['name']}\t{r['sequence_5to3']}\t{r['length_nt']}\t{r['notes']}\n")
    # Renilla control record: identity only
    ren = SeqIO.read(RENILLA, "genbank")
    ren_cds = [f for f in ren.features if f.type == "CDS"]
    record = dict(
        status="passed", scope="In-silico design and simulation; no oligonucleotide or plasmid was tested",
        motif=dict(core=CLEAR, mutant=CLEAR_MUT, spacer=spacer, copies=4,
                   source="CLEAR consensus as annotated for Addgene plasmid 66800 (4XCLEAR-luciferase reporter, pGL3 backbone, HTK promoter)"),
        vector=dict(accession="U47298.2", length_bp=len(vec), nheI_cut_after_1based=nhe_cut, xhoI_cut_after_1based=xho_cut,
                    removed_between_cuts=removed, sha256=sha256(VECTOR)),
        control_vector=dict(accession="AF025846.2", length_bp=len(ren.seq), cds=[str(f.location) for f in ren_cds],
                            sha256=sha256(RENILLA)),
        constructs={k: dict(length_bp=len(v["seq"]), payload=v["payload"], payload_bp=len(v["payload"]),
                            top=v["top"], bottom=v["bottom"], checks=checks[k]) for k, v in constructs.items()},
        control_pGL3_promoter_checks=checks["pGL3-Promoter"],
        screening_pcr_bp=pcr,
        # Tandem direct repeats can mis-anneal into 2-6 copy inserts; each copy adds len(motif)+len(spacer) bp.
        copy_number_pcr_bp={str(n): pcr["pGL3-Promoter"] - len(removed) + 5 + (len(CLEAR) * n + len(spacer) * (n - 1)) + 1
                            for n in range(2, 7)},
        screening_primers=prim,
        screening_primer_heterodimer_tm_c=round(het.tm, 1) if het.structure_found else None,
        tm_conditions=SCREEN_TM, primer3_py=primer3.__version__, script_sha256=sha256(__file__),
    )
    (OUT / "reporter_verification.json").write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(dict(spacer=spacer, pcr=pcr, lengths={k: len(v["seq"]) for k, v in constructs.items()}, primers=prim,
                          checks=checks), ensure_ascii=False, indent=1))
    for r in rows:
        print(r["name"], r["sequence_5to3"], r["length_nt"])


if __name__ == "__main__":
    main()
