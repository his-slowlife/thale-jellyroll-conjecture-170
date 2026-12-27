#!/usr/bin/env python3
"""
audit_step1.py -- Step 1 audit for Claude Conjectures #170.

Inputs : files downloaded by scripts/download_data.py (see manifest.json)
Outputs: <repo>/audit/*.tsv, *.json, step1_audit_summary.md

Run:  <repo>/.venv/bin/python scripts/audit_step1.py
Requires: biopython (venv), numpy, BLAST+ (blastp/makeblastdb), HMMER (hmmsearch),
          Prodigal, DSSP (mkdssp; needs /var/cache/libcifpp/components.cif).

Every threshold below is fixed here, before inspecting results, and is reported
as a computed heuristic, not as the (unpublished) scoring used on the #170 page.
"""
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import urllib.parse
from collections import Counter, defaultdict

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
DATA = os.path.join(ROOT, "data")
AUD = os.path.join(ROOT, "audit")
TMP = os.path.join(AUD, "tmp")
os.makedirs(TMP, exist_ok=True)

GEN = os.path.join(DATA, "genome")
GFF = os.path.join(GEN, "GCF_003015185.1_ASM301518v1_genomic.gff")
FAA = os.path.join(GEN, "GCF_003015185.1_ASM301518v1_protein.faa")
FNA = os.path.join(GEN, "GCF_003015185.1_ASM301518v1_genomic.fna")
CHROM = "NZ_CP027860.1"
OPERON = (538902, 542286)
FLANK = 10000

# ---------------------------------------------------------------------------
# Tag criteria. The #170 page says tags are "IFxDGFE-like" motifs scored with a
# nine-position matrix trained on whole domains; the matrix is not published on
# the page. We therefore report a panel of explicit regex criteria, fixed in
# advance, and compare each count with the claimed 87.
# ---------------------------------------------------------------------------
TAG_CRITERIA = {
    # name: (regex, description)
    "S1_strict_IF.DGFE_anywhere": (r"IF.DGFE", "strict 'IFxDGFE' literal, anywhere in protein"),
    "S2_strict_IF.DGFE_end_within_3_of_Cterm": (r"IF.DGFE.{0,3}$", "strict 'IFxDGFE', motif end <=3 residues from C terminus"),
    "R1_xF.DGFE_0to1_after": (r".F.DGFE.?$", "C-terminal xFxDGFE with 0-1 residue after"),
    "R2_xF.[DN]GFE_0to1_after": (r".F.[DN]GFE.?$", "allow D/N at position 4"),
    "R3_xF.[DN][GS]FE_0to1_after": (r".F.[DN][GS]FE(.{0,1})$", "allow D/N and G/S (primary relaxed criterion)"),
    "R4_x[FY].[DN][GS]FE_0to1_after": (r".[FY].[DN][GS]FE.?$", "R3 plus Y at the F position"),
    "R5_xF.[DN][GS]FE_0to2_after": (r".F.[DN][GS]FE.{0,2}$", "R3 allowing up to 2 residues after"),
    "R6_x[FILMVY].[DN][GS][FY]E_0to1_after": (r".[FILMVY].[DN][GS][FY]E.?$", "broad hydrophobic/[FY] variant"),
    "R7_xF.[DN][GS]FE_end_within_25": (r".F.[DN][GS]FE", "R3 motif whose end is within 25 residues of the C terminus (internal-near-C-term allowed)"),
}
PRIMARY = "R3_xF.[DN][GS]FE_0to1_after"

KD = {  # Kyte-Doolittle hydropathy
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4,
    "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
    "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2, "X": 0.0, "U": 2.5, "B": -3.5, "Z": -3.5,
}


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def parse_attrs(s):
    return {k: urllib.parse.unquote(v) for k, v in (kv.split("=", 1) for kv in s.split(";") if "=" in kv)}


def load_gff_cds():
    rows = []
    for line in open(GFF):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        a = parse_attrs(f[8])
        rows.append({
            "seqid": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6],
            "locus_tag": a.get("locus_tag"), "old_locus_tag": a.get("old_locus_tag"),
            "protein_id": a.get("protein_id"), "product": a.get("product", ""),
            "gene": a.get("gene", ""), "pseudo": "pseudo=true" in f[8],
            "partial": "partial=true" in f[8], "inference": a.get("inference", ""),
        })
    return rows


def load_json_maybe_gz(path):
    raw = open(path, "rb").read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return json.loads(raw)


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw)


# ---------------------------------------------------------------------------
# Signal peptide: UniProt annotation (recorded there as SignalP/other prediction)
# plus an explicit local heuristic for proteins without a UniProt record.
# ---------------------------------------------------------------------------
def heuristic_signal(seq):
    """HEURISTIC estimate (NOT SignalP).
    Rules (fixed): (1) n-region: net charge of residues 1-5 >= +1 (K/R = +1, D/E = -1);
    (2) h-region: a 7-residue window starting between positions 4 and 18 with mean
    Kyte-Doolittle >= 1.6; (3) cleavage: an Ala/Gly/Ser/Cys/Thr at one of the positions
    15-32 (candidate cleavage site, -1 position relative to the mature N terminus).
    Returns (bool, detail)."""
    s = seq[:40]
    ncharge = sum(1 if c in "KR" else -1 if c in "DE" else 0 for c in s[:5])
    best = None
    for st in range(3, 18):
        w = s[st:st + 7]
        if len(w) < 7:
            break
        m = sum(KD.get(c, 0) for c in w) / 7
        if best is None or m > best[0]:
            best = (m, st + 1)
    small = [i + 1 for i, c in enumerate(s) if 14 <= i <= 31 and c in "AGSCT"]
    ok = ncharge >= 1 and best is not None and best[0] >= 1.6 and len(small) > 0
    return ok, f"ncharge={ncharge};best_h_window_start={best[1] if best else None};best_h_meanKD={best[0]:.2f}" if best else f"ncharge={ncharge}"


def parse_dssp(path):
    lines = open(path).read().split("\n")
    i = [k for k, l in enumerate(lines) if l.startswith("  #  RESIDUE")][0]
    res = []
    for l in lines[i + 1:]:
        if len(l) < 40 or l[13] == "!":
            continue
        try:
            num = int(l[5:10])
        except ValueError:
            continue
        res.append({"idx": int(l[0:5]), "num": num, "chain": l[11], "aa": l[13],
                    "ss": l[16] if l[16] != " " else "C",
                    "bp1": l[25:29].strip(), "bp2": l[29:33].strip(), "acc": l[35:38].strip()})
    return res


def main():
    summary = {"notes": []}
    cds = load_gff_cds()
    proteins = {r.id: str(r.seq) for r in SeqIO.parse(FAA, "fasta")}
    pdesc = {r.id: r.description[len(r.id):].strip() for r in SeqIO.parse(FAA, "fasta")}
    pid2cds = defaultdict(list)
    for c in cds:
        if c["protein_id"]:
            pid2cds[c["protein_id"]].append(c)

    # ---------------- UniProt proteome ----------------
    up_path = os.path.join(DATA, "uniprot", "Ahniella_affigens_UP000241074_all.tsv")
    up_rows = list(csv.DictReader(open(up_path), delimiter="\t"))
    wp2up = {}
    for r in up_rows:
        for wp in re.findall(r"WP_\d+\.\d+", r.get("RefSeq", "")):
            wp2up.setdefault(wp, r)
    seq2up = {r["Sequence"]: r for r in up_rows if r.get("Sequence")}

    def up_for(pid):
        return wp2up.get(pid) or seq2up.get(proteins.get(pid, ""))

    summary["uniprot_proteome"] = {
        "proteome_id": "UP000241074",
        "n_entries": len(up_rows),
        "refseq_proteins": len(proteins),
        "refseq_proteins_mapped_by_WP_or_identical_sequence": sum(1 for p in proteins if up_for(p)),
    }

    # ---------------- 1. operon window ----------------
    lo, hi = OPERON
    win = [c for c in cds if c["seqid"] == CHROM and c["end"] >= lo - FLANK and c["start"] <= hi + FLANK]
    win.sort(key=lambda c: c["start"])
    op_rows = []
    for c in win:
        pid = c["protein_id"]
        seq = proteins.get(pid, "")
        if c["end"] < lo:
            where = "upstream_flank"
        elif c["start"] > hi:
            where = "downstream_flank"
        else:
            where = "inside_window"
        u = up_for(pid) if pid else None
        hsig = heuristic_signal(seq) if seq else (None, "")
        op_rows.append({
            "region": where, "locus_tag": c["locus_tag"], "old_locus_tag": c["old_locus_tag"],
            "protein_id": pid, "seqid": c["seqid"], "start": c["start"], "end": c["end"], "strand": c["strand"],
            "aa_length": len(seq) if seq else None, "product_refseq": c["product"], "gene": c["gene"],
            "inference": c["inference"],
            "n_terminal_25": seq[:25], "c_terminal_30": seq[-30:],
            "c_terminal_tag_R3": bool(re.search(TAG_CRITERIA[PRIMARY][0], seq)) if seq else None,
            "uniprot_acc": u["Entry"] if u else "",
            "uniprot_name": u["Protein names"] if u else "",
            "uniprot_signal": u["Signal peptide"] if u else "",
            "uniprot_transmembrane": u["Transmembrane"] if u else "",
            "heuristic_signal_NOT_SignalP": hsig[0], "heuristic_detail": hsig[1],
        })
    write_tsv(os.path.join(AUD, "operon_window_genes.tsv"), op_rows, list(op_rows[0].keys()))
    inside = [r for r in op_rows if r["region"] == "inside_window"]
    summary["operon"] = {
        "window": f"{CHROM}:{lo}-{hi}",
        "n_CDS_fully_or_partly_inside_window": len(inside),
        "inside": [{k: r[k] for k in ("locus_tag", "protein_id", "start", "end", "strand", "aa_length", "product_refseq")} for r in inside],
        "window_boundaries_coincide_with_CDS_boundaries": {
            "start_equals_a_CDS_start": any(r["start"] == lo for r in inside),
            "end_equals_a_CDS_end": any(r["end"] == hi for r in inside),
        },
        "same_strand_inside": len({r["strand"] for r in inside}) == 1,
        "intergenic_gaps_inside_bp": [inside[i + 1]["start"] - inside[i]["end"] - 1 for i in range(len(inside) - 1)],
    }

    # ---------------- 2. tagged proteins ----------------
    counts = {}
    hits_by_crit = {}
    for name, (rx, desc) in TAG_CRITERIA.items():
        if name == "R7_xF.[DN][GS]FE_end_within_25":
            hits = [p for p, s in proteins.items() if any(len(s) - m.end() <= 25 for m in re.finditer(rx, s))]
        else:
            hits = [p for p, s in proteins.items() if re.search(rx, s)]
        counts[name] = {"regex": rx, "description": desc, "n_proteins": len(hits),
                        "n_genes_CDS": sum(len(pid2cds[p]) for p in hits)}
        hits_by_crit[name] = set(hits)
    summary["tag_counts"] = counts
    summary["claimed_tagged_genes_on_page"] = 87

    primary_hits = sorted(hits_by_crit[PRIMARY])
    tag_rows = []
    for pid in sorted(set().union(*hits_by_crit.values())):
        s = proteins[pid]
        m = re.search(TAG_CRITERIA[PRIMARY][0], s)
        # locate motif for non-primary hits too
        mm = m or re.search(r".F.[DN][GS]FE", s[-30:])
        after = None
        motif_seq = None
        if m:
            motif_seq = m.group(0)[:-len(m.group(1))] if m.group(1) else m.group(0)
            after = len(m.group(1))
        u = up_for(pid)
        hsig, hdet = heuristic_signal(s)
        # downstream of FE: check for hydrophobic stretch (possible TM) -- only meaningful if tail exists
        tail = s[-after:] if after else ""
        crits = [k for k in TAG_CRITERIA if pid in hits_by_crit[k]]
        for c in pid2cds[pid]:
            tag_rows.append({
                "protein_id": pid, "locus_tag": c["locus_tag"], "seqid": c["seqid"], "start": c["start"],
                "end": c["end"], "strand": c["strand"], "aa_length": len(s),
                "product_refseq": c["product"], "c_terminal_20": s[-20:],
                "primary_R3_hit": pid in hits_by_crit[PRIMARY],
                "motif_R3": motif_seq or "", "residues_after_motif": after if after is not None else "",
                "criteria_matched": ",".join(crits),
                "uniprot_acc": u["Entry"] if u else "",
                "uniprot_signal": u["Signal peptide"] if u else "",
                "uniprot_transmembrane": u["Transmembrane"] if u else "",
                "heuristic_signal_NOT_SignalP": hsig, "heuristic_detail": hdet,
                "n_terminal_30": s[:30],
            })
    tag_rows.sort(key=lambda r: (r["seqid"], int(r["start"])))
    write_tsv(os.path.join(AUD, "tagged_proteins_A_affigens.tsv"), tag_rows, list(tag_rows[0].keys()))

    prim_rows = [r for r in tag_rows if r["primary_R3_hit"]]
    summary["primary_tag_set"] = {
        "criterion": PRIMARY, "regex": TAG_CRITERIA[PRIMARY][0],
        "n_proteins": len({r["protein_id"] for r in prim_rows}),
        "n_CDS": len(prim_rows),
        "residues_after_motif_distribution": dict(Counter(r["residues_after_motif"] for r in prim_rows)),
        "residue_immediately_after_FE": dict(Counter((r["c_terminal_20"][-1] if r["residues_after_motif"] else "(none)") for r in prim_rows)),
        "motif_position_counts": {
            "pos2_F": dict(Counter(r["motif_R3"][1] for r in prim_rows if r["motif_R3"])),
            "pos1": dict(Counter(r["motif_R3"][0] for r in prim_rows if r["motif_R3"])),
            "pos4_D/N": dict(Counter(r["motif_R3"][3] for r in prim_rows if r["motif_R3"])),
            "pos5_G/S": dict(Counter(r["motif_R3"][4] for r in prim_rows if r["motif_R3"])),
        },
        "with_uniprot_record": sum(1 for r in prim_rows if r["uniprot_acc"]),
        "with_uniprot_signal_annotation": sum(1 for r in prim_rows if r["uniprot_signal"]),
        "with_uniprot_TM_annotation": sum(1 for r in prim_rows if r["uniprot_transmembrane"]),
        "heuristic_signal_positive_among_without_uniprot_record": sum(1 for r in prim_rows if not r["uniprot_acc"] and r["heuristic_signal_NOT_SignalP"]),
        "without_uniprot_record": sum(1 for r in prim_rows if not r["uniprot_acc"]),
        "heuristic_signal_positive_all": sum(1 for r in prim_rows if r["heuristic_signal_NOT_SignalP"]),
    }
    # background: UniProt signal annotation across all mapped proteins
    mapped = [p for p in proteins if up_for(p)]
    summary["background_signal"] = {
        "all_refseq_proteins": len(proteins),
        "mapped_to_uniprot": len(mapped),
        "mapped_with_uniprot_signal": sum(1 for p in mapped if up_for(p)["Signal peptide"]),
        "heuristic_signal_positive_all_proteins": sum(1 for p in proteins if heuristic_signal(proteins[p])[0]),
        "heuristic_signal_positive_among_uniprot_signal_positive": None,
    }
    upsig = [p for p in mapped if up_for(p)["Signal peptide"]]
    summary["background_signal"]["heuristic_recall_on_uniprot_signal_positive"] = (
        f"{sum(1 for p in upsig if heuristic_signal(proteins[p])[0])}/{len(upsig)}")
    nosig = [p for p in mapped if not up_for(p)["Signal peptide"]]
    summary["background_signal"]["heuristic_positive_on_mapped_without_uniprot_signal"] = (
        f"{sum(1 for p in nosig if heuristic_signal(proteins[p])[0])}/{len(nosig)}")

    # identical / suffix relationships among primary hits
    rel = []
    ids = sorted({r["protein_id"] for r in prim_rows})
    for a in ids:
        for b in ids:
            if a != b and proteins[a].endswith(proteins[b]) :
                rel.append({"longer": a, "suffix_or_equal": b, "len_longer": len(proteins[a]), "len_shorter": len(proteins[b])})
    summary["primary_tag_set"]["suffix_relationships"] = rel

    # ---------------- 3. exosortase H ----------------
    ann_hits = []
    for c in cds:
        txt = " ".join([c["product"], c["gene"], c["inference"]]).lower()
        if any(k in txt for k in ["exosort", "xrth", "epsh", "pep-cterm", "sortase", "transpeptidase"]):
            ann_hits.append(c)
    # gene features (xrtH gene name is on the gene row)
    gene_hits = []
    for line in open(GFF):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 9 and f[2] == "gene" and re.search(r"xrt|exosort|sortase|pep-cterm", f[8], re.I):
            a = parse_attrs(f[8])
            gene_hits.append({"seqid": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6],
                              "locus_tag": a.get("locus_tag"), "gene": a.get("gene", "")})
    up_sort = [{"uniprot": r["Entry"], "name": r["Protein names"], "gene": r["Gene Names"], "refseq": r["RefSeq"],
                "length": r["Length"], "c_terminal_45": r["Sequence"][-45:]}
               for r in up_rows if re.search(r"exosort|sortase|PEP-CTERM", r["Protein names"] + " " + r["Gene Names"], re.I)]

    hmm_results = {}
    hmms = {
        "TIGR04177_exosortase_H": os.path.join(DATA, "interpro", "TIGR04177.hmm"),
        "PF07589_PEP_CTERM": os.path.join(DATA, "interpro", "PF07589.hmm"),
    }
    pf09721 = os.path.join(DATA, "interpro", "PF09721.hmm")
    if os.path.exists(pf09721):
        raw = open(pf09721, "rb").read()
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        open(os.path.join(TMP, "PF09721.hmm"), "wb").write(raw)
        hmms["PF09721_exosortase_EpsH"] = os.path.join(TMP, "PF09721.hmm")
    for name, hmm in hmms.items():
        tbl = os.path.join(AUD, "hmm", f"{name}.tbl")
        os.makedirs(os.path.dirname(tbl), exist_ok=True)
        run(["hmmsearch", "--tblout", tbl, "-E", "1e-3", hmm, FAA])
        hits = []
        for line in open(tbl):
            if line.startswith("#"):
                continue
            f = line.split()
            hits.append({"protein_id": f[0], "E_value": f[4], "score": f[5]})
        hmm_results[name] = hits
    # neighbourhood of xrtH
    xrt = [c for c in cds if c["protein_id"] == "WP_106891407.1"]
    neigh = []
    if xrt:
        x = xrt[0]
        chrom_cds = sorted([c for c in cds if c["seqid"] == x["seqid"]], key=lambda c: c["start"])
        i = chrom_cds.index(x)
        for c in chrom_cds[max(0, i - 5): i + 9]:
            seq = proteins.get(c["protein_id"], "")
            neigh.append({"locus_tag": c["locus_tag"], "protein_id": c["protein_id"], "start": c["start"], "end": c["end"],
                          "strand": c["strand"], "product": c["product"], "aa_length": len(seq), "c_terminal_25": seq[-25:],
                          "primary_tag_R3": bool(re.search(TAG_CRITERIA[PRIMARY][0], seq)) if seq else None})
    summary["exosortase"] = {
        "gff_cds_annotation_hits": [{k: c[k] for k in ("seqid", "start", "end", "strand", "locus_tag", "protein_id", "product", "gene", "inference")} for c in ann_hits],
        "gff_gene_hits": gene_hits,
        "uniprot_annotation_hits": up_sort,
        "hmmsearch_E<1e-3": hmm_results,
        "xrth_neighbourhood": neigh,
        "distance_xrth_to_operon_bp": (min(OPERON) - xrt[0]["end"]) if xrt else None,
    }

    # ---------------- 4. contigs ----------------
    contig_info = []
    af_faa = os.path.join(TMP, "af_models.faa")
    af_seqs = {}
    with open(af_faa, "w") as out:
        for acc in ["A0A7C5G353", "D9PLQ0", "A0A0Q9L7W7", "A0A357KMR9", "A0A1G6YD17", "A0A7W8FZL3"]:
            ents = load_json_maybe_gz(os.path.join(DATA, "alphafold", f"{acc}_prediction_api.json"))
            e = [x for x in ents if x["modelEntityId"] == f"AF-{acc}-F1"][0]
            af_seqs[acc] = e["sequence"]
            out.write(f">{acc}\n{e['sequence']}\n")
    run(["makeblastdb", "-in", af_faa, "-dbtype", "prot", "-out", os.path.join(TMP, "afdb")])
    # A. affigens vs AF models
    bl = run(["blastp", "-query", FAA, "-db", os.path.join(TMP, "afdb"), "-evalue", "1e-3",
              "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"]).stdout
    aah_vs_af = [dict(zip(["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"], l.split("\t"))) for l in bl.splitlines()]
    write_tsv(os.path.join(AUD, "blastp_A_affigens_vs_AF_models.tsv"), aah_vs_af, list(aah_vs_af[0].keys()) if aah_vs_af else ["qseqid"])

    for acc in ["JALCBJ010000087.1", "JALCBJ010000144.1", "JBGPBV010000002.1"]:
        gb = SeqIO.read(os.path.join(DATA, "contigs", f"{acc}.gb"), "genbank")
        fa = SeqIO.read(os.path.join(DATA, "contigs", f"{acc}.fasta"), "fasta")
        pgap = []
        for ft in gb.features:
            if ft.type == "CDS" and "translation" in ft.qualifiers:
                pgap.append({"id": ft.qualifiers.get("locus_tag", [""])[0] + "|" + ft.qualifiers.get("protein_id", [""])[0],
                             "start": int(ft.location.start) + 1, "end": int(ft.location.end),
                             "strand": "+" if ft.location.strand == 1 else "-",
                             "product": ft.qualifiers.get("product", [""])[0],
                             "seq": ft.qualifiers["translation"][0]})
        prod_faa = os.path.join(TMP, f"{acc}.prodigal.faa")
        run(["prodigal", "-i", os.path.join(DATA, "contigs", f"{acc}.fasta"), "-p", "meta", "-a", prod_faa,
             "-f", "gff", "-o", os.path.join(TMP, f"{acc}.prodigal.gff"), "-q"])
        prod = []
        for r in SeqIO.parse(prod_faa, "fasta"):
            d = r.description.split(" # ")
            prod.append({"id": r.id, "start": int(d[1]), "end": int(d[2]), "strand": "+" if d[3] == "1" else "-",
                         "product": "", "seq": str(r.seq).rstrip("*")})
        orf_rows = []
        for src, lst in (("PGAP", pgap), ("Prodigal_meta", prod)):
            for o in lst:
                s = o["seq"]
                motifs = [m.start() + 1 for m in re.finditer(r".F.[DN][GS]FE", s)]
                orf_rows.append({"contig": acc, "source": src, "orf": o["id"], "start": o["start"], "end": o["end"],
                                 "strand": o["strand"], "aa_length": len(s), "product": o["product"],
                                 "n_terminal_25": s[:25], "c_terminal_30": s[-30:],
                                 "motif_R3_like_positions": ",".join(map(str, motifs)),
                                 "motif_end_distance_to_Cterm": ",".join(str(len(s) - (p + 6)) for p in motifs)})
        # blast ORFs vs AF models
        q = os.path.join(TMP, f"{acc}.orfs.faa")
        with open(q, "w") as out:
            for o in pgap + prod:
                out.write(f">{o['id']}\n{o['seq']}\n")
        bl = run(["blastp", "-query", q, "-db", os.path.join(TMP, "afdb"), "-evalue", "1e-2",
                  "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"]).stdout
        blast_rows = [dict(zip(["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"], l.split("\t"))) for l in bl.splitlines()]
        write_tsv(os.path.join(AUD, f"contig_{acc}_orfs.tsv"), orf_rows, list(orf_rows[0].keys()))
        if blast_rows:
            write_tsv(os.path.join(AUD, f"contig_{acc}_blastp_vs_AF_models.tsv"), blast_rows, list(blast_rows[0].keys()))
        src = gb.annotations.get("source", "")
        contig_info.append({
            "contig": acc, "length_bp": len(gb.seq), "fasta_length_bp": len(fa.seq),
            "definition": gb.description, "organism_ncbi": src,
            "taxonomy_ncbi": gb.annotations.get("taxonomy", []),
            "keywords": gb.annotations.get("keywords", []),
            "n_CDS_PGAP": len(pgap), "n_ORF_prodigal_meta": len(prod),
            "annotated_by_PGAP": "Prokaryotic Genome Annotation Pipeline" in " ".join(str(x) for x in gb.annotations.get("comment", "").split("\n")),
            "orfs_with_Cterminal_motif_R3_like": [
                {k: r[k] for k in ("source", "orf", "start", "end", "strand", "aa_length", "c_terminal_30", "motif_R3_like_positions", "motif_end_distance_to_Cterm")}
                for r in orf_rows if r["motif_R3_like_positions"] and any(int(x) <= 30 for x in r["motif_end_distance_to_Cterm"].split(","))],
            "blastp_vs_AF_models_E<1e-2": blast_rows,
        })
    summary["contigs"] = contig_info

    # ---------------- 5. PDB ----------------
    from Bio.PDB import MMCIFParser
    import numpy as np
    parser = MMCIFParser(QUIET=True)
    pdb_info = []
    for p in ["8Q2A", "3ZYP", "6SXT", "2Y3N"]:
        e = json.load(open(os.path.join(DATA, "pdb", f"{p}_entry.json")))
        ents = []
        for k in ([1, 2] if p == "2Y3N" else [1]):
            pe = json.load(open(os.path.join(DATA, "pdb", f"{p}_polymer_entity_{k}.json")))
            src = pe.get("rcsb_entity_source_organism") or []
            ents.append({"entity": k, "description": pe.get("rcsb_polymer_entity", {}).get("pdbx_description"),
                         "organism": [s.get("scientific_name") for s in src],
                         "auth_chains": pe.get("rcsb_polymer_entity_container_identifiers", {}).get("auth_asym_ids"),
                         "length": pe.get("entity_poly", {}).get("rcsb_sample_sequence_length"),
                         "sequence": pe.get("entity_poly", {}).get("pdbx_seq_one_letter_code_can", "").replace("\n", "")})
        npe = json.load(open(os.path.join(DATA, "pdb", f"{p}_nonpolymer_entities.json")))
        ligs = [x["pdbx_entity_nonpoly"] for x in (npe.get("data", {}).get("entry", {}) or {}).get("nonpolymer_entities", []) or []]
        st = parser.get_structure(p, os.path.join(DATA, "pdb", f"{p}.cif"))
        model = st[0]
        ca_sites = []
        for a in model.get_atoms():
            if a.get_parent().resname == "CA" and a.element == "CA":
                near = []
                for r in model.get_residues():
                    if r.resname in ("HOH", "CA"):
                        continue
                    d = min(np.linalg.norm(at.coord - a.coord) for at in r if at.element != "H")
                    if d <= 3.2:
                        near.append(f"{r.get_parent().id}:{r.resname}{r.id[1]}({d:.2f}A)")
                ca_sites.append({"chain": a.get_parent().get_parent().id, "resnum": a.get_parent().id[1], "residues_within_3.2A": near})
        pdb_info.append({
            "pdb": p, "title": e.get("struct", {}).get("title"),
            "method": [x.get("method") for x in e.get("exptl", [])],
            "resolution_A": e.get("rcsb_entry_info", {}).get("resolution_combined"),
            "polymer_entities": ents, "nonpolymer_components": ligs,
            "n_Ca_ions_in_model": len(ca_sites), "Ca_sites": ca_sites,
            "modelled_chains": [c.id for c in model],
        })
    summary["pdb"] = pdb_info

    # DSSP on 8Q2A chain A: first strand partners
    dssp_dir = os.path.join(AUD, "dssp")
    os.makedirs(dssp_dir, exist_ok=True)
    dssp_files = {}
    for p in ["8Q2A", "3ZYP"]:
        out = os.path.join(dssp_dir, f"{p}.dssp")
        run(["mkdssp", "--output-format", "dssp", os.path.join(DATA, "pdb", f"{p}.cif"), out])
        dssp_files[p] = out

    # ---------------- 6. AlphaFold models ----------------
    af_info = []
    for acc in ["A0A7C5G353", "D9PLQ0", "A0A0Q9L7W7", "A0A357KMR9", "A0A1G6YD17", "A0A7W8FZL3"]:
        ents = load_json_maybe_gz(os.path.join(DATA, "alphafold", f"{acc}_prediction_api.json"))
        uj = json.load(open(os.path.join(DATA, "uniprot", f"{acc}.json")))
        for e in ents:
            mid = e["modelEntityId"]
            pl = load_json_maybe_gz(os.path.join(DATA, "alphafold", f"{mid}.plddt.json"))
            v = pl["confidenceScore"]
            cif = os.path.join(DATA, "alphafold", f"{mid}.cif")
            raw = open(cif, "rb").read()
            if raw[:2] == b"\x1f\x8b":
                cif = os.path.join(TMP, f"{mid}.cif")
                open(cif, "wb").write(gzip.decompress(raw))
            out = os.path.join(dssp_dir, f"{mid}.dssp")
            run(["mkdssp", "--output-format", "dssp", cif, out])
            dssp_files[mid] = out
            res = parse_dssp(out)
            ch = sorted({r["chain"] for r in res})[0]
            rr = [r for r in res if r["chain"] == ch]
            byidx = {r["idx"]: r for r in rr}
            # beta strands
            segs = []
            start = None
            for k, r in enumerate(rr):
                if r["ss"] == "E" and start is None:
                    start = k
                if r["ss"] != "E" and start is not None:
                    segs.append((rr[start]["num"], rr[k - 1]["num"]))
                    start = None
            if start is not None:
                segs.append((rr[start]["num"], rr[-1]["num"]))
            seq = e["sequence"]
            # beta-bridge partners for residues in the N-terminal 45 residues
            nterm_bridges = []
            for r in rr[:45]:
                partners = []
                for bp in (r["bp1"], r["bp2"]):
                    if bp and bp != "0" and int(bp) in byidx:
                        partners.append(byidx[int(bp)]["num"])
                if partners:
                    nterm_bridges.append({"res": r["num"], "aa": r["aa"], "ss": r["ss"], "partners": partners,
                                          "plddt": v[r["num"] - 1]})
            # contacts (<4.5 A, heavy atoms) of residues 1-45 with residues further than 4 positions away
            cst = parser.get_structure(mid, cif)
            chain = list(cst[0].get_chains())[0]
            residues = {r.id[1]: r for r in chain if r.id[0] == " "}
            nterm_contacts = []
            for q in range(1, 46):
                if q not in residues:
                    continue
                hits = set()
                for at in residues[q]:
                    if at.element == "H":
                        continue
                    for t, rt in residues.items():
                        if abs(t - q) <= 4:
                            continue
                        for bt in rt:
                            if bt.element == "H":
                                continue
                            if np.linalg.norm(at.coord - bt.coord) <= 4.5:
                                hits.add(t)
                                break
                if hits:
                    nterm_contacts.append({"res": q, "aa": seq[q - 1], "plddt": v[q - 1], "contacts": sorted(hits)})
            af_info.append({
                "uniprot": acc, "model": mid, "tool": e.get("toolUsed"), "model_version": e.get("latestVersion"),
                "organism": e.get("organismScientificName"), "description": e.get("uniprotDescription"),
                "gene": e.get("gene"), "length": len(seq),
                "mean_plddt_computed": round(sum(v) / len(v), 2), "api_global_metric": e.get("globalMetricValue"),
                "plddt_first_45": [round(x, 1) for x in v[:45]],
                "n_residues_plddt_below_70_in_first_45": sum(1 for x in v[:45] if x < 70),
                "uniprot_status": uj.get("entryType"),
                "uniprot_inactive_reason": uj.get("inactiveReason"),
                "uniprot_signal": [f"{f['location']['start']['value']}..{f['location']['end']['value']}" for f in uj.get("features", []) if f["type"] == "Signal"],
                "sequence": seq,
                "beta_strand_segments_DSSP": [f"{a}-{b}:{seq[a-1:b]}" for a, b in segs],
                "nterm_beta_bridges_DSSP": nterm_bridges,
                "nterm_contacts_4.5A": nterm_contacts,
            })
    summary["alphafold"] = af_info

    # 8Q2A first strand pairing (reference)
    res = parse_dssp(dssp_files["8Q2A"])
    ch = "A"
    rr = [r for r in res if r["chain"] == ch]
    byidx = {r["idx"]: r for r in rr}
    ref = []
    for r in rr[:12]:
        partners = [byidx[int(bp)]["num"] for bp in (r["bp1"], r["bp2"]) if bp and bp != "0" and int(bp) in byidx]
        ref.append({"res": r["num"], "aa": r["aa"], "ss": r["ss"], "partners": partners})
    summary["pdb_8Q2A_chainA_Nterminal_DSSP"] = ref

    with open(os.path.join(AUD, "step1_audit.json"), "w") as fh:
        json.dump(summary, fh, indent=2, default=str)
    print(json.dumps({k: summary[k] for k in ("operon", "tag_counts", "primary_tag_set", "background_signal")}, indent=1, default=str)[:12000])


if __name__ == "__main__":
    main()
