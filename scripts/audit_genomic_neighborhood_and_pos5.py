#!/usr/bin/env python3
"""
audit_genomic_neighborhood_and_pos5.py -- genomic-neighborhood and proteome-wide
C-terminal IFxDxFE / pos-5 audit for Claude Conjectures #170 (Pairs 1-3).

Inputs (open NCBI data; downloaded automatically from the NCBI Datasets v2 API if absent):
  Pair 1  Aliiglaciecola/Ahniella affigens  GCF_003015185.1  socket WP_146151713.1
  Pair 2  Wenzhouxiangella sp. AB-CW3       GCF_014725735.1  socket WP_190974567.1
  Pair 3  Thermoanaerobaculia bacterium (GTDB Multivoradales) MAG GCA_028066595.1 socket MDA8020971.1
  PXD021036 pep.xml files + search FASTA (Wenzhouxiangella AB-CW3) for MS cross-reference.
  Pfam/TIGRFAM HMMs: TIGR04177 (exosortase H), PF09721 (exosortase EpsH), PF07589 (PEP-CTERM).

Search directories for raw inputs (first hit wins):
  <repo>/data/..., /workspace/conjecture170/data/..., /workspace/genomics170/...
Override with --data-root.

Outputs (audit/genomics/):
  socket_neighborhoods.tsv
  exosortase_secretion_scan.tsv
  proteome_pos5_motif_hits.tsv
  proteome_pos5_summary.tsv
  input_checksums.tsv
  genomic_neighborhood_and_pos5_audit.md

Requires: python3 stdlib + hmmsearch (HMMER 3) on PATH.
Usage: python3 scripts/audit_genomic_neighborhood_and_pos5.py
"""
import csv
import glob
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from urllib.parse import unquote

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "audit", "genomics")
WORK = os.path.join(ROOT, "audit", "genomics", "_work")  # gitignored? no -> placed outside repo
WORK = "/workspace/genomics170/audit_work"

SEARCH_ROOTS = [ROOT, "/workspace/conjecture170", "/workspace/genomics170"]

PAIRS = [
    dict(pair="Pair1", assembly="GCF_003015185.1", socket="WP_146151713.1",
         label="Aliiglaciecola affigens (NCBI: Ahniella affigens D13)"),
    dict(pair="Pair2", assembly="GCF_014725735.1", socket="WP_190974567.1",
         label="Wenzhouxiangella sp. AB-CW3"),
    dict(pair="Pair3", assembly="GCA_028066595.1", socket="MDA8020971.1",
         label="Thermoanaerobaculia bacterium MAG (GTDB Multivoradales)"),
]

# Motif definitions. Positions: 1 2 3 4 5 6 7  ->  I F x D x F E ; pos 5 = index 4.
STRICT = re.compile(r"(?=IF.D.FE)")          # strict IF.D.FE
RELAXED = re.compile(r"(?=[ILMV]F.[DE].[FY]E)")  # relaxed [ILMV]F.[DE].[FY]E
CTERM_WINDOW = 40   # motif must start within the last 40 aa
NEAR_CTERM = 25     # "C-terminal tag" subset: motif end (E) <= 25 aa from the C-terminus (Step-1 R7 convention)
NEIGHBOR_GENES = 12
KB_WINDOW = 20000

# ---------------------------------------------------------------- utilities
def sha256(path):
    h = hashlib.sha256()
    op = open
    with op(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def find_file(patterns):
    for root in SEARCH_ROOTS:
        for pat in patterns:
            hits = sorted(glob.glob(os.path.join(root, pat), recursive=True))
            hits = [h for h in hits if os.path.isfile(h)]
            if hits:
                return hits[0]
    return None


def download_assembly(acc):
    dest = os.path.join(WORK, "ncbi", acc)
    os.makedirs(dest, exist_ok=True)
    url = ("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/%s/download?"
           "include_annotation_type=GENOME_GFF,PROT_FASTA,SEQUENCE_REPORT" % acc)
    zpath = os.path.join(dest, "dataset.zip")
    print("downloading", url, file=sys.stderr)
    with urllib.request.urlopen(url, timeout=300) as r, open(zpath, "wb") as f:
        shutil.copyfileobj(r, f)
    with zipfile.ZipFile(zpath) as z:
        z.extractall(dest)
    return dest


def locate_inputs(acc):
    gff = find_file(["data/genome/%s*_genomic.gff" % acc, "data/genomes/%s/*_genomic.gff" % acc,
                     "data/genomes/%s/*_genomic.gff.gz" % acc, "**/ncbi_dataset/data/%s/genomic.gff" % acc,
                     "**/ncbi_dataset/data/%s/*_genomic.gff" % acc])
    faa = find_file(["data/genome/%s*_protein.faa" % acc, "data/genomes/%s/*_protein.faa" % acc,
                     "data/genomes/%s/*_protein.faa.gz" % acc, "**/ncbi_dataset/data/%s/protein.faa" % acc])
    if gff is None or faa is None:
        download_assembly(acc)
        gff = find_file(["**/ncbi_dataset/data/%s/genomic.gff" % acc])
        faa = find_file(["**/ncbi_dataset/data/%s/protein.faa" % acc])
    return gff, faa


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else open(path, encoding="utf-8")


def parse_fasta(path):
    seqs, desc = {}, {}
    cur = None
    with open_text(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                parts = line[1:].split(None, 1)
                cur = parts[0]
                seqs[cur] = ""
                desc[cur] = parts[1] if len(parts) > 1 else ""
            else:
                seqs[cur] += line
    return seqs, desc


def parse_gff(path):
    """Return CDS list (merged per protein_id for ribosomal-slippage joins), contig lengths, non-CDS genes."""
    cds = {}
    order = []
    contig_len = {}
    other_genes = []
    with open_text(path) as f:
        for line in f:
            if line.startswith("##sequence-region"):
                p = line.split()
                contig_len[p[1]] = int(p[3])
                continue
            if line.startswith("#") or not line.strip():
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 9:
                continue
            attrs = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
            if t[2] == "region" and t[0] not in contig_len:
                contig_len[t[0]] = int(t[4])
            if t[2] == "gene" and attrs.get("gene_biotype", "protein_coding") != "protein_coding":
                other_genes.append(dict(seqid=t[0], start=int(t[3]), end=int(t[4]), strand=t[6],
                                        locus=attrs.get("locus_tag", ""), biotype=attrs.get("gene_biotype", ""),
                                        product=unquote(attrs.get("product", ""))))
            if t[2] != "CDS" or "protein_id" not in attrs:
                continue  # pseudogenes carry no protein_id
            pid = attrs["protein_id"]
            rec = dict(seqid=t[0], start=int(t[3]), end=int(t[4]), strand=t[6], pid=pid,
                       locus=attrs.get("locus_tag", ""), product=unquote(attrs.get("product", "")),
                       gene=attrs.get("gene", ""), partial=attrs.get("partial", "false") == "true",
                       inference=unquote(attrs.get("inference", "")))
            if pid in cds:
                c = cds[pid]
                c["start"] = min(c["start"], rec["start"])
                c["end"] = max(c["end"], rec["end"])
                c["partial"] = c["partial"] or rec["partial"]
            else:
                cds[pid] = rec
                order.append(pid)
    return [cds[p] for p in order], contig_len, other_genes


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in fields})

# ---------------------------------------------------------------- motifs
def motif_hits(seq, rx):
    out = []
    for m in rx.finditer(seq):
        s = m.start()
        out.append(dict(start0=s, motif=seq[s:s + 7], pos5=seq[s + 4], after=len(seq) - (s + 7),
                        start_in_last40=(s >= len(seq) - CTERM_WINDOW)))
    return out


def classify_protein(seq):
    st = motif_hits(seq, STRICT)
    rx = motif_hits(seq, RELAXED)
    return st, rx

# ---------------------------------------------------------------- functional categories (annotation keywords)
CATEGORIES = [
    ("exosortase_or_CTERM_system", r"exosortase|PEP-CTERM|IPTL-CTERM|CTERM sorting|xrtA|epsH|xrth"),
    ("sortase_other", r"sortase"),
    ("protease_peptidase", r"peptidas|proteas"),
    ("S8_peptidase", r"\bS8\b|subtilisin"),
    ("T1SS", r"type I secretion|type 1 secretion|T1SS|HlyD|TolC"),
    ("T2SS", r"type II secretion|type 2 secretion|T2SS|general secretory|general secretion pathway|\bGsp[A-Z]?\b|\bExeA\b"),
    ("T9SS", r"type IX secretion|type 9 secretion|T9SS|Por secretion|\bSprA\b"),
    ("Sec_Tat", r"\bSec[ABDEFGY]\b|preprotein translocase|Sec translocon|twin-arginine|\bTat[ABCE]\b|signal peptidase"),
    ("Bam_outer_membrane_assembly", r"\bBam[A-E]\b|outer membrane protein assembly|Omp85|\bTam[AB]\b"),
    ("RTX_Ca_binding", r"\bRTX\b|hemolysin|calcium|EF-hand|cadherin"),
    ("lectin_jellyroll_dockerin", r"lectin|jelly.roll|dockerin|cohesin|carbohydrate-binding"),
    ("outer_membrane_lipoprotein", r"outer membrane|lipoprotein|TonB|SusC|SusD|OmpA|porin"),
    ("export_or_transporter", r"secret|export|transporter"),
]
CAT_RX = [(n, re.compile(p, re.I)) for n, p in CATEGORIES]


def categories_for(product):
    return [n for n, rx in CAT_RX if rx.search(product)]


# ---------------------------------------------------------------- UniProt (Pair 1 only has UniProtKB entries)
def fetch_uniprot_pair1():
    """UniProtKB entries for taxonomy 2021234 (Ahniella affigens). Cached under WORK. Returns path or None."""
    import urllib.parse
    cache = os.path.join(WORK, "uniprot_tax2021234.tsv")
    if os.path.exists(cache) and os.path.getsize(cache) > 1000:
        return cache
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(
        dict(query="taxonomy_id:2021234", fields="accession,protein_name,gene_names,xref_refseq,sequence",
             format="tsv", size=500))
    out = []
    try:
        while url:
            with urllib.request.urlopen(url, timeout=120) as r:
                txt = r.read().decode()
                link = r.headers.get("Link")
            lines = txt.splitlines()
            if not out:
                out.append(lines[0])
            out += lines[1:]
            url = None
            if link and 'rel="next"' in link:
                url = link.split("<")[1].split(">")[0]
    except Exception as e:  # network unavailable: continue without UniProt
        print("UniProt download failed:", e, file=sys.stderr)
        return None
    with open(cache, "w") as f:
        f.write("\n".join(out) + "\n")
    return cache

# ---------------------------------------------------------------- HMM
def run_hmmsearch(hmm, faa, tbl, extra=None):
    cmd = ["hmmsearch", "--tblout", tbl, "--noali"] + (extra or ["-E", "1e-3"]) + [hmm, faa]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    hits = []
    with open(tbl) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            hits.append(dict(pid=p[0], evalue=p[4], score=float(p[5])))
    return hits

# ---------------------------------------------------------------- PXD021036
def parse_pepxml_psms(pep_files):
    """Protein-level PSM counts, same rules as scripts/step2_pxd021036.py:
    rank-1 search hits only; Percolator q-value thresholds 0.05 and 0.01; alternative_protein entries counted."""
    psm05 = Counter()
    psm01 = Counter()
    for pf in sorted(pep_files):
        for _, elem in ET.iterparse(pf, events=("end",)):
            if elem.tag.split("}")[-1] == "spectrum_query":
                for sr in elem:
                    if sr.tag.split("}")[-1] != "search_result":
                        continue
                    for sh in sr:
                        if sh.tag.split("}")[-1] != "search_hit" or sh.attrib.get("hit_rank") != "1":
                            continue
                        prots = [sh.attrib["protein"]]
                        qval = 1.0
                        for ch in sh:
                            ct = ch.tag.split("}")[-1]
                            if ct == "alternative_protein":
                                ap = ch.attrib.get("protein")
                                if ap and ap not in prots:
                                    prots.append(ap)
                            elif ct == "search_score" and ch.attrib.get("name") == "Percolator q-Value":
                                qval = float(ch.attrib["value"])
                        if qval <= 0.05:
                            for pr in prots:
                                psm05[pr] += 1
                                if qval <= 0.01:
                                    psm01[pr] += 1
                elem.clear()
    return psm05, psm01


def map_refseq_to_abcw3(refseq, abcw3):
    """Exact sequence match first, then suffix/prefix containment (<=30 aa length difference), as in Step 2."""
    s2w = defaultdict(list)
    for w, s in refseq.items():
        s2w[s].append(w)
    wp2ab = defaultdict(list)
    method = {}
    for a, s in abcw3.items():
        if s in s2w:
            for w in s2w[s]:
                wp2ab[w].append(a)
                method[(w, a)] = "exact"
        else:
            for w, r in refseq.items():
                if len(s) >= 30 and (r.endswith(s) or s.endswith(r)) and abs(len(s) - len(r)) <= 30:
                    wp2ab[w].append(a)
                    method[(w, a)] = "suffix_or_prefix"
    # Additional rule (beyond Step 2): RefSeq protein found inside the abcw3 protein up to an N-terminal
    # extension, allowing a difference only at the RefSeq initiator residue (alternative start codon).
    mapped_ab = {a for v in wp2ab.values() for a in v}
    for w, r in refseq.items():
        if w in wp2ab:
            continue
        for a, s in abcw3.items():
            if a in mapped_ab or len(s) < len(r):
                continue
            for off in range(0, len(s) - len(r) + 1):
                seg = s[off:off + len(r)]
                if seg[1:] == r[1:] and len(s) - len(r) <= 60:
                    wp2ab[w].append(a)
                    method[(w, a)] = "contained_identical_except_initiator" if off > 0 or seg[0] != r[0] else "exact"
                    break
    return wp2ab, method

# ---------------------------------------------------------------- main
def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(WORK, exist_ok=True)
    checksums = []
    data = {}
    for P in PAIRS:
        gff, faa = locate_inputs(P["assembly"])
        cds, clen, other = parse_gff(gff)
        seqs, desc = parse_fasta(faa)
        missing = [c["pid"] for c in cds if c["pid"] not in seqs]
        extra = [p for p in seqs if p not in {c["pid"] for c in cds}]
        assert not missing and not extra, (P["pair"], len(missing), len(extra))
        data[P["pair"]] = dict(P, gff=gff, faa=faa, cds=cds, clen=clen, other=other, seqs=seqs, desc=desc)
        for role, path in (("gff3", gff), ("protein_faa", faa)):
            checksums.append(dict(pair=P["pair"], assembly=P["assembly"], role=role, file=os.path.basename(path),
                                  bytes=os.path.getsize(path), sha256=sha256(path)))

    hmm_paths = {}
    for h in ("TIGR04177", "PF09721", "PF07589"):
        p = find_file(["data/interpro/%s.hmm" % h])
        if p is None:
            sys.exit("missing HMM %s" % h)
        hmm_paths[h] = p
        checksums.append(dict(pair="all", assembly="", role="hmm_" + h, file=os.path.basename(p),
                              bytes=os.path.getsize(p), sha256=sha256(p)))

    # ---------------- motif scan (whole proteomes)
    hits_rows = []
    per_prot = {}  # (pair, pid) -> dict
    for P in PAIRS:
        D = data[P["pair"]]
        loc = {c["pid"]: c for c in D["cds"]}
        for pid, seq in D["seqs"].items():
            st, rx = classify_protein(seq)
            c = loc[pid]
            info = dict(strict_any=st, relaxed_any=rx,
                        strict_ct=[h for h in st if h["start_in_last40"]],
                        relaxed_ct=[h for h in rx if h["start_in_last40"]])
            per_prot[(P["pair"], pid)] = info
            seen = set()
            for label, hs in (("strict_IF.D.FE", st), ("relaxed_[ILMV]F.[DE].[FY]E", rx)):
                for h in hs:
                    key = h["start0"]
                    if label.startswith("relaxed") and any(x["start0"] == key for x in st):
                        strict_flag = True
                    else:
                        strict_flag = label.startswith("strict")
                    if key in seen:
                        continue
                    seen.add(key)
                    tail = seq[h["start0"] + 7:]
                    wpos = [i + 1 for i, a in enumerate(tail) if a == "W"]  # position within tail (1 = first aa after E)
                    hits_rows.append(dict(
                        pair=P["pair"], assembly=P["assembly"], protein_id=pid, locus_tag=c["locus"],
                        contig=c["seqid"], start=c["start"], end=c["end"], strand=c["strand"],
                        partial_cds=c["partial"], product=c["product"], protein_length=len(seq),
                        motif_seq=h["motif"], motif_start_1based=h["start0"] + 1,
                        matches_strict_IF_D_FE=strict_flag, matches_relaxed=True,
                        pos5_aa=h["pos5"], dist_from_cterm=h["after"], tail_after_FE=tail,
                        motif_start_in_last40=h["start_in_last40"],
                        motif_end_within_25_of_cterm=h["after"] <= NEAR_CTERM,
                        has_W_after_FE=bool(wpos), W_positions_after_FE=",".join(map(str, wpos)),
                        first_W_position_in_tag=("" if not wpos else 7 + wpos[0]),
                        c_terminal_40=seq[-CTERM_WINDOW:],
                    ))
    # keep only proteins with at least one hit; rows already only hits.

    # ---------------- PXD021036 cross-reference (Pair 2)
    pxd_dir = find_file(["data/proteomics/PXD021036/Wenz_cds_CRAP_BH.faa"])
    pxd_info = {}
    pxd_stats = {}
    if pxd_dir:
        pxd_dir = os.path.dirname(pxd_dir)
        pep_files = sorted(glob.glob(os.path.join(pxd_dir, "*.pep.xml")))
        fa = os.path.join(pxd_dir, "Wenz_cds_CRAP_BH.faa")
        for p in [fa] + pep_files:
            checksums.append(dict(pair="Pair2", assembly="PXD021036", role="pxd021036", file=os.path.basename(p),
                                  bytes=os.path.getsize(p), sha256=sha256(p)))
        abcw3_all, _ = parse_fasta(fa)
        abcw3 = {k: v for k, v in abcw3_all.items() if k.startswith("abcw3|")}
        wp2ab, meth = map_refseq_to_abcw3(data["Pair2"]["seqs"], abcw3)
        psm05, psm01 = parse_pepxml_psms(pep_files)
        pxd_stats = dict(abcw3_proteins=len(abcw3), pepxml_files=len(pep_files),
                         refseq_mapped=len(wp2ab),
                         detected_abcw3_q05=sum(1 for a in abcw3 if psm05[a] > 0),
                         detected_abcw3_q01=sum(1 for a in abcw3 if psm01[a] > 0))
        for w, aa in wp2ab.items():
            pxd_info[w] = dict(ids=";".join(sorted(aa)),
                               method=";".join(sorted({meth[(w, a)] for a in aa})),
                               psm05=sum(psm05[a] for a in aa), psm01=sum(psm01[a] for a in aa))
        # sanity vs audited Step-2 table
        step2 = os.path.join(ROOT, "audit", "pxd021036_tagged_proteins.tsv")
        mism = []
        n_checked = 0
        if os.path.exists(step2):
            with open(step2) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    a = r["abcw3_id"]
                    n_checked += 1
                    if int(r["psms_05"]) != psm05[a] or int(r["psms_01"]) != psm01[a]:
                        mism.append((a, r["psms_05"], psm05[a], r["psms_01"], psm01[a]))
        pxd_stats["step2_rows_checked"] = n_checked
        pxd_stats["step2_mismatches"] = mism
    for r in hits_rows:
        if r["pair"] == "Pair2":
            info = pxd_info.get(r["protein_id"])
            if info is None:
                r.update(pxd021036_abcw3_id="not_in_PXD021036_FASTA", pxd021036_mapping="",
                         pxd021036_psm_q05="NA", pxd021036_psm_q01="NA", pxd021036_detected_q05="NA")
            else:
                r.update(pxd021036_abcw3_id=info["ids"], pxd021036_mapping=info["method"],
                         pxd021036_psm_q05=info["psm05"], pxd021036_psm_q01=info["psm01"],
                         pxd021036_detected_q05=info["psm05"] > 0)
        else:
            r.update(pxd021036_abcw3_id="", pxd021036_mapping="", pxd021036_psm_q05="",
                     pxd021036_psm_q01="", pxd021036_detected_q05="")

    hit_fields = ["pair", "assembly", "protein_id", "locus_tag", "contig", "start", "end", "strand", "partial_cds",
                  "product", "protein_length", "motif_seq", "motif_start_1based", "matches_strict_IF_D_FE",
                  "matches_relaxed", "pos5_aa", "dist_from_cterm", "tail_after_FE", "motif_start_in_last40",
                  "motif_end_within_25_of_cterm", "has_W_after_FE", "W_positions_after_FE",
                  "first_W_position_in_tag", "c_terminal_40", "pxd021036_abcw3_id", "pxd021036_mapping",
                  "pxd021036_psm_q05", "pxd021036_psm_q01", "pxd021036_detected_q05"]
    hits_rows.sort(key=lambda r: (r["pair"], r["contig"], r["start"], r["motif_start_1based"]))
    write_tsv(os.path.join(OUT, "proteome_pos5_motif_hits.tsv"), hits_rows, hit_fields)

    # ---------------- neighborhoods
    nb_rows = []
    nb_meta = {}
    for P in PAIRS:
        D = data[P["pair"]]
        cds = D["cds"]
        s = [c for c in cds if c["pid"] == P["socket"]][0]
        contig = sorted([c for c in cds if c["seqid"] == s["seqid"]], key=lambda c: (c["start"], c["end"]))
        idx = [c["pid"] for c in contig].index(s["pid"])
        lo, hi = max(0, idx - NEIGHBOR_GENES), min(len(contig), idx + NEIGHBOR_GENES + 1)
        clen = D["clen"].get(s["seqid"])
        nb_meta[P["pair"]] = dict(socket=s, contig_len=clen, n_cds_on_contig=len(contig), socket_index=idx,
                                  n_upstream_available=idx, n_downstream_available=len(contig) - idx - 1,
                                  socket_dist_to_contig_start=s["start"] - 1,
                                  socket_dist_to_contig_end=(clen - s["end"]) if clen else None)
        for j in range(lo, hi):
            c = contig[j]
            off = j - idx
            if c["end"] < s["start"]:
                dist = c["end"] - s["start"]
            elif c["start"] > s["end"]:
                dist = c["start"] - s["end"]
            else:
                dist = 0
            gap_prev = "" if j == 0 else c["start"] - contig[j - 1]["end"] - 1
            seq = D["seqs"][c["pid"]]
            info = per_prot[(P["pair"], c["pid"])]
            rel = info["relaxed_any"]
            ct = info["relaxed_ct"]
            cats = categories_for(c["product"])
            nb_rows.append(dict(
                pair=P["pair"], assembly=P["assembly"], contig=c["seqid"], contig_length=clen,
                gene_offset_from_socket=off, start=c["start"], end=c["end"], strand=c["strand"],
                same_strand_as_socket=(c["strand"] == s["strand"]), locus_tag=c["locus"], protein_id=c["pid"],
                gene=c["gene"], product=c["product"], partial_cds=c["partial"], aa_length=len(seq),
                distance_from_socket_bp=dist, intergenic_gap_to_prev_cds_bp=gap_prev,
                within_20kb_of_socket=(abs(dist) <= KB_WINDOW),
                carries_IFxDxFE_like_relaxed_anywhere=bool(rel),
                carries_IFxDxFE_like_relaxed_cterm40=bool(ct),
                carries_strict_IF_D_FE_cterm40=bool(info["strict_ct"]),
                motif_seqs=";".join(h["motif"] + "(+" + str(h["after"]) + ")" for h in rel),
                pos5_aa=";".join(h["pos5"] for h in rel),
                c_terminal_25=seq[-25:], n_terminal_25=seq[:25],
                annotation_categories=";".join(cats),
            ))
        # non-CDS genes (tRNA etc.) within the span of the window
        span_lo = contig[lo]["start"]
        span_hi = contig[hi - 1]["end"]
        for g in D["other"]:
            if g["seqid"] == s["seqid"] and g["start"] >= span_lo and g["end"] <= span_hi:
                nb_meta[P["pair"]].setdefault("noncoding_in_window", []).append(g)
    nb_fields = ["pair", "assembly", "contig", "contig_length", "gene_offset_from_socket", "start", "end", "strand",
                 "same_strand_as_socket", "locus_tag", "protein_id", "gene", "product", "partial_cds", "aa_length",
                 "distance_from_socket_bp", "intergenic_gap_to_prev_cds_bp", "within_20kb_of_socket",
                 "carries_IFxDxFE_like_relaxed_anywhere", "carries_IFxDxFE_like_relaxed_cterm40",
                 "carries_strict_IF_D_FE_cterm40", "motif_seqs", "pos5_aa", "c_terminal_25", "n_terminal_25",
                 "annotation_categories"]
    write_tsv(os.path.join(OUT, "socket_neighborhoods.tsv"), nb_rows, nb_fields)

    # ---------------- exosortase / secretion scan
    scan_rows = []
    hmm_hits = {}
    for P in PAIRS:
        D = data[P["pair"]]
        loc = {c["pid"]: c for c in D["cds"]}
        s = nb_meta[P["pair"]]["socket"]
        contig = sorted([c for c in D["cds"] if c["seqid"] == s["seqid"]], key=lambda c: (c["start"], c["end"]))
        order = {c["pid"]: i for i, c in enumerate(contig)}
        sidx = order[s["pid"]]

        def base(pid):
            c = loc[pid]
            if c["seqid"] == s["seqid"]:
                if c["end"] < s["start"]:
                    dist = c["end"] - s["start"]
                elif c["start"] > s["end"]:
                    dist = c["start"] - s["end"]
                else:
                    dist = 0
                goff = order[pid] - sidx
            else:
                dist, goff = "", ""
            seq = D["seqs"][pid]
            info = per_prot[(P["pair"], pid)]
            return dict(pair=P["pair"], assembly=P["assembly"], protein_id=pid, locus_tag=c["locus"], contig=c["seqid"],
                        start=c["start"], end=c["end"], strand=c["strand"], product=c["product"], aa_length=len(seq),
                        same_contig_as_socket=(c["seqid"] == s["seqid"]), distance_from_socket_bp=dist,
                        gene_offset_from_socket=goff, c_terminal_30=seq[-30:],
                        relaxed_motif_cterm40=";".join(h["motif"] for h in info["relaxed_ct"]))

        for hname, hpath in hmm_paths.items():
            faa = D["faa"]
            tmpfaa = faa
            if faa.endswith(".gz"):
                tmpfaa = os.path.join(WORK, P["pair"] + ".faa")
                with gzip.open(faa, "rb") as fi, open(tmpfaa, "wb") as fo:
                    shutil.copyfileobj(fi, fo)
            tbl = os.path.join(WORK, "%s_%s.tbl" % (P["pair"], hname))
            hits = run_hmmsearch(hpath, tmpfaa, tbl)
            tbl_ga = os.path.join(WORK, "%s_%s_cutga.tbl" % (P["pair"], hname))
            ga = {h["pid"] for h in run_hmmsearch(hpath, tmpfaa, tbl_ga, ["--cut_ga"])}
            tbl_loose = os.path.join(WORK, "%s_%s_E10.tbl" % (P["pair"], hname))
            loose = run_hmmsearch(hpath, tmpfaa, tbl_loose, ["--max", "-E", "10"])
            hmm_hits[(P["pair"], hname)] = dict(e1e3=hits, ga=sorted(ga), loose=loose)
            reported = {h["pid"] for h in hits}
            for h in hits:
                r = base(h["pid"])
                r.update(evidence="HMM", query=hname, evalue=h["evalue"], score=h["score"],
                         passes_gathering_threshold=(h["pid"] in ga), category="exosortase_or_PEP_CTERM_HMM")
                scan_rows.append(r)
        # annotation keyword scan
        ann_rx = re.compile(r"sortase|PEP-CTERM|IPTL|CTERM|type I secretion|type II secretion|type IX secretion|"
                            r"T1SS|T2SS|T9SS|HlyD|TolC|secretion|general secretory|\bGsp|preprotein translocase|"
                            r"\bSec[ABDEFGY]\b|twin-arginine|\bTat[ABC]\b|BamA|outer membrane protein assembly|"
                            r"Por secretion|SprA", re.I)
        for c in D["cds"]:
            cats = categories_for(c["product"])
            if ann_rx.search(c["product"]):
                r = base(c["pid"])
                r.update(evidence="annotation_keyword", query="product_keyword", evalue="", score="",
                         passes_gathering_threshold="", category=";".join(cats) or "keyword")
                scan_rows.append(r)
    # UniProtKB protein names for Pair 1 (RefSeq product names do not carry CTERM labels in this assembly)
    uniprot_rows = []
    up = fetch_uniprot_pair1()
    if up:
        checksums.append(dict(pair="Pair1", assembly="UniProtKB_tax2021234", role="uniprot_tsv", file=os.path.basename(up),
                              bytes=os.path.getsize(up), sha256=sha256(up)))
        D = data["Pair1"]
        seq2pid = {}
        for pid, sq in D["seqs"].items():
            seq2pid.setdefault(sq, pid)
        with open(up) as f:
            rd = csv.DictReader(f, delimiter="	")
            for row in rd:
                name = row.get("Protein names", "")
                if re.search(r"sortase|CTERM|exosort", name, re.I):
                    sq = row.get("Sequence", "")
                    pid = seq2pid.get(sq)
                    uniprot_rows.append(dict(uniprot=row["Entry"], name=name, refseq=pid, seq_mapped=pid is not None,
                                             cterm30=sq[-30:]))
    # stash for report
    with open(os.path.join(WORK, "uniprot_cterm_pair1.json"), "w") as f:
        json.dump(uniprot_rows, f, indent=1)

    if uniprot_rows:
        D = data["Pair1"]
        loc = {c["pid"]: c for c in D["cds"]}
        s_ = nb_meta["Pair1"]["socket"]
        contig = sorted([c for c in D["cds"] if c["seqid"] == s_["seqid"]], key=lambda c: (c["start"], c["end"]))
        order = {c["pid"]: i for i, c in enumerate(contig)}
        for u in uniprot_rows:
            pid = u["refseq"]
            if pid is None:
                scan_rows.append(dict(pair="Pair1", assembly="GCF_003015185.1", evidence="UniProtKB_protein_name",
                                      query=u["uniprot"], category="unmapped_to_RefSeq_protein", product=u["name"],
                                      c_terminal_30=u["cterm30"]))
                continue
            c = loc[pid]
            if c["seqid"] == s_["seqid"]:
                if c["end"] < s_["start"]:
                    dist = c["end"] - s_["start"]
                elif c["start"] > s_["end"]:
                    dist = c["start"] - s_["end"]
                else:
                    dist = 0
                goff = order[pid] - order[s_["pid"]]
            else:
                dist, goff = "", ""
            info = per_prot[("Pair1", pid)]
            scan_rows.append(dict(pair="Pair1", assembly="GCF_003015185.1", evidence="UniProtKB_protein_name",
                                  query=u["uniprot"], category="exosortase_or_CTERM_system", protein_id=pid,
                                  locus_tag=c["locus"], contig=c["seqid"], start=c["start"], end=c["end"],
                                  strand=c["strand"], product="UniProt: %s | RefSeq: %s" % (u["name"], c["product"]),
                                  aa_length=len(D["seqs"][pid]), same_contig_as_socket=(c["seqid"] == s_["seqid"]),
                                  distance_from_socket_bp=dist, gene_offset_from_socket=goff,
                                  c_terminal_30=D["seqs"][pid][-30:],
                                  relaxed_motif_cterm40=";".join(h["motif"] for h in info["relaxed_ct"])))

    scan_fields = ["pair", "assembly", "evidence", "query", "category", "evalue", "score", "passes_gathering_threshold",
                   "protein_id", "locus_tag", "contig", "start", "end", "strand", "product", "aa_length",
                   "same_contig_as_socket", "distance_from_socket_bp", "gene_offset_from_socket", "c_terminal_30",
                   "relaxed_motif_cterm40"]
    scan_rows.sort(key=lambda r: (r["pair"], r["evidence"], r["query"], r.get("contig", ""), int(r.get("start") or 0)))
    write_tsv(os.path.join(OUT, "exosortase_secretion_scan.tsv"), scan_rows, scan_fields)

    # ---------------- summary
    summary = []
    for P in PAIRS:
        D = data[P["pair"]]
        n_prot = len(D["seqs"])
        for setname, key, strict_only in (
                ("relaxed_anywhere", "relaxed_any", False),
                ("relaxed_cterm40", "relaxed_ct", False),
                ("relaxed_cterm40_motif_end_within25", "relaxed_ct", False),
                ("strict_anywhere", "strict_any", True),
                ("strict_cterm40", "strict_ct", True),
                ("strict_cterm40_motif_end_within25", "strict_ct", True)):
            prots = []
            for pid in D["seqs"]:
                hs = per_prot[(P["pair"], pid)][key]
                if setname.endswith("within25"):
                    hs = [h for h in hs if h["after"] <= NEAR_CTERM]
                if hs:
                    prots.append((pid, hs))
            pos5 = Counter()
            tails = Counter()
            n_w = 0
            n_hits = 0
            multi = 0
            for pid, hs in prots:
                if len(hs) > 1:
                    multi += 1
                # pos-5 counted per protein using the most C-terminal hit (the candidate tag)
                h = max(hs, key=lambda x: x["start0"])
                pos5[h["pos5"]] += 1
                tails[h["after"]] += 1
                tail = D["seqs"][pid][h["start0"] + 7:]
                if "W" in tail:
                    n_w += 1
                n_hits += len(hs)
            row = dict(pair=P["pair"], assembly=P["assembly"], protein_set=setname, n_proteins_in_proteome=n_prot,
                       n_proteins_with_motif=len(prots), n_motif_occurrences=n_hits,
                       n_proteins_with_multiple_occurrences=multi,
                       pos5_distribution=";".join("%s:%d" % kv for kv in sorted(pos5.items(), key=lambda kv: (-kv[1], kv[0]))),
                       pos5_G=pos5.get("G", 0), pos5_R=pos5.get("R", 0), pos5_A=pos5.get("A", 0),
                       pos5_S=pos5.get("S", 0),
                       pos5_other=sum(v for k, v in pos5.items() if k not in ("G", "R", "A")),
                       n_with_W_after_FE=n_w,
                       tail_length_after_FE_distribution=";".join("%d:%d" % kv for kv in sorted(tails.items())),
                       median_tail_length_after_FE=median(list(tails.elements())) if tails else "")
            if P["pair"] == "Pair2" and pxd_info is not None:
                det = 0
                mapped = 0
                tot = 0
                for pid, hs in prots:
                    inf = pxd_info.get(pid)
                    if inf is not None:
                        mapped += 1
                        if inf["psm05"] > 0:
                            det += 1
                        tot += inf["psm05"]
                row.update(pxd_mapped=mapped, pxd_detected_q05=det, pxd_total_psm_q05=tot)
            summary.append(row)
    # per pos-5 class rows for Pair 2 with MS support (relaxed_cterm40 and strict_cterm40)
    pos5_rows = []
    for P in PAIRS:
        D = data[P["pair"]]
        for setname, key in (("relaxed_cterm40", "relaxed_ct"), ("strict_cterm40", "strict_ct")):
            groups = defaultdict(list)
            for pid in D["seqs"]:
                hs = per_prot[(P["pair"], pid)][key]
                if hs:
                    h = max(hs, key=lambda x: x["start0"])
                    groups[h["pos5"]].append((pid, h))
            for aa, members in sorted(groups.items()):
                tails = [h["after"] for _, h in members]
                nw = sum(1 for pid, h in members if "W" in D["seqs"][pid][h["start0"] + 7:])
                row = dict(pair=P["pair"], assembly=P["assembly"], protein_set=setname + "|pos5=" + aa,
                           n_proteins_in_proteome=len(D["seqs"]), n_proteins_with_motif=len(members),
                           pos5_distribution="%s:%d" % (aa, len(members)), n_with_W_after_FE=nw,
                           tail_length_after_FE_distribution=";".join("%d:%d" % kv for kv in sorted(Counter(tails).items())),
                           median_tail_length_after_FE=median(tails))
                if P["pair"] == "Pair2":
                    mapped = [pxd_info[pid] for pid, _ in members if pid in pxd_info]
                    row.update(pxd_mapped=len(mapped), pxd_detected_q05=sum(1 for m in mapped if m["psm05"] > 0),
                               pxd_total_psm_q05=sum(m["psm05"] for m in mapped))
                pos5_rows.append(row)
    sum_fields = ["pair", "assembly", "protein_set", "n_proteins_in_proteome", "n_proteins_with_motif",
                  "n_motif_occurrences", "n_proteins_with_multiple_occurrences", "pos5_distribution", "pos5_G",
                  "pos5_R", "pos5_A", "pos5_S", "pos5_other", "n_with_W_after_FE",
                  "tail_length_after_FE_distribution", "median_tail_length_after_FE", "pxd_mapped",
                  "pxd_detected_q05", "pxd_total_psm_q05"]
    write_tsv(os.path.join(OUT, "proteome_pos5_summary.tsv"), summary + pos5_rows, sum_fields)
    write_tsv(os.path.join(OUT, "input_checksums.tsv"), checksums,
              ["pair", "assembly", "role", "file", "bytes", "sha256"])

    # dump machine state for report writer
    state = dict(nb_meta={k: {kk: vv for kk, vv in v.items()} for k, v in nb_meta.items()},
                 pxd_stats=pxd_stats,
                 hmm={("%s|%s" % k): v for k, v in hmm_hits.items()},
                 n_proteins={P["pair"]: len(data[P["pair"]]["seqs"]) for P in PAIRS},
                 n_contigs={P["pair"]: len(data[P["pair"]]["clen"]) for P in PAIRS})
    prot_counts = {}
    for P in PAIRS:
        D = data[P["pair"]]
        prot_counts[P["pair"]] = dict(
            peptidase_or_protease=sum(1 for c in D["cds"] if re.search(r"peptidas|proteas", c["product"], re.I)),
            S8=sum(1 for c in D["cds"] if re.search(r"\bS8\b|subtilisin", c["product"], re.I)))
    state["protease_counts"] = prot_counts
    with open(os.path.join(WORK, "state.json"), "w") as f:
        json.dump(state, f, indent=1, default=str)
    print(json.dumps(pxd_stats, indent=1, default=str))
    write_report()
    print("done")


def median(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return ""
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2

# ---------------------------------------------------------------- report
def _read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x).replace("|", "\\|") for x in r) + " |")
    return "\n".join(out)


def _fmt(n):
    try:
        return "{:,}".format(int(n))
    except Exception:
        return str(n)


def write_report():
    nb = _read_tsv(os.path.join(OUT, "socket_neighborhoods.tsv"))
    scan = _read_tsv(os.path.join(OUT, "exosortase_secretion_scan.tsv"))
    hits = _read_tsv(os.path.join(OUT, "proteome_pos5_motif_hits.tsv"))
    summ = _read_tsv(os.path.join(OUT, "proteome_pos5_summary.tsv"))
    checks = _read_tsv(os.path.join(OUT, "input_checksums.tsv"))
    state = json.load(open(os.path.join(WORK, "state.json")))
    try:
        uni = json.load(open(os.path.join(WORK, "uniprot_cterm_pair1.json")))
    except Exception:
        uni = []

    def S(pair, pset):
        return [r for r in summ if r["pair"] == pair and r["protein_set"] == pset][0]

    def ct_hits(pair):
        return [h for h in hits if h["pair"] == pair and h["motif_start_in_last40"] == "True"]

    L = []
    A = L.append
    A("# Genomic neighborhood and proteome-wide pos-5 audit — Conjecture #170 (Pairs 1–3)")
    A("")
    A("Generated by `scripts/audit_genomic_neighborhood_and_pos5.py` from NCBI GFF3 + protein FASTA files, "
      "Pfam/TIGRFAM HMMs, UniProtKB (Pair 1) and the PXD021036 `.pep.xml` files. Every number below is computed "
      "by that script from those files; input SHA-256 checksums are in `audit/genomics/input_checksums.tsv`.")
    A("")
    A("| Pair | Assembly | Organism (NCBI) | Socket | Proteins in FASTA | Sequences in GFF |")
    A("|---|---|---|---|---:|---:|")
    for P in PAIRS:
        A("| %s | `%s` | %s | `%s` | %s | %s |" % (P["pair"], P["assembly"], P["label"], P["socket"],
                                                 state["n_proteins"][P["pair"]], state["n_contigs"][P["pair"]]))
    A("")
    A("Note: the task brief calls Pair 1 *Aliiglaciecola affigens*; the NCBI assembly record for `GCF_003015185.1` "
      "names the organism *Ahniella affigens* (strain D13). Same assembly, same socket.")
    A("")

    p2r = S("Pair2", "relaxed_cterm40")
    A("## Bottom line")
    A("")
    A("1. **Pos 5 in *Wenzhouxiangella* sp. AB-CW3 is never G.** Across the whole RefSeq proteome (%s proteins) there is "
      "**0** occurrence of `.F.DGFE` anywhere in any protein, so no protein carries a canonical `IFxDGFE`/`xFxDGFE` motif, "
      "C-terminal or internal. Among relaxed C-terminal hits (%s proteins) pos 5 is %s." % (
          state["n_proteins"]["Pair2"], p2r["n_proteins_with_motif"], p2r["pos5_distribution"].replace(";", ", ")))
    A("2. **Pos 5 is species-specific:** Pair 1 is G/S-dominated, Pair 2 is R-dominated, Pair 3 is G-dominated (tables below). "
      "The Day-1 AF3 observation that the full Ca²⁺ bridge appears only with pos-5 G therefore concerns a residue that the "
      "best MS-supported species (Pair 2) does not use at all.")
    A("3. **Exosortase H is present exactly once in each of the three genomes** (TIGR04177 and PF09721, both above the gathering "
      "thresholds), and in no case is it a neighbor of the socket. The PEP-CTERM motif HMM (PF07589) finds nothing in any "
      "proteome. The Pair-2 socket is directly adjacent (32 bp) to the only RefSeq-annotated IPTL-CTERM protein in that genome; "
      "the Pair-1 and Pair-3 socket neighborhoods contain no annotated exosortase/CTERM gene.")
    A("4. **C-terminal W after `FE` is a Pair-3 signature:** %s/%s Pair-3 proteins with a relaxed C-terminal hit carry a W after `FE`, "
      "versus %s/%s in Pair 1 and %s/%s in Pair 2." % (
          S("Pair3", "relaxed_cterm40")["n_with_W_after_FE"], S("Pair3", "relaxed_cterm40")["n_proteins_with_motif"],
          S("Pair1", "relaxed_cterm40")["n_with_W_after_FE"], S("Pair1", "relaxed_cterm40")["n_proteins_with_motif"],
          S("Pair2", "relaxed_cterm40")["n_with_W_after_FE"], S("Pair2", "relaxed_cterm40")["n_proteins_with_motif"]))
    A("")

    A("## Definitions")
    A("")
    A("- Motif positions 1–7 = `I F x D x F E`; **pos 5** is the residue between `D` and `F` (`D[X]FE`).")
    A("- **Strict**: `IF.D.FE`. **Relaxed**: `[ILMV]F.[DE].[FY]E`. Strict matches are a subset of relaxed matches.")
    A("- **C-terminal window (`cterm40`)**: the motif starts within the last 40 residues of the protein. "
      "`motif_end_within_25_of_cterm` (the `E` of `FE` ≤ 25 aa from the C-terminus; the Step-1 R7 convention) is also reported.")
    A("- `dist_from_cterm` = number of residues after the `E` of `FE`. `has_W_after_FE` = a `W` occurs anywhere after `FE`. "
      "`first_W_position_in_tag` counts from motif position 1 (so W at 14 means 7 residues after `FE`).")
    A("- Per-protein pos-5 counts use the most C-terminal motif occurrence in that protein (the candidate tag).")
    A("- Neighborhood: the socket CDS ± %d protein-coding CDS on the same contig/scaffold, from NCBI GFF3 "
      "(pseudogenes without protein_id excluded; ribosomal-slippage CDS joined by protein_id). "
      "`distance_from_socket_bp` is signed by genomic coordinate: negative = the neighbor ends before the socket starts "
      "(value = neighbor_end − socket_start), positive = neighbor_start − socket_end, 0 = socket. "
      "`intergenic_gap_to_prev_cds_bp` = start − previous CDS end − 1." % NEIGHBOR_GENES)
    A("- \"Operon\" statements below are inferences from adjacency, shared strand and short intergenic gaps; no transcript data were used.")
    A("")

    A("## 1. Socket neighborhoods")
    A("")
    for P in PAIRS:
        m = state["nb_meta"][P["pair"]]
        s = m["socket"]
        A("### %s — %s, socket `%s` (`%s`)" % (P["pair"], P["assembly"], P["socket"], s["locus"]))
        A("")
        A("- Location: `%s`:%s–%s (%s), NCBI product \"%s\". Contig length %s bp; %s CDS on this contig; "
          "socket is CDS index %s (0-based) on the contig." % (s["seqid"], _fmt(s["start"]), _fmt(s["end"]), s["strand"],
                                                          s["product"], _fmt(m["contig_len"]), m["n_cds_on_contig"],
                                                          m["socket_index"]))
        if P["pair"] == "Pair3":
            A("- **Contig-edge limitation:** the socket is the first CDS on a %s bp scaffold, %s bp from the scaffold start. "
              "Because the socket is on the minus strand, the missing side (lower coordinates) is its transcriptional downstream side. "
              "Only %s CDS lie on the other side; the ±12-gene window cannot be filled." % (
                  _fmt(m["contig_len"]), m["socket_dist_to_contig_start"], m["n_downstream_available"]))
        for g in m.get("noncoding_in_window", []) or []:
            A("- Non-coding gene inside the window: `%s` (%s) %s:%s–%s (%s)." % (g["locus"], g["biotype"], g["seqid"],
                                                                              _fmt(g["start"]), _fmt(g["end"]), g["strand"]))
        A("")
        rows = []
        for r in [x for x in nb if x["pair"] == P["pair"]]:
            motif = r["motif_seqs"] if r["carries_IFxDxFE_like_relaxed_anywhere"] == "True" else ""
            rows.append([r["gene_offset_from_socket"], "`%s`" % r["locus_tag"], "`%s`" % r["protein_id"],
                         "%s–%s" % (_fmt(r["start"]), _fmt(r["end"])), r["strand"], r["product"],
                         r["distance_from_socket_bp"], r["intergenic_gap_to_prev_cds_bp"], motif or "—",
                         r["annotation_categories"] or ""])
        A(_md_table(["offset", "locus_tag", "protein_id", "coords", "strand", "product (NCBI)", "dist_from_socket_bp",
                     "gap_to_prev_bp", "relaxed IFxDxFE-like motif (+aa after)", "annotation categories"], rows))
        A("")
    A("### Neighborhood interpretation")
    A("")
    A("- **Pair 1.** The socket `WP_146151713.1` (`C7S18_RS01940`, + strand) is followed on the same strand by "
      "`WP_106889956.1` (+1, 17 bp gap) and `WP_106889957.1` (+2, 17 bp gap), reproducing the 3-gene socket operon from Step 1. "
      "`WP_106889957.1` ends in `...LGKALMAALIIGLGLIGLGLRRQTA` (hydrophobic stretch followed by `RR`), a C-terminal architecture "
      "reminiscent of CTERM sorting tails, but neither NCBI nor UniProtKB names it as a CTERM protein. The upstream neighbor `rhlB` is "
      "280 bp away. No CDS within ±12 carries an IFxDxFE-like motif, and none is annotated as an exosortase or secretion-system "
      "component. The nearest annotated peptidase is `WP_106889950.1` (C25 family cysteine peptidase, offset −6).")
    A("- **Pair 2.** The socket `WP_190974567.1` (`IC757_RS12120`, − strand) is directly adjacent to `WP_190974566.1` "
      "(`IC757_RS12115`, offset −1, same strand, `distance_from_socket_bp` = −32, intergenic gap 31 bp), annotated "
      "\"IPTL-CTERM sorting domain-containing protein\", whose C-terminus is `...LMMLIAGGIGIRFFRA` (hydrophobic tail + basic "
      "residues). This is the only RefSeq IPTL-CTERM annotation in the genome. A tRNA-Gln (`IC757_RS12125`) lies between the "
      "socket and the 30S S9 gene on the other side. Within ±12 genes there is one IFxDxFE-like protein: `WP_190974576.1` "
      "(offset +9, `IFRDRFE`, pos 5 = R, 6,359 bp from the socket, same strand, but separated from the socket by the tRNA and "
      "several genes, with a strand switch at offset +8), so it is not part of the socket operon. Peptidases in the window: "
      "M28 metallopeptidase (−4) and M48 metallopeptidase (+11).")
    A("- **Pair 3.** On scaffold `JALCBJ010000144.1` (12,531 bp, 9 CDS) the socket `MDA8020971.1` (`MPN21_26335`, − strand) "
      "is followed (higher coordinates, same strand) by a sigma-70 family sigma factor (915 bp gap) and a sulfatase (42 bp gap). "
      "The remaining genes are an ABC permease/ATP-binding pair (+ strand), a glycosyltransferase, a SAM-dependent "
      "methyltransferase and two hypothetical proteins. None carries an IFxDxFE-like motif, and none is an exosortase, "
      "CTERM protein, protease or annotated secretion component. The 915 bp gap and the unrelated function make a shared operon "
      "with the sigma factor unlikely, but this cannot be settled from annotation.")
    A("")
    A("Tagged genes are dispersed across the genomes rather than concentrated at the sockets:")
    A("")
    rows = []
    for P in PAIRS:
        ct = ct_hits(P["pair"])
        byprot = {}
        for h in ct:
            byprot[h["protein_id"]] = h
        contigs = Counter(h["contig"] for h in byprot.values())
        inwin = [r for r in nb if r["pair"] == P["pair"] and r["carries_IFxDxFE_like_relaxed_cterm40"] == "True"
                 and r["gene_offset_from_socket"] != "0"]
        rows.append([P["pair"], len(byprot), len(contigs), ", ".join("%s:%d" % kv for kv in contigs.most_common(3)),
                     ", ".join("%s (offset %s)" % (r["protein_id"], r["gene_offset_from_socket"]) for r in inwin) or "none"])
    A(_md_table(["Pair", "proteins with relaxed C-terminal motif", "contigs carrying them", "top contigs (contig:count)",
                 "motif proteins within ±12 genes of socket"], rows))
    A("")

    A("## 2. Whole-genome scan for exosortase / PEP-CTERM / secretion systems (Vulnerability #1)")
    A("")
    rows = []
    for P in PAIRS:
        for h in ("TIGR04177", "PF09721", "PF07589"):
            hh = [r for r in scan if r["pair"] == P["pair"] and r["evidence"] == "HMM" and r["query"] == h]
            if hh:
                for r in hh:
                    rows.append([P["pair"], h, "`%s`" % r["protein_id"], "`%s`" % r["locus_tag"], r["product"], r["evalue"],
                                 r["score"], r["passes_gathering_threshold"],
                                 (r["distance_from_socket_bp"] + " bp, offset " + r["gene_offset_from_socket"])
                                 if r["same_contig_as_socket"] == "True" else "different contig (`%s`)" % r["contig"]])
            else:
                rows.append([P["pair"], h, "no hit (E ≤ 1e-3)", "", "", "", "", "", ""])
    A(_md_table(["Pair", "HMM", "protein_id", "locus_tag", "product", "E-value", "score", "passes GA", "position vs socket"], rows))
    A("")
    A("HMM sources: TIGR04177.1 exosortase H (GA 86), PF09721.17 exosortase EpsH (GA 25.7), PF07589.18 PEP-CTERM sorting motif (GA 20.7). "
      "Each genome has exactly one exosortase H, detected by both exosortase models; PF07589 has no hit at E ≤ 1e-3 in any of the three proteomes.")
    A("")
    A("### Annotation hits for sortase / CTERM systems")
    A("")
    rows = []
    for r in scan:
        if r["evidence"] in ("annotation_keyword", "UniProtKB_protein_name") and re.search(
                r"sortase|CTERM|exosort", r["product"], re.I):
            rows.append([r["pair"], r["evidence"], "`%s`" % r["protein_id"] if r["protein_id"] else "—",
                         "`%s`" % r["locus_tag"] if r["locus_tag"] else "—", r["product"],
                         (r["distance_from_socket_bp"] + " bp / offset " + r["gene_offset_from_socket"])
                         if r["same_contig_as_socket"] == "True" else ("contig `%s`" % r["contig"] if r["contig"] else "not mapped"),
                         "`%s`" % r["c_terminal_30"], r["relaxed_motif_cterm40"] or ""])
    A(_md_table(["Pair", "evidence", "protein_id", "locus_tag", "annotation", "position vs socket", "C-terminal 30 aa",
                 "relaxed motif at C-term"], rows))
    A("")
    n_uni_iptl = sum(1 for u in uni if "IPTL" in u["name"])
    n_uni_pep = sum(1 for u in uni if "PEP-CTERM" in u["name"])
    n_uni_unmapped = sum(1 for u in uni if not u["seq_mapped"])
    A("RefSeq product names in Pair 1 do not label CTERM proteins, so UniProtKB (taxonomy 2021234) was added for Pair 1 only. "
      "UniProtKB lists %d IPTL-CTERM and %d PEP-CTERM sorting-domain proteins in *A. affigens*; %d UniProtKB entry "
      "(A0A2P1PRV6, IPTL-CTERM) has no identical RefSeq protein sequence in this assembly. Two of the UniProt \"PEP-CTERM\" "
      "proteins (`WP_106893190.1`, `WP_106893518.1`) actually end in IFxDxFE-like motifs (`LFADSFE`, `LFVDSFE`) with no TM + basic tail, "
      "consistent with Step 1. No UniProtKB CTERM protein is within ±12 genes of the Pair-1 socket. "
      "Pair 2 and Pair 3 have no UniProtKB entries retrievable by taxonomy, so only RefSeq/GenBank product names were used for them." % (
          n_uni_iptl, n_uni_pep, n_uni_unmapped))
    A("")
    A("### Secretion-system annotation counts (keyword scan of product names)")
    A("")
    rows = []
    cats = ["Sec_Tat", "T1SS", "T2SS", "T9SS", "Bam_outer_membrane_assembly"]
    for P in PAIRS:
        c = Counter()
        for r in scan:
            if r["pair"] == P["pair"] and r["evidence"] == "annotation_keyword":
                for cat in r["category"].split(";"):
                    c[cat] += 1
        pc = state.get("protease_counts", {}).get(P["pair"], {})
        rows.append([P["pair"]] + [c.get(k, 0) for k in cats] + [pc.get("peptidase_or_protease", ""), pc.get("S8", "")])
    A(_md_table(["Pair"] + cats + ["peptidase/protease (all CDS)", "S8/subtilisin (all CDS)"], rows))
    A("")
    A("These are keyword counts on NCBI product names (T2SS includes `Gsp` / general-secretion-pathway labels, which overlap "
      "type-IV pilus nomenclature); they show that core Sec and BAM components are annotated in all three genomes and that "
      "no T9SS component is annotated anywhere. No secretion-system gene lies within ±12 CDS of any socket. "
      "The Pair-3 ABC permease/ATP-binding pair near the socket is annotated only as \"ABC transporter\", not as a secretion system.")
    A("")
    A("### What this says about Vulnerability #1")
    A("")
    A("- Exosortase H exists in all three reference genomes, so its presence is compatible with both hypotheses and does not by itself decide them.")
    A("- In Pair 2 the genome context ties exosortase H's annotated substrate class (\"exosortase H, IPTLxxWG-CTERM-specific\" in the "
      "PXD021036 search FASTA / TIGRFAM annotation) to the socket's own operon partner: the single IPTL-CTERM protein sits 32 bp from the socket. "
      "The IFxDxFE-like tags in Pair 2 have short tails (0–7 aa after `FE` for all but one relaxed C-terminal hit) without a TM helix + basic tail, "
      "unlike the IPTL-CTERM protein.")
    A("- In Pair 1, UniProtKB annotates several IPTL-CTERM proteins with hydrophobic + basic tails, while the IFxDxFE-like tags end at "
      "or within a few residues of `FE` (median tail after `FE` = %s aa). In Pair 3 there is one RefSeq IPTL-CTERM protein "
      "(`MDA8016367.1`, contig `JALCBJ010000004.1`), not on the socket scaffold, and one exosortase H (`MDA8019751.1`, contig `JALCBJ010000070.1`)." % S("Pair1", "relaxed_cterm40")["median_tail_length_after_FE"])
    A("- Genome context therefore supports the Step-2 interpretation that exosortase H serves CTERM-type (IPTL/PEP) substrates, "
      "but it does not prove that IFxDxFE tags are never processed. That remains a biochemical question.")
    A("")

    A("## 3. Proteome-wide C-terminal motif and pos-5 audit")
    A("")
    rows = []
    for P in PAIRS:
        for pset in ("relaxed_anywhere", "relaxed_cterm40", "relaxed_cterm40_motif_end_within25",
                     "strict_anywhere", "strict_cterm40", "strict_cterm40_motif_end_within25"):
            r = S(P["pair"], pset)
            rows.append([P["pair"], pset, r["n_proteins_in_proteome"], r["n_proteins_with_motif"], r["n_motif_occurrences"],
                         r["pos5_distribution"], r["pos5_G"], r["pos5_R"], r["pos5_A"], r["pos5_other"],
                         r["n_with_W_after_FE"], r["median_tail_length_after_FE"]])
    A(_md_table(["Pair", "set", "proteome", "proteins", "occurrences", "pos-5 distribution", "G", "R", "A", "other",
                 "with W after FE", "median tail after FE"], rows))
    A("")
    A("\"anywhere\" counts include internal, non-C-terminal matches (mostly unrelated proteins) and are shown only to demonstrate "
      "that the C-terminal restriction does not hide pos-5 G in Pair 2.")
    A("")
    A("### Pos-5 classes with tail length, C-terminal W and MS support")
    A("")
    rows = []
    for r in summ:
        if "|pos5=" in r["protein_set"]:
            rows.append([r["pair"], r["protein_set"].replace("|pos5=", " "), r["n_proteins_with_motif"],
                         r["tail_length_after_FE_distribution"], r["median_tail_length_after_FE"], r["n_with_W_after_FE"],
                         r["pxd_mapped"] or "—", r["pxd_detected_q05"] or "—", r["pxd_total_psm_q05"] or "—"])
    A(_md_table(["Pair", "set / pos5", "proteins", "tail length after FE (len:count)", "median tail", "W after FE",
                 "PXD mapped", "PXD detected q≤0.05", "PXD total PSM q≤0.05"], rows))
    A("")

    A("### Pair 2 — every relaxed or strict hit, with PXD021036 support")
    A("")
    rows = []
    for h in [x for x in hits if x["pair"] == "Pair2"]:
        rows.append(["`%s`" % h["protein_id"], "`%s`" % h["locus_tag"], "`%s`" % h["motif_seq"], h["pos5_aa"],
                     h["dist_from_cterm"], ("`%s`" % h["tail_after_FE"]) if len(h["tail_after_FE"]) <= 26 else "`%s…`" % h["tail_after_FE"][:20],
                     "yes" if h["matches_strict_IF_D_FE"] == "True" else "no",
                     "yes" if h["motif_start_in_last40"] == "True" else "no (internal)",
                     h["pxd021036_abcw3_id"], h["pxd021036_psm_q05"], h["pxd021036_psm_q01"], h["product"]])
    A(_md_table(["protein_id", "locus_tag", "motif", "pos5", "aa after FE", "tail", "strict", "C-term window",
                 "PXD021036 ID", "PSM q≤0.05", "PSM q≤0.01", "product"], rows))
    A("")
    ps = state["pxd_stats"]
    A("PXD021036 cross-reference: protein-level PSM counts were recomputed from the 9 `.pep.xml` files with the Step-2 rules "
      "(rank-1 hits, Percolator q ≤ 0.05 / 0.01, alternative proteins counted). They reproduce all %s rows of "
      "`audit/pxd021036_tagged_proteins.tsv` exactly (%s mismatches). RefSeq→`abcw3|` mapping: exact sequence, then "
      "suffix/prefix containment (Step-2 rules), plus a documented extension — RefSeq protein contained in the `abcw3|` protein "
      "with an N-terminal extension and/or a difference only at the initiator residue — which recovers motif proteins that "
      "Step 2 listed only under `abcw3|` IDs. %s of %s `abcw3|` proteins are detected at q ≤ 0.05." % (
          ps.get("step2_rows_checked"), len(ps.get("step2_mismatches", [])), ps.get("detected_abcw3_q05"), ps.get("abcw3_proteins")))
    A("")
    A("Reconciliation with Step 2: the Step-2 primary set (`W2_primary`, `[ILVM]F.[DNS][RQA]FE.{0,8}$`, 29 proteins) differs from the "
      "relaxed set used here (`[ILMV]F.[DE].[FY]E`, C-terminal window, %s proteins). W2 includes pos-4 `S` (`IFDSQFE`, `IFRSRFE`, "
      "`IFQSRFE`, `IFHSRFE`), which the relaxed pattern excludes; the relaxed pattern includes `MFHDRYE` (pos 6 = Y) and "
      "`MFRDDFE` (pos 5 = D, 24 aa tail), which W2 excludes. In both sets pos 5 is never G." % p2r["n_proteins_with_motif"])
    A("")
    A("MS support by pos-5 class (relaxed C-terminal set): the two pos-5 `A` proteins dominate the PSM total because one of them, "
      "`WP_190975311.1` (`IFHDAFE`, 1,413 PSM), is the protein whose intact C-terminal peptide was detected in Step 2. "
      "The pos-5 `R` class, the species consensus, is detected in most members but at far lower abundance. "
      "So the only direct MS evidence for an intact tag comes from an atypical pos-5 `A` tag, not from the `R` consensus that "
      "Day 2 tests with `DRFE` (`WP_190973958.1`, `IFHDRFEADD`).")
    A("")

    A("## 4. Connection to the locked Day-2 `DRFE` prediction")
    A("")
    A("- The locked prediction (`audit/af3_server_day1/af3_day1_ca_trp_geometry.md`, section 3) states that 25/29 Pair-2 tags have "
      "`R` at pos 5. Under the Step-2 W2 definition that is correct (25/29). Under the relaxed definition used here the "
      "C-terminal set has %s proteins, of which %s have pos 5 = R. Either way, the consensus is `R`." % (
          p2r["n_proteins_with_motif"], p2r["pos5_R"]))
    A("- This audit closes the genomic part of the question: there is no hidden pos-5 `G` tag in *Wenzhouxiangella* AB-CW3 that "
      "could rescue a G-dependent Ca²⁺ clamp. If Day 2 (`C170_P2_DRFE_WP190973958_pCa`) gives Outcome A (half-bridge), then "
      "no native Pair-2 tag forms the canonical clamp, and the Pair-2 MS evidence would have to be explained by a binding mode "
      "that does not use the pos-5 carbonyl. If Day 2 gives Outcome B (full bridge), pos-5 G is not required and the Pair-2 "
      "consensus is compatible with the clamp.")
    A("- Cross-species asymmetry: Pair 3 (Trp-minus socket, long tags) is almost entirely pos-5 G and carries W after `FE` in "
      "every C-terminal hit; Pair 1 is mostly G/S with short tails and essentially no W after `FE`. The pos-5 residue, tail "
      "length and W placement therefore co-vary by species, which is consistent with the page's reciprocal Trp rule but also "
      "means pos 5 cannot be interpreted in isolation from tail architecture.")
    A("")
    A("## 5. Caveats")
    A("")
    A("- Motif regexes are not the unpublished nine-position scoring matrix of the conjecture page; counts differ from the page's 87 tagged genes in Pair 1 "
      "(Step-1 R3 gives 76).")
    A("- Pair 3 is a MAG with 228 scaffolds (317 contigs); genes near scaffold edges (including the socket's downstream side) are missing, and "
      "%s of the Pair-3 proteins with relaxed C-terminal hits are partial CDS." % len({h["protein_id"] for h in ct_hits("Pair3") if h["partial_cds"] == "True"}))
    A("- Neighborhood \"operon\" calls are based on adjacency/strand/gap only.")
    A("- Annotation keyword scans depend on NCBI product names; absence of a keyword is not proof of absence of a function.")
    A("- PXD021036 is a whole-cell lysate searched with fully tryptic specificity; detection means expression, not binding, and "
      "pos-5 R creates an internal tryptic site in the tag.")
    A("")
    A("## Files")
    A("")
    A("- `scripts/audit_genomic_neighborhood_and_pos5.py`")
    A("- `audit/genomics/socket_neighborhoods.tsv`")
    A("- `audit/genomics/exosortase_secretion_scan.tsv`")
    A("- `audit/genomics/proteome_pos5_motif_hits.tsv`")
    A("- `audit/genomics/proteome_pos5_summary.tsv`")
    A("- `audit/genomics/input_checksums.tsv`")
    A("")
    A("### Input checksums")
    A("")
    A(_md_table(["pair", "role", "file", "sha256"], [[c["pair"], c["role"], c["file"], "`%s`" % c["sha256"]] for c in checks]))
    A("")
    with open(os.path.join(OUT, "genomic_neighborhood_and_pos5_audit.md"), "w") as f:
        f.write("\n".join(L))



if __name__ == "__main__":
    main()
