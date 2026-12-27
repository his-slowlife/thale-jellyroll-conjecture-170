#!/usr/bin/env python3
"""Step 2 audit of PXD021036 (Wenzhouxiangella sp. AB-CW3) for Claude Conjectures #170."""
import csv
import gzip
import json
import math
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path("/workspace/conjecture170")
PX_DIR = BASE / "data/proteomics/PXD021036"
GENOME_DIR = BASE / "data/genomes/GCF_014725735.1"
AUDIT_DIR = BASE / "audit"
HMM_OUT = AUDIT_DIR / "hmm_pxd021036"
TMP_DIR = AUDIT_DIR / "tmp_pxd021036"
HMM_OUT.mkdir(parents=True, exist_ok=True)
TMP_DIR.mkdir(parents=True, exist_ok=True)

FASTA_PATH = PX_DIR / "Wenz_cds_CRAP_BH.faa"
REFSEQ_FAA = GENOME_DIR / "GCF_014725735.1_ASM1472573v1_protein.faa.gz"
REFSEQ_FT = GENOME_DIR / "GCF_014725735.1_ASM1472573v1_feature_table.txt.gz"

# Step 1 A. affigens criteria (pos 5 = G/S) + Wenzhouxiangella AB-CW3 criteria (pos 5 = R/A/Q)
STEP1_CRITERIA = {
    "S1_strict_IF.DGFE_anywhere": (r"IF.DGFE", "Step 1 strict IFxDGFE anywhere"),
    "S2_strict_IF.DGFE_end_within_3": (r"IF.DGFE.{0,3}$", "Step 1 strict IFxDGFE <=3 aa from C-term"),
    "R3_xF.[DN][GS]FE_0to1_after": (r".F.[DN][GS]FE.?$", "Step 1 primary relaxed criterion (pos5=G/S)"),
    "R7_xF.[DN][GS]FE_within_25": (r".F.[DN][GS]FE.{0,25}$", "Step 1 R3 within 25 aa of C-term"),
}

WENZ_CRITERIA = {
    "W1_strict_DRFE_0to8": (r"[ILVM]F.DRFE.{0,8}$", "Wenzhouxiangella strict [ILVM]FxDRFE + 0-8 aa tail"),
    "W2_primary_DS_RQA_FE_0to8": (r"([ILVM]F.[DNS][RQA]FE)(.{0,8})$", "Wenzhouxiangella primary [ILVM]Fx[DNS][RQA]FE + 0-8 aa tail"),
    "W3_broad_0to10": (r"([ILVMF][FYW].[DNS][RQAGSKT][FYW][EDQ])(.{0,10})$", "Wenzhouxiangella broad variant + 0-10 aa tail"),
}
PRIMARY = "W2_primary_DS_RQA_FE_0to8"


def parse_fasta(path: Path) -> dict[str, tuple[str, str]]:
    seqs = {}
    opener = gzip.open if path.suffix == ".gz" else open
    cur_id, cur_desc, buf = None, "", []
    with opener(path, "rt", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = (cur_desc, "".join(buf))
                parts = line[1:].split(None, 1)
                cur_id = parts[0]
                cur_desc = parts[1] if len(parts) > 1 else ""
                buf = []
            else:
                buf.append(line)
        if cur_id is not None:
            seqs[cur_id] = (cur_desc, "".join(buf))
    return seqs


def tryptic_cleavage_sites(seq: str) -> list[int]:
    starts = [0]
    for m in re.finditer(r"[KR](?!P)", seq):
        pos = m.end()
        if pos < len(seq):
            starts.append(pos)
    return starts


def cterm_tryptic_info(seq: str) -> dict:
    starts = tryptic_cleavage_sites(seq)
    s0 = starts[-1]
    s1 = starts[-2] if len(starts) >= 2 else 0
    s2 = starts[-3] if len(starts) >= 3 else 0
    p0, p1, p2 = seq[s0:], seq[s1:], seq[s2:]
    l0, l1, l2 = len(p0), len(p1), len(p2)
    if l0 < 6:
        cat_30, cat_35 = "unobservable_lt6", "unobservable_lt6"
    elif l0 <= 30:
        cat_30, cat_35 = "observable_6_30", "observable_6_35"
    elif l0 <= 35:
        cat_30, cat_35 = "long_31_35", "observable_6_35"
    else:
        cat_30, cat_35 = "unobservable_gt35", "unobservable_gt35"
    return {
        "cterm_0mc_seq": p0,
        "cterm_0mc_start": s0 + 1,
        "cterm_0mc_len": l0,
        "cterm_1mc_seq": p1,
        "cterm_1mc_start": s1 + 1,
        "cterm_1mc_len": l1,
        "cterm_2mc_len": l2,
        "obs_cat_30": cat_30,
        "obs_cat_35": cat_35,
        "mc_observable_6_35": (6 <= l0 <= 35) or (6 <= l1 <= 35) or (6 <= l2 <= 35),
    }


def has_putative_signal_peptide(seq: str) -> bool:
    if len(seq) < 35:
        return False
    if not any(c in "KR" for c in seq[1:11]):
        return False
    hydro = set("AVILMFWPCG")
    strong = set("VILMFW")
    head = seq[4:35]
    for i in range(0, len(head) - 9):
        w = head[i:i + 10]
        if sum(c in hydro for c in w) >= 8 and sum(c in strong for c in w) >= 4:
            return True
    return False


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    denom = math.comb(n, c1)
    def prob(x):
        return (math.comb(r1, x) * math.comb(r2, c1 - x)) / denom
    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return min(1.0, sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs + 1e-12))


def run_hmmsearch(hmm_path: Path, faa_path: Path, out_tbl: Path) -> list[dict]:
    subprocess.run(
        ["hmmsearch", "--noali", "--tblout", str(out_tbl), "-E", "1e-3", str(hmm_path), str(faa_path)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
    )
    hits = []
    with out_tbl.open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split(None, 18)
            hits.append({
                "target": parts[0], "query": parts[2],
                "evalue": float(parts[4]), "score": float(parts[5]),
                "bias": float(parts[6]), "desc": parts[18].strip() if len(parts) > 18 else "",
            })
    return hits


def run_blastp_sockets(faa_path: Path) -> list[dict]:
    query_faa = TMP_DIR / "socket_queries.faa"
    af_faa = BASE / "audit/tmp/af_models.faa"
    aah_faa = BASE / "audit/tmp/WP_146151713.1.faa"
    query_faa.write_text(aah_faa.read_text().strip() + "\n" + af_faa.read_text().strip() + "\n")
    db_prefix = TMP_DIR / "wenz_db"
    subprocess.run(["makeblastdb", "-in", str(faa_path), "-dbtype", "prot", "-out", str(db_prefix)],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    out_tsv = AUDIT_DIR / "pxd021036_blastp_sockets.tsv"
    subprocess.run([
        "blastp", "-query", str(query_faa), "-db", str(db_prefix), "-evalue", "1e-3",
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen",
        "-out", str(out_tsv),
    ], check=True)
    hits = []
    with out_tsv.open() as f:
        for line in f:
            if not line.strip():
                continue
            p = line.strip().split("\t")
            hits.append({
                "query": p[0], "subject": p[1], "pident": float(p[2]), "length": int(p[3]),
                "qstart": int(p[6]), "qend": int(p[7]), "sstart": int(p[8]), "send": int(p[9]),
                "evalue": float(p[10]), "bitscore": float(p[11]), "qlen": int(p[12]), "slen": int(p[13]),
            })
    return hits


def parse_refseq_feature_table(ft_path: Path):
    by_wp = {}
    ordered_cds = []
    with gzip.open(ft_path, "rt", encoding="utf-8") as f:
        header = f.readline().lstrip("#").strip().split("\t")
        for line in f:
            if not line.strip():
                continue
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if row.get("feature") == "CDS" and row.get("product_accession"):
                wp = row["product_accession"]
                entry = {
                    "wp": wp, "locus_tag": row.get("locus_tag", ""),
                    "chromosome": row.get("genomic_accession", ""),
                    "start": int(row["start"]), "end": int(row["end"]),
                    "strand": row.get("strand", ""), "name": row.get("name", ""),
                    "symbol": row.get("symbol", ""),
                }
                by_wp[wp] = entry
                ordered_cds.append(entry)
    ordered_cds.sort(key=lambda x: (x["chromosome"], x["start"]))
    return by_wp, ordered_cds


def parse_all_pepxml(pep_files: list[Path]):
    run_stats = {}
    prot_peps_05 = defaultdict(lambda: defaultdict(lambda: {
        "psm_05": 0, "psm_01": 0,
        "best_q": 1.0, "best_pep": 1.0, "max_xcorr": -1.0,
        "conditions_05": set(), "conditions_01": set(),
        "runs_05": set(), "runs_01": set(),
        "unique_to_prot": True,
    }))
    for pf in sorted(pep_files):
        run_name = pf.name.replace(".pep.xml", "")
        cond = "Casein" if "Case" in run_name else ("Peptone" if "Pept" in run_name else ("Staphylococcus" if "Staph" in run_name else "Other"))
        n_q = n_r1 = n_05 = n_01 = 0
        for _, elem in ET.iterparse(pf, events=("end",)):
            if elem.tag.split("}")[-1] == "spectrum_query":
                n_q += 1
                for sr in elem:
                    if sr.tag.split("}")[-1] != "search_result":
                        continue
                    for sh in sr:
                        if sh.tag.split("}")[-1] != "search_hit" or sh.attrib.get("hit_rank") != "1":
                            continue
                        n_r1 += 1
                        pep = sh.attrib["peptide"]
                        prots = [sh.attrib["protein"]]
                        xcorr, qval, pep_val = -1.0, 1.0, 1.0
                        for ch in sh:
                            ct = ch.tag.split("}")[-1]
                            if ct == "alternative_protein":
                                ap = ch.attrib.get("protein")
                                if ap and ap not in prots:
                                    prots.append(ap)
                            elif ct == "search_score":
                                nm = ch.attrib.get("name")
                                val = float(ch.attrib["value"])
                                if nm == "XCorr":
                                    xcorr = val
                                elif nm == "Percolator q-Value":
                                    qval = val
                                elif nm == "Percolator PEP":
                                    pep_val = val
                        if qval <= 0.05:
                            n_05 += 1
                            if qval <= 0.01:
                                n_01 += 1
                            is_uniq = (len(prots) == 1)
                            for pr in prots:
                                rec = prot_peps_05[pr][pep]
                                rec["psm_05"] += 1
                                rec["conditions_05"].add(cond)
                                rec["runs_05"].add(run_name)
                                if qval <= 0.01:
                                    rec["psm_01"] += 1
                                    rec["conditions_01"].add(cond)
                                    rec["runs_01"].add(run_name)
                                if qval < rec["best_q"]:
                                    rec["best_q"] = qval
                                if pep_val < rec["best_pep"]:
                                    rec["best_pep"] = pep_val
                                if xcorr > rec["max_xcorr"]:
                                    rec["max_xcorr"] = xcorr
                                if not is_uniq:
                                    rec["unique_to_prot"] = False
                elem.clear()
        run_stats[run_name] = {
            "condition": cond, "spectrum_queries": n_q, "rank1_hits": n_r1,
            "psms_q05": n_05, "psms_q01": n_01,
        }
    return run_stats, prot_peps_05


def summarize_protein_detection(seq: str, pep_map: dict, fdr: str = "05", motif_span: tuple[int, int] | None = None) -> dict:
    psm_key = "psm_05" if fdr == "05" else "psm_01"
    cond_key = "conditions_05" if fdr == "05" else "conditions_01"
    run_key = "runs_05" if fdr == "05" else "runs_01"
    n = len(seq)
    covered = bytearray(n)
    total_psms = total_peps = unique_peps = max_end = 0
    conds, runs = set(), set()
    cterm_peps = []
    motif_peps = []

    for pep, info in pep_map.items():
        cnt = info[psm_key]
        if cnt <= 0:
            continue
        total_psms += cnt
        total_peps += 1
        if info["unique_to_prot"]:
            unique_peps += 1
        conds.update(info[cond_key])
        runs.update(info[run_key])
        start = seq.find(pep)
        if start == -1:
            continue
        end = start + len(pep)
        for i in range(start, end):
            covered[i] = 1
        if end > max_end:
            max_end = end
        pdict = {
            "peptide": pep, "start": start + 1, "end": end, "len": len(pep),
            "dist_to_cterm": n - end, "psms": cnt,
            "best_q": info["best_q"], "best_pep": info["best_pep"],
            "max_xcorr": info["max_xcorr"], "unique": info["unique_to_prot"],
            "conditions": sorted(info[cond_key]), "runs": sorted(info[run_key]),
        }
        if end == n:
            cterm_peps.append(pdict)
        if motif_span is not None:
            ms, me = motif_span  # 1-based inclusive
            # Check overlap with motif
            if not (end < ms or (start + 1) > me):
                pdict["covers_full_motif"] = ((start + 1) <= ms and end >= me)
                pdict["reaches_cterm"] = (end == n)
                motif_peps.append(pdict)

    cov_pct = (100.0 * sum(covered) / n) if n > 0 else 0.0
    return {
        "detected": total_psms > 0,
        "psms": total_psms,
        "n_peptides": total_peps,
        "n_unique_peptides": unique_peps,
        "coverage_pct": round(cov_pct, 2),
        "max_end": max_end,
        "dist_last_pep_to_cterm": (n - max_end) if max_end > 0 else n,
        "conditions": sorted(conds),
        "n_runs": len(runs),
        "exact_cterm_detected": len(cterm_peps) > 0,
        "cterm_peptides": sorted(cterm_peps, key=lambda x: (-x["psms"], x["best_q"])),
        "motif_overlapping_detected": len(motif_peps) > 0,
        "full_motif_detected": any(p.get("covers_full_motif") for p in motif_peps),
        "motif_peptides": sorted(motif_peps, key=lambda x: (-x["end"], -x["psms"])),
    }


def main():
    fasta = parse_fasta(FASTA_PATH)
    abcw3 = {k: v for k, v in fasta.items() if k.startswith("abcw3|")}
    refseq_seqs = parse_fasta(REFSEQ_FAA)
    refseq_ft, ordered_cds = parse_refseq_feature_table(REFSEQ_FT)
    seq_to_wp = defaultdict(list)
    for wp, (_, s) in refseq_seqs.items():
        seq_to_wp[s].append(wp)
    abcw3_to_wp = {}
    for pid, (_, s) in abcw3.items():
        if s in seq_to_wp:
            abcw3_to_wp[pid] = seq_to_wp[s][0]
        else:
            for wp, (_, rs) in refseq_seqs.items():
                if len(s) >= 30 and (rs.endswith(s) or s.endswith(rs)) and abs(len(s) - len(rs)) <= 30:
                    abcw3_to_wp[pid] = wp
                    break

    hmm_tigr = run_hmmsearch(BASE / "data/interpro/TIGR04177.hmm", FASTA_PATH, HMM_OUT / "TIGR04177.tbl")
    hmm_pf09721 = run_hmmsearch(BASE / "data/interpro/PF09721.hmm", FASTA_PATH, HMM_OUT / "PF09721.tbl")
    hmm_pf07589 = run_hmmsearch(BASE / "data/interpro/PF07589.hmm", FASTA_PATH, HMM_OUT / "PF07589.tbl")
    socket_hits = run_blastp_sockets(FASTA_PATH)
    socket_subjects = sorted({h["subject"] for h in socket_hits})

    # Tag scans
    all_criteria = {**STEP1_CRITERIA, **WENZ_CRITERIA}
    tag_counts = {}
    tag_sets = {}
    for name, (rx, desc) in all_criteria.items():
        pat = re.compile(rx)
        hits = [pid for pid, (_, s) in abcw3.items() if pat.search(s)]
        tag_sets[name] = set(hits)
        tag_counts[name] = {"regex": rx, "description": desc, "n_proteins": len(hits)}

    primary_tags = sorted(tag_sets[PRIMARY])
    broad_tags = sorted(tag_sets["W3_broad_0to10"])

    # Motif spans for broad_tags
    motif_spans = {}
    motif_info = {}
    pat_broad = re.compile(WENZ_CRITERIA["W3_broad_0to10"][0])
    pat_prim = re.compile(WENZ_CRITERIA[PRIMARY][0])
    for pid in broad_tags:
        s = abcw3[pid][1]
        m = pat_prim.search(s) or pat_broad.search(s)
        motif_spans[pid] = (m.start(1) + 1, m.end(1))
        motif_info[pid] = (m.group(1), m.group(2))

    # Position profile of primary tags
    pos_counts = [Counter() for _ in range(7)]
    tail_lens = Counter()
    has_internal_R = 0
    for pid in primary_tags:
        mot, tail = motif_info[pid]
        for i, ch in enumerate(mot):
            pos_counts[i][ch] += 1
        tail_lens[len(tail)] += 1
        if mot[4] == "R":
            has_internal_R += 1

    # Parse all 9 pep.xml
    pep_files = sorted(PX_DIR.glob("*.pep.xml"))
    run_stats, prot_peps_05 = parse_all_pepxml(pep_files)

    all_tryptic = {pid: cterm_tryptic_info(s) for pid, (_, s) in abcw3.items()}
    all_sp = {pid: has_putative_signal_peptide(s) for pid, (_, s) in abcw3.items()}
    all_det_05 = {pid: summarize_protein_detection(s, prot_peps_05.get(pid, {}), "05", motif_spans.get(pid)) for pid, (_, s) in abcw3.items()}
    all_det_01 = {pid: summarize_protein_detection(s, prot_peps_05.get(pid, {}), "01", motif_spans.get(pid)) for pid, (_, s) in abcw3.items()}

    # Build detailed table for all W3_broad_0to10 (flagging primary W2)
    tagged_rows = []
    tag_pep_rows = []
    for pid in broad_tags:
        desc, s = abcw3[pid]
        wp = abcw3_to_wp.get(pid, "")
        ft = refseq_ft.get(wp, {})
        tr = all_tryptic[pid]
        d05 = all_det_05[pid]
        d01 = all_det_01[pid]
        mot, tail = motif_info[pid]
        is_prim = (pid in tag_sets[PRIMARY])

        def classify(det):
            if not det["detected"]:
                return "not_detected"
            if det["exact_cterm_detected"]:
                return "a1_exact_cterm_tag_detected"
            if det["motif_overlapping_detected"]:
                return "a2_tag_prefix_detected_to_internal_R"
            if 6 <= tr["cterm_0mc_len"] <= 30:
                return "b_observable_6_30_missing"
            if 31 <= tr["cterm_0mc_len"] <= 35:
                return "b2_observable_31_35_missing"
            return "c_unobservable_0mc_lt6_or_gt35"

        row = {
            "abcw3_id": pid, "refseq_wp": wp, "locus_tag": ft.get("locus_tag", ""),
            "in_W2_primary": is_prim, "length": len(s), "putative_sp": all_sp[pid],
            "motif": mot, "tail_after_motif": tail, "tail_len": len(tail),
            "pos5_is_R": (mot[4] == "R"),
            "cterm_0mc_seq": tr["cterm_0mc_seq"], "cterm_0mc_len": tr["cterm_0mc_len"],
            "cterm_1mc_len": tr["cterm_1mc_len"], "obs_cat_30": tr["obs_cat_30"],
            "det_05": d05["detected"], "psms_05": d05["psms"], "peps_05": d05["n_peptides"],
            "uniq_peps_05": d05["n_unique_peptides"], "cov_05": d05["coverage_pct"],
            "dist_last_05": d05["dist_last_pep_to_cterm"],
            "exact_cterm_05": d05["exact_cterm_detected"],
            "motif_overlap_05": d05["motif_overlapping_detected"],
            "full_motif_05": d05["full_motif_detected"],
            "class_05": classify(d05),
            "det_01": d01["detected"], "psms_01": d01["psms"], "peps_01": d01["n_peptides"],
            "cov_01": d01["coverage_pct"],
            "exact_cterm_01": d01["exact_cterm_detected"],
            "motif_overlap_01": d01["motif_overlapping_detected"],
            "full_motif_01": d01["full_motif_detected"],
            "class_01": classify(d01),
            "conditions_05": ",".join(d05["conditions"]),
            "product": ft.get("name", "") or desc.split(" OS=")[0],
        }
        tagged_rows.append(row)

        seen_p = set()
        for p in d05["motif_peptides"] + d05["cterm_peptides"]:
            if p["peptide"] in seen_p:
                continue
            seen_p.add(p["peptide"])
            p01_cnt = 0
            for x in d01["motif_peptides"] + d01["cterm_peptides"]:
                if x["peptide"] == p["peptide"]:
                    p01_cnt = x["psms"]
                    break
            tag_pep_rows.append({
                "abcw3_id": pid, "refseq_wp": wp, "locus_tag": ft.get("locus_tag", ""),
                "in_W2_primary": is_prim, "protein_len": len(s), "motif": mot, "tail": tail,
                "peptide": p["peptide"], "start": p["start"], "end": p["end"],
                "dist_to_cterm": p["dist_to_cterm"],
                "reaches_cterm": (p["end"] == len(s)),
                "covers_full_motif": p.get("covers_full_motif", False),
                "psms_05": p["psms"], "psms_01": p01_cnt,
                "best_q": p["best_q"], "best_pep": p["best_pep"],
                "max_xcorr": round(p["max_xcorr"], 4), "unique": p["unique"],
                "conditions": ",".join(p["conditions"]), "runs": ",".join(p["runs"]),
                "product": row["product"],
            })

    with (AUDIT_DIR / "pxd021036_tagged_proteins.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tagged_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(tagged_rows)

    pep_fields = ["abcw3_id", "refseq_wp", "locus_tag", "in_W2_primary", "protein_len", "motif", "tail",
                  "peptide", "start", "end", "dist_to_cterm", "reaches_cterm", "covers_full_motif",
                  "psms_05", "psms_01", "best_q", "best_pep", "max_xcorr", "unique", "conditions", "runs", "product"]
    with (AUDIT_DIR / "pxd021036_cterm_tag_peptides.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=pep_fields, delimiter="\t")
        w.writeheader()
        w.writerows(tag_pep_rows)

    # Control comparisons (both 6-30 aa observable 0mc, AND <6 aa 0mc where 1mc can still reach C-term!)
    def control_comparison(fdr: str, min_l: int, max_l: int):
        summ = all_det_05 if fdr == "05" else all_det_01
        obs_tagged = [pid for pid in primary_tags if summ[pid]["detected"] and min_l <= all_tryptic[pid]["cterm_0mc_len"] <= max_l]
        ty = sum(1 for pid in obs_tagged if summ[pid]["exact_cterm_detected"])
        tn = len(obs_tagged) - ty

        nt_pool = [
            pid for pid in abcw3
            if pid not in tag_sets["W3_broad_0to10"]
            and summ[pid]["detected"]
            and min_l <= all_tryptic[pid]["cterm_0mc_len"] <= max_l
        ]
        nty = sum(1 for pid in nt_pool if summ[pid]["exact_cterm_detected"])
        ntn = len(nt_pool) - nty

        sp_pool = [pid for pid in nt_pool if all_sp[pid]]
        spy = sum(1 for pid in sp_pool if summ[pid]["exact_cterm_detected"])
        spn = len(sp_pool) - spy

        def match_pool(pool, k=3):
            avail = set(pool)
            matched = []
            for tpid in obs_tagged:
                tpsm = math.log1p(summ[tpid]["psms"])
                tlen = math.log(len(abcw3[tpid][1]))
                tc = all_tryptic[tpid]["cterm_0mc_len"]
                cands = sorted(avail, key=lambda p: (
                    (math.log1p(summ[p]["psms"]) - tpsm) ** 2
                    + (math.log(len(abcw3[p][1])) - tlen) ** 2
                    + 0.02 * ((all_tryptic[p]["cterm_0mc_len"] - tc) ** 2)
                ))[:k]
                for c in cands:
                    avail.remove(c)
                    matched.append(c)
            yes = sum(1 for p in matched if summ[p]["exact_cterm_detected"])
            no = len(matched) - yes
            return {
                "n": len(matched), "cterm_detected": yes, "cterm_missing": no,
                "rate_pct": round(100.0 * yes / len(matched), 2) if matched else 0.0,
                "median_psms": sorted(summ[p]["psms"] for p in matched)[len(matched)//2] if matched else 0,
                "fisher_p": round(fisher_exact_two_sided(ty, tn, yes, no), 6) if (matched and obs_tagged) else 1.0,
            }

        return {
            "fdr": fdr, "window_0mc": f"{min_l}-{max_l}",
            "tagged": {
                "n": len(obs_tagged), "cterm_detected": ty, "cterm_missing": tn,
                "rate_pct": round(100.0 * ty / len(obs_tagged), 2) if obs_tagged else 0.0,
                "median_psms": sorted(summ[p]["psms"] for p in obs_tagged)[len(obs_tagged)//2] if obs_tagged else 0,
            },
            "all_nontagged": {
                "n": len(nt_pool), "cterm_detected": nty, "cterm_missing": ntn,
                "rate_pct": round(100.0 * nty / len(nt_pool), 2) if nt_pool else 0.0,
                "fisher_p": round(fisher_exact_two_sided(ty, tn, nty, ntn), 6) if (nt_pool and obs_tagged) else 1.0,
            },
            "sp_nontagged": {
                "n": len(sp_pool), "cterm_detected": spy, "cterm_missing": spn,
                "rate_pct": round(100.0 * spy / len(sp_pool), 2) if sp_pool else 0.0,
                "fisher_p": round(fisher_exact_two_sided(ty, tn, spy, spn), 6) if (sp_pool and obs_tagged) else 1.0,
            },
            "matched_3to1_all_nontagged": match_pool(nt_pool, 3),
            "matched_3to1_sp_nontagged": match_pool(sp_pool, 3),
        }

    controls = {
        "fdr05_obs_6_30": control_comparison("05", 6, 30),
        "fdr01_obs_6_30": control_comparison("01", 6, 30),
        "fdr05_short_1_5": control_comparison("05", 1, 5),
        "fdr01_short_1_5": control_comparison("01", 1, 5),
    }

    # Socket & Exosortase H + operon neighbors
    wp_to_idx = {c["wp"]: i for i, c in enumerate(ordered_cds)}
    wp_to_abcw3 = {v: k for k, v in abcw3_to_wp.items()}

    def get_neighbors(pid, window=3):
        wp = abcw3_to_wp.get(pid)
        if not wp or wp not in wp_to_idx:
            return []
        idx = wp_to_idx[wp]
        out = []
        for j in range(max(0, idx - window), min(len(ordered_cds), idx + window + 1)):
            c = ordered_cds[j]
            apid = wp_to_abcw3.get(c["wp"], "")
            d05 = all_det_05.get(apid, {}) if apid else {}
            d01 = all_det_01.get(apid, {}) if apid else {}
            out.append({
                "offset": j - idx, "locus_tag": c["locus_tag"], "wp": c["wp"], "abcw3_id": apid,
                "start": c["start"], "end": c["end"], "strand": c["strand"], "name": c["name"],
                "psms_05": d05.get("psms", 0), "peps_05": d05.get("n_peptides", 0),
                "cov_05": d05.get("coverage_pct", 0.0), "psms_01": d01.get("psms", 0),
                "conditions_05": ",".join(d05.get("conditions", [])),
            })
        return out

    key_genes = []
    for role, pids in [
        ("socket_blastp", socket_subjects),
        ("exosortase_TIGR04177", [h["target"] for h in hmm_tigr]),
        ("exosortase_PF09721", [h["target"] for h in hmm_pf09721]),
    ]:
        for pid in pids:
            desc, s = abcw3.get(pid, ("", ""))
            wp = abcw3_to_wp.get(pid, "")
            ft = refseq_ft.get(wp, {})
            d05, d01 = all_det_05[pid], all_det_01[pid]
            best_blast = min([h for h in socket_hits if h["subject"] == pid], key=lambda x: x["evalue"], default=None)
            best_hmm = min([h for h in (hmm_tigr + hmm_pf09721) if h["target"] == pid], key=lambda x: x["evalue"], default=None)
            key_genes.append({
                "role": role, "abcw3_id": pid, "refseq_wp": wp, "locus_tag": ft.get("locus_tag", ""),
                "length": len(s), "putative_sp": all_sp[pid],
                "product": ft.get("name", "") or desc.split(" OS=")[0],
                "best_hit_query": (best_blast["query"] if role == "socket_blastp" and best_blast else (best_hmm["query"] if best_hmm else "")),
                "best_hit_evalue": (best_blast["evalue"] if role == "socket_blastp" and best_blast else (best_hmm["evalue"] if best_hmm else None)),
                "best_hit_pident": (best_blast["pident"] if role == "socket_blastp" and best_blast else None),
                "det_05": d05["detected"], "psms_05": d05["psms"], "peps_05": d05["n_peptides"],
                "uniq_peps_05": d05["n_unique_peptides"], "cov_05": d05["coverage_pct"],
                "det_01": d01["detected"], "psms_01": d01["psms"], "peps_01": d01["n_peptides"],
                "cov_01": d01["coverage_pct"], "conditions_05": ",".join(d05["conditions"]),
                "neighbors": get_neighbors(pid, 3),
            })

    kfields = [k for k in key_genes[0].keys() if k != "neighbors"]
    with (AUDIT_DIR / "pxd021036_socket_exosortase.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=kfields, delimiter="\t")
        w.writeheader()
        for row in key_genes:
            w.writerow({k: row[k] for k in kfields})

    prim_rows = [r for r in tagged_rows if r["in_W2_primary"]]
    c05 = Counter(r["class_05"] for r in prim_rows)
    c01 = Counter(r["class_01"] for r in prim_rows)
    tot_det_05 = sum(1 for v in all_det_05.values() if v["detected"])
    tot_det_01 = sum(1 for v in all_det_01.values() if v["detected"])

    result = {
        "dataset": "PXD021036",
        "organism": "Wenzhouxiangella sp. AB-CW3 (TaxID 2448046)",
        "refseq_assembly": "GCF_014725735.1",
        "publication": {"pmid": 33281797, "pmcid": "PMC7691419", "doi": "10.3389/fmicb.2020.597686"},
        "search_parameters": {
            "engine": "Sequest HT + Percolator (Proteome Discoverer v2.2)",
            "enzyme": "Trypsin (KR, not before P), SpecificAtBothEnds (full tryptic)",
            "max_missed_cleavages": 2, "min_peptide_length": 6, "study_fdr_threshold": 0.05,
        },
        "proteome_counts": {
            "fasta_total": len(fasta), "abcw3_proteins": len(abcw3),
            "contaminants": len(fasta) - len(abcw3), "refseq_mapped": len(abcw3_to_wp),
            "detected_abcw3_q05": tot_det_05, "detected_abcw3_q01": tot_det_01,
        },
        "run_stats": run_stats,
        "tag_criteria_counts": tag_counts,
        "wenz_primary_motif_profile": {
            "n": len(primary_tags), "pos5_is_R": has_internal_R,
            "position_counts": [dict(c.most_common()) for c in pos_counts],
            "tail_lengths_after_FE": dict(sorted(tail_lens.items())),
        },
        "primary_W2_classes_q05": dict(c05),
        "primary_W2_classes_q01": dict(c01),
        "tag_peptides": tag_pep_rows,
        "control_comparisons": controls,
        "key_genes_socket_exosortase": key_genes,
    }
    (AUDIT_DIR / "step2_pxd021036.json").write_text(json.dumps(result, indent=2) + "\n")

    print("=== PROTEOME & TAG SUMMARY ===")
    print(f"Detected abcw3 proteins: {tot_det_05}/{len(abcw3)} (q<=0.05), {tot_det_01}/{len(abcw3)} (q<=0.01)")
    print(f"Step 1 A. affigens R3 (pos5=G/S): {tag_counts['R3_xF.[DN][GS]FE_0to1_after']['n_proteins']}")
    print(f"Wenzhouxiangella W2 primary ([ILVM]Fx[DNS][RQA]FE + 0-8 aa): {len(primary_tags)} (pos5=R in {has_internal_R}/{len(primary_tags)})")
    print(f"Wenzhouxiangella W3 broad: {len(broad_tags)}")
    print("W2 classes (q<=0.05):", dict(c05))
    print("W2 classes (q<=0.01):", dict(c01))

    print(f"\n=== ALL {len(tag_pep_rows)} TAG-OVERLAPPING / C-TERMINAL PEPTIDES (q<=0.05) ===")
    for r in tag_pep_rows:
        flag = "EXACT_CTERM" if r["reaches_cterm"] else ("FULL_MOTIF" if r["covers_full_motif"] else "TAG_PREFIX")
        print(f"  [{flag:11s}] {r['abcw3_id']} ({r['refseq_wp']}) | {r['motif']}+{r['tail']} | pep={r['peptide']} [{r['start']}..{r['end']}/{r['protein_len']}] | PSM05={r['psms_05']} PSM01={r['psms_01']} q={r['best_q']:.4g} XCorr={r['max_xcorr']} uniq={r['unique']} cond={r['conditions']}")

    print("\n=== ALL DETECTED W2 PRIMARY TAGGED PROTEINS ===")
    for r in sorted(prim_rows, key=lambda x: -x["psms_05"]):
        if r["det_05"]:
            print(f"  {r['abcw3_id']} ({r['refseq_wp']}) len={r['length']:4d} | {r['motif']}+{r['tail_after_motif']:7s} | 0mc={r['cterm_0mc_len']:2d}aa 1mc={r['cterm_1mc_len']:2d}aa | PSM05={r['psms_05']:4d} pep={r['peps_05']:2d} cov={r['cov_05']:5.1f}% dist={r['dist_last_05']:3d} | {r['class_05']} | {r['product'][:35]}")

    print("\n=== CONTROL COMPARISONS ===")
    for k, v in controls.items():
        print(f"  {k}: tagged={v['tagged']['cterm_detected']}/{v['tagged']['n']} ({v['tagged']['rate_pct']}%) | all_nt={v['all_nontagged']['cterm_detected']}/{v['all_nontagged']['n']} ({v['all_nontagged']['rate_pct']}%, p={v['all_nontagged']['fisher_p']}) | sp_nt={v['sp_nontagged']['cterm_detected']}/{v['sp_nontagged']['n']} ({v['sp_nontagged']['rate_pct']}%, p={v['sp_nontagged']['fisher_p']}) | match3_sp={v['matched_3to1_sp_nontagged']['cterm_detected']}/{v['matched_3to1_sp_nontagged']['n']} ({v['matched_3to1_sp_nontagged']['rate_pct']}%, p={v['matched_3to1_sp_nontagged']['fisher_p']})")

    print("\n=== KEY GENES & OPERON NEIGHBORS ===")
    for g in key_genes:
        print(f"  [{g['role']}] {g['abcw3_id']} ({g['refseq_wp']}, {g['locus_tag']}) len={g['length']} hit={g['best_hit_query']} E={g['best_hit_evalue']} pid={g['best_hit_pident']} | PSM05={g['psms_05']} pep05={g['peps_05']} cov05={g['cov_05']}% | PSM01={g['psms_01']} | cond={g['conditions_05']} | {g['product']}")
        if g["role"] in ("socket_blastp", "exosortase_TIGR04177"):
            for nb in g["neighbors"]:
                mark = ">>>" if nb["offset"] == 0 else "   "
                print(f"    {mark} {nb['offset']:+d} {nb['locus_tag']} {nb['wp']} ({nb['abcw3_id']}) {nb['strand']} {nb['start']}..{nb['end']} | PSM05={nb['psms_05']} cov={nb['cov_05']}% | {nb['name']}")

if __name__ == "__main__":
    main()
