#!/usr/bin/env python3
"""Build and validate the Day-6 AlphaFold Server batch (30 jobs) for Conjecture #170.

Every protein sequence is taken from a local verified source:
  * protocol/constructs.fasta                      (socket constructs, tags, controls)
  * data/genome/...protein.faa                     (A. affigens, RefSeq GCF_003015185.1; full P1 socket)
  * data/genomes/GCF_014725735.1/...protein.faa.gz (Wenzhouxiangella AB-CW3)
  * data/contigs/JALCBJ010000087.1.gb              (Multivoradales MAG, PGAP translations)
Raw data root: /workspace/conjecture170 (override with C170_DATA).

Outputs (written next to the repo's protocol folder):
  protocol/alphafold_server/day6_batch30.json
  protocol/alphafold_server/day6_batch30_jobs.tsv

Validation: AF Server dialect/version, exactly 30 jobs, one seed per job at most,
standard amino acids, provenance of every chain, no duplicate (chains, ions) within
the batch, and no accidental duplicate of any job already returned in Days 1-5
(checked against the returned *_job_request.json files). Intentional seed
replicates are listed explicitly and must match an existing job.

Usage: python scripts/build_day6_batch30.py [--check]
  --check  validate the committed JSON/TSV instead of rewriting them.
"""
import csv
import glob
import gzip
import json
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get("C170_DATA", "/workspace/conjecture170")
OUT_JSON = os.path.join(REPO, "protocol/alphafold_server/day6_batch30.json")
OUT_TSV = os.path.join(REPO, "protocol/alphafold_server/day6_batch30_jobs.tsv")

AA = set("ACDEFGHIKLMNPQRSTVWY")
RELAXED = re.compile(r"(?=([ILMV]F.[DE].[FY]E))")


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    d, k = {}, None
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                k = line[1:].split("|")[0].split()[0]
                d[k] = ""
            elif k:
                d[k] += line
    return d


def gb_translations(path):
    txt = open(path).read()
    out = {}
    for blk in txt.split("\n     CDS ")[1:]:
        m = re.search(r'/protein_id="([^"]+)"', blk)
        t = re.search(r'/translation="([A-Z\s]+)"', blk)
        if m and t:
            out[m.group(1)] = re.sub(r"\s", "", t.group(1))
    return out


CON = read_fasta(os.path.join(REPO, "protocol/constructs.fasta"))
P1 = read_fasta(os.path.join(DATA, "data/genome/GCF_003015185.1_ASM301518v1_protein.faa"))
P2 = read_fasta(os.path.join(DATA, "data/genomes/GCF_014725735.1/GCF_014725735.1_ASM1472573v1_protein.faa.gz"))
P3 = gb_translations(os.path.join(DATA, "data/contigs/JALCBJ010000087.1.gb"))

# ---- sockets -----------------------------------------------------------------
P1_JR = CON["P1_SOCK_WP146151713_JR"]            # WP_146151713.1 26-226
P1_FULL = P1["WP_146151713.1"][25:288]           # WP_146151713.1 26-288 (dockerin kept)
assert P1_FULL.startswith(P1_JR) and len(P1_FULL) == 263
assert P1_JR == P1["WP_146151713.1"][25:226]
# disulfides: C26-C56 (construct C1-C31) and predicted dockerin C225-C284 (construct C200-C259)
for wp in (26, 56, 225, 284):
    assert P1["WP_146151713.1"][wp - 1] == "C", wp
P2_SOCK = CON["P2_SOCK_WP190974567_JR_NTRIM"]    # WP_190974567.1 33-234, as in Days 1-3 P2 jobs
P3_SOCK = CON["P3_SOCK_MDA8020971_NTRIM"]        # MDA8020971.1 31-201, as in Day-1/2 P3 jobs

# ---- tags --------------------------------------------------------------------
XM2 = CON["P3_TAG_MDA8020158_WT25"]              # LVPNDSIFSDGFESGNTSAWSSTSP
assert XM2 == P3["MDA8020158.1"][-25:]
XM2_TAIL = XM2[13:]                              # SGNTSAWSSTSP
assert XM2_TAIL == "SGNTSAWSSTSP"
P1_WT20 = CON["P1_TAG_WP106889764_WT20"]
P1_REV = CON["P1_TAG_WP106889764_REV"]
assert P1_REV == P1_WT20[::-1]
DAFE = CON["P2_TAG_WP190975311_WT20"]            # MPVQLNVAPDIFHDAFEADQ
DRFE = P2["WP_190973958.1"][-20:]                # PVQLEVGSPPIFHDRFEADD
assert DRFE == "PVQLEVGSPPIFHDRFEADD"
DRFE_A = DRFE[:14] + "A" + DRFE[15:]             # R15A, = Day-3 C170_P2_DRFE_R15A_pCa tag

# parent-protein extension of the P3 tag, 25 aa ending at FE (same length as XM2)
par = P3["MDA8020158.1"]
fe_end = len(par) - len(XM2_TAIL)                # index after the E of FE
NEXT25 = par[fe_end - 25:fe_end]
assert NEXT25.endswith(XM2[:13]) and len(NEXT25) == 25

JOBS = []


def add(name, block, socket, socket_src, tag, tag_src, ca, change, seeds=None, replicate_of=""):
    JOBS.append(dict(name=name, block=block, socket=socket, socket_src=socket_src, tag=tag,
                     tag_src=tag_src, ca=ca, change=change, seeds=seeds or [], replicate_of=replicate_of))


S1F = "WP_146151713.1 26-288 (full mature, dockerin kept)"
S1 = "WP_146151713.1 26-226 (P1_SOCK_WP146151713_JR)"
S2 = "WP_190974567.1 33-234 (P2_SOCK_WP190974567_JR_NTRIM)"
S3 = "MDA8020971.1 31-201 (P3_SOCK_MDA8020971_NTRIM)"

# Block A: full mature P1 socket ------------------------------------------------
add("C170_D6_P1FULL_XM2_3Ca", "A_P1_full_dockerin", P1_FULL, S1F, XM2, "MDA8020158.1 C-term 25 (XM2 tag)", 3,
    "positive control on full socket, 3 Ca")
add("C170_D6_P1FULL_WT20_3Ca", "A_P1_full_dockerin", P1_FULL, S1F, P1_WT20, "WP_106889764.1 C-term 20", 3,
    "native P1 tag on full socket, 3 Ca")
add("C170_D6_P1FULL_XM2_1Ca", "A_P1_full_dockerin", P1_FULL, S1F, XM2, "MDA8020158.1 C-term 25 (XM2 tag)", 1,
    "positive control on full socket, 1 Ca (ion-count arm)")
add("C170_D6_P1FULL_WT20_1Ca", "A_P1_full_dockerin", P1_FULL, S1F, P1_WT20, "WP_106889764.1 C-term 20", 1,
    "native P1 tag on full socket, 1 Ca (ion-count arm)")
add("C170_D6_P1FULL_APO_3Ca", "A_P1_full_dockerin", P1_FULL, S1F, None, "", 3,
    "apo full socket, 3 Ca (Ca-site placement without tag)")
add("C170_D6_P1FULL_WT20REV_3Ca", "A_P1_full_dockerin", P1_FULL, S1F, P1_REV, "WP_106889764.1 C-term 20 reversed", 3,
    "matched reversed-tag negative on full socket, 3 Ca")

# Block B: tail vs length vs N-flank vs MSA on the P1 socket (26-226) -------------
add("C170_D6_P1JR_XM2_NEXTtoFE25_pCa", "B_XM2_tail_MSA", P1_JR, S1, NEXT25,
    "MDA8020158.1, 25 residues ending at FE (native N-extension, no tail)", 1,
    "native N-terminal extension, ends at FE, length 25")
gs_tail = ("GS" * 6)
add("C170_D6_P1JR_XM2_tailGS_pCa", "B_XM2_tail_MSA", P1_JR, S1, XM2[:13] + gs_tail,
    "XM2 tag B1-13 + designed (GS)x6", 1, "tail B14-25 replaced by GSGSGSGSGSGS (same length)")
add("C170_D6_P1JR_P1WT20_P3tail_pCa", "B_XM2_tail_MSA", P1_JR, S1, P1_WT20 + XM2_TAIL,
    "WP_106889764.1 C-term 20 + MDA8020158.1 tail SGNTSAWSSTSP", 1, "native P1 tag + P3 tail (chimera)")
add("C170_D6_P1JR_XM2_tailrev_pCa", "B_XM2_tail_MSA", P1_JR, S1, XM2[:13] + XM2_TAIL[::-1],
    "XM2 tag B1-13 + reversed tail PSTSSWASTNGS", 1, "tail reversed, same composition, W kept")
add("C170_D6_P1JR_XM2_toW20_pCa", "B_XM2_tail_MSA", P1_JR, S1, XM2[:20],
    "MDA8020158.1 C-term 25 truncated after W20", 1, "partial tail B14-20 (SGNTSAW), ends at W20")
gs_n = ("GS" * 6)
add("C170_D6_P1JR_XM2cutFE_NGS25_pCa", "B_XM2_tail_MSA", P1_JR, S1, gs_n + XM2[:13],
    "designed (GS)x6 + XM2 tag B1-13", 1, "non-native N-extension to length 25, ends at FE")

# Block C: P2 flank epistasis (pos-5 = A throughout) ----------------------------
assert DAFE == "MPVQLNVAPDIFHDAFEADQ" and DRFE_A == "PVQLEVGSPPIFHDAFEADD"
add("C170_D6_P2_DAFE_D10P_pCa", "C_P2_flank_epistasis", P2_SOCK, S2, DAFE[:9] + "P" + DAFE[10:],
    "WP_190975311.1 C-term 20, D10P", 1, "DAFE scaffold, position 10 D->P")
add("C170_D6_P2_DAFE_Q20D_pCa", "C_P2_flank_epistasis", P2_SOCK, S2, DAFE[:19] + "D",
    "WP_190975311.1 C-term 20, Q20D", 1, "DAFE scaffold, C-terminal Q->D")
add("C170_D6_P2_DRFEA_D20Q_pCa", "C_P2_flank_epistasis", P2_SOCK, S2, DRFE_A[:19] + "Q",
    "WP_190973958.1 C-term 20 R15A, D20Q", 1, "DRFE(A) scaffold, C-terminal D->Q (= DAFE with DRFE N-block 1-10)")
add("C170_D6_P2_DRFEA_P10D_pCa", "C_P2_flank_epistasis", P2_SOCK, S2, DRFE_A[:9] + "D" + DRFE_A[10:],
    "WP_190973958.1 C-term 20 R15A, P10D", 1, "DRFE(A) scaffold, position 10 P->D")
add("C170_D6_P2_DAFE_N9swap_pCa", "C_P2_flank_epistasis", P2_SOCK, S2, DRFE_A[:9] + "D" + DAFE[10:],
    "DAFE with positions 1-9 from WP_190973958.1, D10 kept", 1, "DAFE scaffold, positions 1-9 swapped, D10 kept")
add("C170_D6_P2_DRFEA_N9swap_pCa", "C_P2_flank_epistasis", P2_SOCK, S2, DAFE[:9] + "P" + DRFE_A[10:],
    "DRFE(A) with positions 1-9 from WP_190975311.1, P10 kept", 1, "DRFE(A) scaffold, positions 1-9 swapped, P10 kept")

# Block D: P2 native tag diversity ---------------------------------------------
for acc, label in (("WP_190976567.1", "91 PSM"), ("WP_190974593.1", "87 PSM"), ("WP_190976833.1", "28 PSM")):
    t = P2[acc][-20:]
    add(f"C170_D6_P2_{acc.split('.')[0]}_pCa", "D_P2_native_diversity", P2_SOCK, S2, t, f"{acc} C-term 20", 1,
        f"native P2 tag ({label})")

# Block E: P3 W20 and second native tag ----------------------------------------
assert XM2[19] == "W"
add("C170_D6_P3_W20F_pCa", "E_P3_W20", P3_SOCK, S3, XM2[:19] + "F" + XM2[20:], "MDA8020158.1 C-term 25, W20F", 1, "W20F")
add("C170_D6_P3_W20L_pCa", "E_P3_W20", P3_SOCK, S3, XM2[:19] + "L" + XM2[20:], "MDA8020158.1 C-term 25, W20L", 1, "W20L")
t153 = P3["MDA8020153.1"][-25:]
assert t153 == CON["P3_TAG_MDA8020153_WT25"]
add("C170_D6_P3_MDA8020153_WT25_pCa", "E_P3_W20", P3_SOCK, S3, t153, "MDA8020153.1 C-term 25", 1, "second native P3 tag")

# Block F: DRFE on the full P1 socket ------------------------------------------
add("C170_D6_P1FULL_DRFE_3Ca", "F_P1_full_DRFE", P1_FULL, S1F, DRFE, "WP_190973958.1 C-term 20", 3,
    "DRFE tag on full P1 socket, 3 Ca")

add("C170_D6_P1FULL_APO_1Ca", "A_P1_full_dockerin", P1_FULL, S1F, None, "", 1,
    "apo full socket, 1 Ca (which site gets the single ion)")

# Block G: seed replicates (explicit distinct single seeds) ---------------------
add("C170_D6_P2_DAFE_A15G_seed170601", "G_seed_replicates", P2_SOCK, S2, DAFE[:14] + "G" + DAFE[15:],
    "WP_190975311.1 C-term 20, A15G", 1, "seed replicate 1 of Day-3 DAFE A15G", ["170601"], "C170_P2_DAFE_A15G_pCa")
add("C170_D6_P2_DAFE_A15G_seed170602", "G_seed_replicates", P2_SOCK, S2, DAFE[:14] + "G" + DAFE[15:],
    "WP_190975311.1 C-term 20, A15G", 1, "seed replicate 2 of Day-3 DAFE A15G", ["170602"], "C170_P2_DAFE_A15G_pCa")
add("C170_D6_P3_W20A_seed170603", "G_seed_replicates", P3_SOCK, S3, XM2[:19] + "A" + XM2[20:],
    "MDA8020158.1 C-term 25, W20A", 1, "seed replicate of Day-2 P3 W20A", ["170603"], "C170_P3_W20A_pCa")
add("C170_D6_P2_NAT_DAFE_seed170604", "G_seed_replicates", P2_SOCK, S2, DAFE,
    "WP_190975311.1 C-term 20", 1, "seed replicate of Day-1 native P2 DAFE", ["170604"], "C170_NAT_P2_WT20_pCa")


def to_json(j):
    seqs = [{"proteinChain": {"sequence": j["socket"], "count": 1}}]
    if j["tag"]:
        seqs.append({"proteinChain": {"sequence": j["tag"], "count": 1}})
    if j["ca"]:
        seqs.append({"ion": {"ion": "CA", "count": j["ca"]}})
    return {"name": j["name"], "modelSeeds": j["seeds"], "sequences": seqs, "dialect": "alphafoldserver", "version": 1}


def motif_windows(tag):
    if not tag:
        return "", "", ""
    hits = [(m.start(1) + 1, m.group(1)) for m in RELAXED.finditer(tag)]
    if not hits:
        return "", "", ""
    s, seq = hits[-1]  # C-terminal-most motif
    return f"{s}-{s+6}", seq, f"{s+4}"


def returned_jobs():
    out = []
    for f in sorted(glob.glob(os.path.join(DATA, "**", "*job_request*.json"), recursive=True)):
        d = json.load(open(f))
        d = d[0] if isinstance(d, list) else d
        chains = tuple(s["proteinChain"]["sequence"] for s in d["sequences"] if "proteinChain" in s)
        ions = tuple(sorted((s["ion"]["ion"], s["ion"]["count"]) for s in d["sequences"] if "ion" in s))
        out.append((d["name"], chains, ions, tuple(d.get("modelSeeds") or [])))
    return out


def key(j):
    chains = (j["socket"],) + ((j["tag"],) if j["tag"] else ())
    ions = (("CA", j["ca"]),) if j["ca"] else ()
    return chains, ions


def validate(js):
    errs = []
    if not isinstance(js, list) or len(js) != 30:
        errs.append(f"expected 30 jobs, got {len(js) if isinstance(js, list) else type(js)}")
    names = [j["name"] for j in js]
    if len(set(names)) != len(names):
        errs.append("duplicate job names")
    ref = {to_json(j)["name"]: to_json(j) for j in JOBS}
    for j in js:
        if set(j) != {"name", "modelSeeds", "sequences", "dialect", "version"}:
            errs.append(f"{j.get('name')}: unexpected keys {sorted(j)}")
        if j.get("dialect") != "alphafoldserver" or j.get("version") != 1:
            errs.append(f"{j['name']}: dialect/version")
        if len(j["modelSeeds"]) > 1:
            errs.append(f"{j['name']}: multi-seed array")
        for s in j["modelSeeds"]:
            if not (isinstance(s, str) and s.isdigit()):
                errs.append(f"{j['name']}: seed not a digit string")
        ntok = 0
        for s in j["sequences"]:
            if "proteinChain" in s:
                q = s["proteinChain"]["sequence"]
                ntok += len(q) * s["proteinChain"].get("count", 1)
                if set(q) - AA:
                    errs.append(f"{j['name']}: non-standard residues")
            elif "ion" in s:
                ntok += s["ion"]["count"]
                if s["ion"]["ion"] != "CA":
                    errs.append(f"{j['name']}: ion not CA")
            else:
                errs.append(f"{j['name']}: unexpected entity")
        if ntok > 5000:
            errs.append(f"{j['name']}: tokens {ntok}")
        if j["name"] not in ref or ref[j["name"]] != j:
            errs.append(f"{j['name']}: differs from generator output (provenance mismatch)")
    # duplicates within batch
    seen = {}
    for jb in JOBS:
        k = key(jb)
        if k in seen and not jb["replicate_of"]:
            errs.append(f"{jb['name']}: duplicate content of {seen[k]}")
        seen.setdefault(k, jb["name"])
    # duplicates with returned jobs
    ret = returned_jobs()
    retkeys = {}
    for n, ch, io, sd in ret:
        retkeys.setdefault((ch, io), []).append((n, sd))
    dup_report = []
    for jb in JOBS:
        hit = retkeys.get(key(jb))
        if hit:
            if jb["replicate_of"]:
                if jb["replicate_of"] not in [h[0] for h in hit]:
                    errs.append(f"{jb['name']}: replicate target {jb['replicate_of']} not among returned matches {hit}")
                prev = [h[1] for h in hit]
                if any(tuple(jb["seeds"]) == tuple(p) for p in prev):
                    errs.append(f"{jb['name']}: seed equals a previously used seed {prev}")
                dup_report.append((jb["name"], "intentional seed replicate of", hit))
            else:
                errs.append(f"{jb['name']}: accidental duplicate of returned job {hit}")
        elif jb["replicate_of"]:
            errs.append(f"{jb['name']}: declared replicate but no returned job has this content")
    rep_seeds = [tuple(j["seeds"]) for j in JOBS if j["replicate_of"]]
    if len(set(rep_seeds)) != len(rep_seeds):
        errs.append("replicate seeds not distinct")
    return errs, dup_report, len(ret)


def write_tsv():
    cols = ["order", "name", "block", "socket_source", "socket_len", "tag_source", "tag_sequence", "tag_len",
            "ca_count", "modelSeeds", "change", "motif_window_tag_1based", "motif_seq", "pos5_tag_index",
            "pos7_tag_index", "replicate_of"]
    with open(OUT_TSV, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for i, j in enumerate(JOBS, 1):
            win, seq, p5 = motif_windows(j["tag"])
            w.writerow([i, j["name"], j["block"], j["socket_src"], len(j["socket"]), j["tag_src"], j["tag"] or "",
                        len(j["tag"]) if j["tag"] else 0, j["ca"], ",".join(j["seeds"]), j["change"], win, seq, p5,
                        str(int(p5) + 2) if p5 else "", j["replicate_of"]])


def main():
    js = [to_json(j) for j in JOBS]
    if "--check" in sys.argv:
        js = json.load(open(OUT_JSON))
    else:
        with open(OUT_JSON, "w") as fh:
            json.dump(js, fh, indent=1)
            fh.write("\n")
        write_tsv()
    errs, dups, nret = validate(js)
    print(f"jobs: {len(js)}; returned job requests scanned: {nret}")
    for d in dups:
        print("  ", d[0], d[1], d[2])
    from collections import Counter
    print("blocks:", dict(Counter(j["block"] for j in JOBS)))
    for i, j in enumerate(JOBS, 1):
        win, seq, p5 = motif_windows(j["tag"])
        print(f"{i:2d} {j['name']:40s} sock {len(j['socket'])} tag {j['tag'] or '-'} Ca {j['ca']} seeds {j['seeds']} motif {seq}@{win}")
    if errs:
        print("VALIDATION FAILED")
        for e in errs:
            print("  -", e)
        sys.exit(1)
    print("VALIDATION OK")


if __name__ == "__main__":
    main()
