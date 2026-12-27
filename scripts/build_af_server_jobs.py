#!/usr/bin/env python3
"""Build AlphaFold Server JSON job inputs for Claude Conjectures #170, Stop-Gate 2.

Reads ONLY protocol/constructs.json (verified construct library) and writes
protocol/alphafold_server/. Deterministic: re-running reproduces identical bytes.

Usage:
  python3 scripts/build_af_server_jobs.py            # build + validate
  python3 scripts/build_af_server_jobs.py --check    # validate existing outputs only

AlphaFold Server JSON dialect (google-deepmind/alphafold server/README.md):
  top level = list of jobs; job = {name, modelSeeds, sequences, dialect, version}
  protein   = {"proteinChain": {"sequence": ..., "count": 1}}
  ion       = {"ion": {"ion": "CA", "count": 1}}
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CONSTRUCTS = REPO / "protocol" / "constructs.json"
FASTA = REPO / "protocol" / "constructs.fasta"
OUT = REPO / "protocol" / "alphafold_server"
FASTA_DIR = OUT / "fasta_per_job"

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
SEEDS_5 = ["1", "2", "3", "4", "5"]
MAX_JOBS_PER_FILE = 100
MAX_TOKENS = 5000
MAX_NAME = 60

# ---------------------------------------------------------------- A. apo set
APO_SOCKETS = [
    # (construct_id, short label)
    ("P1_SOCK_WP146151713_JR", "P1_JR"),
    ("P1_SOCK_WP146151713_NTRIM", "P1_NTRIM"),
    ("P2_SOCK_WP190974567_JR_MAT", "P2_MAT"),
    ("P2_SOCK_WP190974567_JR_NTRIM", "P2_NTRIM"),
    ("P3_SOCK_MDA8020971_MAT", "P3_MAT"),
    ("P3_SOCK_MDA8020971_NTRIM", "P3_NTRIM"),
    ("BENCH_A0A357KMR9_JR", "BENCH_A0A357"),
    ("CTRL_3ZYP_A", "CTRL_3ZYP"),
    ("CTRL_8Q2A_A", "CTRL_8Q2A"),
]

# ------------------------------------------------------- B. pair_matrix names
PAIR_NAMES = {
    "NAT_P1": "C170_NAT_P1_WT20",
    "NAT_P2": "C170_NAT_P2_WT20",
    "NAT_P2_MAT": "C170_NAT_P2_MAT_MS36",
    "NAT_P3": "C170_NAT_P3_WT25",
    "NAT_P3_MAT": "C170_NAT_P3_MAT_WT25",
    "CROSS_MISMATCH_1": "C170_XM1_P3sock_P1tag",
    "CROSS_MISMATCH_2": "C170_XM2_P1sock_P3tag",
    "CROSS_MISMATCH_3": "C170_XM3_P2sock_P3tag",
    "CROSS_SAMECLASS_1": "C170_XS1_P1sock_P2tag",
    "CROSS_SAMECLASS_2": "C170_XS2_P2sock_P1tag",
}

# ------------------------------------------- C. mutant / control complexes (+Ca)
P1_SOCK = "P1_SOCK_WP146151713_JR"
P1_WT = "P1_TAG_WP106889764_WT20"
P2_SOCK = "P2_SOCK_WP190974567_JR_NTRIM"
P2_WT = "P2_TAG_WP190975311_WT20"
P3_SOCK = "P3_SOCK_MDA8020971_NTRIM"
P3_WT = "P3_TAG_MDA8020158_WT25"

# (name_stem, socket_id, tag_id, subgroup, expected)
MUTANTS = [
    # Pair 1
    ("C170_P1_WT30", P1_SOCK, "P1_TAG_WP106889764_WT30", "P1_extended_tag",
     "BIND check with extended 30-aa tag context"),
    ("C170_P1_IF2AA", P1_SOCK, "P1_TAG_WP106889764_IF2AA", "P1_tag_mutant",
     "WEAKER than WT (hydrophobic IF anchor lost)"),
    ("C170_P1_D17A", P1_SOCK, "P1_TAG_WP106889764_D17A", "P1_tag_mutant",
     "WEAKER than WT (acidic motif D lost)"),
    ("C170_P1_E20A", P1_SOCK, "P1_TAG_WP106889764_E20A", "P1_tag_mutant",
     "WEAKER than WT (acidic motif E lost)"),
    ("C170_P1_DE2KK", P1_SOCK, "P1_TAG_WP106889764_DE2KK", "P1_tag_mutant",
     "WEAKER than WT (DE charge reversal)"),
    ("C170_P1_REV", P1_SOCK, "P1_TAG_WP106889764_REV", "P1_negative_control",
     "NO SPECIFIC BIND (reversed tag)"),
    ("C170_P1_SCR1", P1_SOCK, "P1_TAG_WP106889764_SCR1", "P1_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P1_SCR2", P1_SOCK, "P1_TAG_WP106889764_SCR2", "P1_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P1_SCR3", P1_SOCK, "P1_TAG_WP106889764_SCR3", "P1_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P1_W31A_WT20", "P1_SOCK_WP146151713_W31A", P1_WT, "P1_socket_mutant",
     "WEAKER than WT (socket pocket Trp lost)"),
    ("C170_P1_D211A_WT20", "P1_SOCK_WP146151713_D211A", P1_WT, "P1_socket_mutant",
     "WEAKER / Ca-anchor test (socket C-terminal D211A)"),
    ("C170_P1_NTRIM_WT20", "P1_SOCK_WP146151713_NTRIM", P1_WT, "P1_nterm_control",
     "N-cap deletion control vs P1 JR socket + WT20"),
    # Pair 2
    ("C170_P2_NTRIM_MS36", P2_SOCK, "P2_TAG_WP190975311_MS36", "P2_extended_tag",
     "BIND check with MS-detected 36-aa tag on NTRIM socket"),
    ("C170_P2_IF2AA", P2_SOCK, "P2_TAG_WP190975311_IF2AA", "P2_tag_mutant",
     "WEAKER than WT (hydrophobic IF anchor lost)"),
    ("C170_P2_D14A", P2_SOCK, "P2_TAG_WP190975311_D14A", "P2_tag_mutant",
     "WEAKER than WT (acidic motif D lost)"),
    ("C170_P2_E17A", P2_SOCK, "P2_TAG_WP190975311_E17A", "P2_tag_mutant",
     "WEAKER than WT (acidic motif E lost)"),
    ("C170_P2_DE2KK", P2_SOCK, "P2_TAG_WP190975311_DE2KK", "P2_tag_mutant",
     "WEAKER than WT (DE charge reversal)"),
    ("C170_P2_REV", P2_SOCK, "P2_TAG_WP190975311_REV", "P2_negative_control",
     "NO SPECIFIC BIND (reversed tag)"),
    ("C170_P2_SCR1", P2_SOCK, "P2_TAG_WP190975311_SCR1", "P2_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P2_SCR2", P2_SOCK, "P2_TAG_WP190975311_SCR2", "P2_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P2_SCR3", P2_SOCK, "P2_TAG_WP190975311_SCR3", "P2_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P2_W38A_WT20", "P2_SOCK_WP190974567_W38A", P2_WT, "P2_socket_mutant",
     "WEAKER than WT (socket pocket Trp lost)"),
    ("C170_P2_D216A_D217A_WT20", "P2_SOCK_WP190974567_D216A_D217A", P2_WT, "P2_socket_mutant",
     "WEAKER / Ca-anchor test (socket C-terminal D216A/D217A)"),
    # Pair 3
    ("C170_P3_MDA8020153_WT25", P3_SOCK, "P3_TAG_MDA8020153_WT25", "P3_secondary_tag",
     "BIND check with secondary native long tag"),
    ("C170_P3_IF2AA", P3_SOCK, "P3_TAG_MDA8020158_IF2AA", "P3_tag_mutant",
     "WEAKER than WT (hydrophobic IF anchor lost)"),
    ("C170_P3_D10A", P3_SOCK, "P3_TAG_MDA8020158_D10A", "P3_tag_mutant",
     "WEAKER than WT (acidic motif D lost)"),
    ("C170_P3_E13A", P3_SOCK, "P3_TAG_MDA8020158_E13A", "P3_tag_mutant",
     "WEAKER than WT (acidic motif E lost)"),
    ("C170_P3_DE2KK", P3_SOCK, "P3_TAG_MDA8020158_DE2KK", "P3_tag_mutant",
     "WEAKER than WT (DE charge reversal)"),
    ("C170_P3_W20A", P3_SOCK, "P3_TAG_MDA8020158_W20A", "P3_tag_mutant",
     "WEAKER than WT (conserved long-tag Trp lost)"),
    ("C170_P3_REV", P3_SOCK, "P3_TAG_MDA8020158_REV", "P3_negative_control",
     "NO SPECIFIC BIND (reversed tag)"),
    ("C170_P3_SCR1", P3_SOCK, "P3_TAG_MDA8020158_SCR1", "P3_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P3_SCR2", P3_SOCK, "P3_TAG_MDA8020158_SCR2", "P3_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P3_SCR3", P3_SOCK, "P3_TAG_MDA8020158_SCR3", "P3_negative_control",
     "NO SPECIFIC BIND (scrambled tag)"),
    ("C170_P3_D191A_D192A_WT25", "P3_SOCK_MDA8020971_D191A_D192A", P3_WT, "P3_socket_mutant",
     "WEAKER / Ca-anchor test (socket C-terminal D191A/D192A)"),
]

# Seed-fixed companion: priority subset = all pair_matrix complexes (+/-Ca)
# + key negatives (REV, SCR1-3, IF2AA, DE2KK per pair, +Ca).
KEY_NEGATIVE_STEMS = [
    f"C170_P{p}_{m}" for p in (1, 2, 3)
    for m in ("REV", "SCR1", "SCR2", "SCR3", "IF2AA", "DE2KK")
]


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load_constructs():
    data = json.loads(CONSTRUCTS.read_text())
    lib = {c["id"]: c for c in data["constructs"]}
    if len(lib) != data.get("construct_count", len(lib)):
        raise SystemExit("construct_count mismatch in constructs.json")
    # cross-check stored sha256 and FASTA
    fa, cur = {}, None
    for line in FASTA.read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:].split()[0]
            fa[cur] = ""
        elif line and cur:
            fa[cur] += line
    for cid, c in lib.items():
        if hashlib.sha256(c["sequence"].encode()).hexdigest() != c["sha256"]:
            raise SystemExit(f"sha256 mismatch for {cid}")
        if fa.get(cid) != c["sequence"]:
            raise SystemExit(f"FASTA/JSON mismatch for {cid}")
        bad = set(c["sequence"]) - STANDARD_AA
        if bad:
            raise SystemExit(f"non-standard residues in {cid}: {sorted(bad)}")
    return data, lib


class JobList:
    def __init__(self):
        self.jobs = []  # manifest entries
        self.seen = {}

    def add(self, stem, socket, tag, ca, group, subgroup, expected, pair_id=None):
        key = (socket, tag, bool(ca))
        if key in self.seen:
            raise SystemExit(f"duplicate job {key}: {stem} vs {self.seen[key]}")
        self.seen[key] = stem
        suffix = "pCa" if ca else "mCa"
        self.jobs.append({
            "name": f"{stem}_{suffix}",
            "socket": socket,
            "tag": tag,
            "ca": bool(ca),
            "group": group,
            "subgroup": subgroup,
            "pair_id": pair_id,
            "expected": expected,
        })


def build_jobs(data):
    jl = JobList()
    # A. apo monomers
    for cid, label in APO_SOCKETS:
        for ca in (True, False):
            jl.add(f"C170_APO_{label}", cid, None, ca, "A_apo",
                   "apo_positive_control" if cid.startswith("CTRL_") else "apo_socket",
                   "Apo baseline (+/-Ca) for Stop-Gate 1 comparison; no tag")
    # B. pair_matrix
    pm = data["pair_matrix"]
    if [p["pair_id"] for p in pm] != list(PAIR_NAMES):
        raise SystemExit("pair_matrix pair_ids differ from expected pre-registered list")
    for p in pm:
        for ca in (True, False):
            jl.add(PAIR_NAMES[p["pair_id"]], p["socket"], p["tag"], ca, "B_pair_matrix",
                   p["class"], p["expected"], pair_id=p["pair_id"])
    # C. mutants / controls, +Ca only
    for stem, sock, tag, subgroup, expected in MUTANTS:
        jl.add(stem, sock, tag, True, "C_mutants_controls", subgroup, expected)
    for i, j in enumerate(jl.jobs, 1):
        j["job_id"] = f"AF{i:03d}"
    return jl.jobs


def server_job(entry, lib, seeds):
    seqs = [{"proteinChain": {"sequence": lib[entry["socket"]]["sequence"], "count": 1}}]
    if entry["tag"]:
        seqs.append({"proteinChain": {"sequence": lib[entry["tag"]]["sequence"], "count": 1}})
    if entry["ca"]:
        seqs.append({"ion": {"ion": "CA", "count": 1}})
    return {
        "name": entry["name"],
        "modelSeeds": list(seeds),
        "sequences": seqs,
        "dialect": "alphafoldserver",
        "version": 1,
    }


def dump(obj) -> str:
    return json.dumps(obj, indent=2, ensure_ascii=True) + "\n"


def fasta_text(entry, lib) -> str:
    lines = [f">{entry['socket']} job={entry['name']}", lib[entry["socket"]]["sequence"]]
    if entry["tag"]:
        lines += [f">{entry['tag']} job={entry['name']}", lib[entry["tag"]]["sequence"]]
    return "\n".join(lines) + "\n"


def build():
    data, lib = load_constructs()
    jobs = build_jobs(data)
    for j in jobs:
        for cid in (j["socket"], j["tag"]):
            if cid is not None and cid not in lib:
                raise SystemExit(f"unknown construct id {cid}")
        sl = len(lib[j["socket"]]["sequence"])
        tl = len(lib[j["tag"]]["sequence"]) if j["tag"] else 0
        j["socket_len"] = sl
        j["tag_len"] = tl
        j["lengths"] = {"socket": sl, "tag": tl, "total_residues": sl + tl}
        j["token_est"] = sl + tl + (1 if j["ca"] else 0)
        j["batch"] = {"A_apo": "jobs_batch01_apo", "B_pair_matrix": "jobs_batch02_natives_cross",
                      "C_mutants_controls": "jobs_batch03_mutants_pCa"}[j["group"]]

    seed_names = {j["name"] for j in jobs if j["group"] == "B_pair_matrix"}
    seed_names |= {f"{s}_pCa" for s in KEY_NEGATIVE_STEMS}
    missing = seed_names - {j["name"] for j in jobs}
    if missing:
        raise SystemExit(f"seed subset references missing jobs: {sorted(missing)}")
    for j in jobs:
        j["in_seeds_5"] = j["name"] in seed_names

    OUT.mkdir(parents=True, exist_ok=True)
    FASTA_DIR.mkdir(parents=True, exist_ok=True)

    batches = {
        "jobs_batch01_apo.json": [j for j in jobs if j["group"] == "A_apo"],
        "jobs_batch02_natives_cross.json": [j for j in jobs if j["group"] == "B_pair_matrix"],
        "jobs_batch03_mutants_pCa.json": [j for j in jobs if j["group"] == "C_mutants_controls"],
    }
    files = {}
    files["jobs_all.json"] = dump([server_job(j, lib, []) for j in jobs])
    for fn, js in batches.items():
        files[fn] = dump([server_job(j, lib, []) for j in js])
    seed_jobs = [j for j in jobs if j["in_seeds_5"]]
    files["jobs_seeds_5.json"] = dump([server_job(j, lib, SEEDS_5) for j in seed_jobs])
    for fn, txt in files.items():
        (OUT / fn).write_text(txt)

    # per-job FASTA (manual paste fallback)
    for old in FASTA_DIR.glob("*.fasta"):
        old.unlink()
    for j in jobs:
        (FASTA_DIR / f"{j['job_id']}_{j['name']}.fasta").write_text(fasta_text(j, lib))

    manifest = {
        "project": "Claude Conjectures #170 - Stop-Gate 2 AlphaFold Server inputs",
        "generated_by": "scripts/build_af_server_jobs.py",
        "source": {
            "constructs_json": "protocol/constructs.json",
            "constructs_json_sha256": sha256_file(CONSTRUCTS),
            "constructs_fasta": "protocol/constructs.fasta",
            "constructs_fasta_sha256": sha256_file(FASTA),
        },
        "format": {
            "dialect": "alphafoldserver",
            "version": 1,
            "ion": "CA (bare CCD code, count 1) for pCa jobs; omitted for mCa jobs",
            "modelSeeds_main": [],
            "modelSeeds_seeds_5": SEEDS_5,
        },
        "token_rule": "token_est = socket residues + tag residues + 1 per CA ion",
        "counts": {
            "total": len(jobs),
            "batch01_apo": len(batches["jobs_batch01_apo.json"]),
            "batch02_natives_cross": len(batches["jobs_batch02_natives_cross.json"]),
            "batch03_mutants_pCa": len(batches["jobs_batch03_mutants_pCa.json"]),
            "seeds_5_subset": len(seed_jobs),
            "pCa": sum(j["ca"] for j in jobs),
            "mCa": sum(not j["ca"] for j in jobs),
        },
        "files": {fn: hashlib.sha256(txt.encode()).hexdigest() for fn, txt in files.items()},
        "jobs": [
            {k: j[k] for k in ("job_id", "name", "socket", "tag", "ca", "group", "subgroup",
                               "pair_id", "batch", "in_seeds_5", "expected", "socket_len",
                               "tag_len", "lengths", "token_est")}
            for j in jobs
        ],
    }
    (OUT / "manifest.json").write_text(dump(manifest))
    return manifest


# ------------------------------------------------------------------ validation
def validate() -> int:
    data, lib = load_constructs()
    manifest = json.loads((OUT / "manifest.json").read_text())
    by_name = {m["name"]: m for m in manifest["jobs"]}
    errors = []
    expected_jobs = build_jobs(data)
    exp_by_name = {j["name"]: j for j in expected_jobs}

    def check_file(fn, names, seeds):
        p = OUT / fn
        obj = json.loads(p.read_text())
        if not isinstance(obj, list):
            errors.append(f"{fn}: top level is not a list")
            return 0
        if len(obj) > MAX_JOBS_PER_FILE:
            errors.append(f"{fn}: {len(obj)} jobs > {MAX_JOBS_PER_FILE}")
        got = [j.get("name") for j in obj]
        if got != names:
            errors.append(f"{fn}: job names/order differ from manifest")
        if len(set(got)) != len(got):
            errors.append(f"{fn}: duplicate names")
        for job in obj:
            n = job.get("name")
            for k in ("name", "modelSeeds", "sequences", "dialect", "version"):
                if k not in job:
                    errors.append(f"{fn}/{n}: missing {k}")
            if job.get("dialect") != "alphafoldserver" or job.get("version") != 1:
                errors.append(f"{fn}/{n}: dialect/version wrong")
            if job.get("modelSeeds") != seeds:
                errors.append(f"{fn}/{n}: modelSeeds {job.get('modelSeeds')} != {seeds}")
            if not isinstance(n, str) or not n.isascii() or len(n) > MAX_NAME:
                errors.append(f"{fn}/{n}: bad name")
            m = by_name.get(n)
            e = exp_by_name.get(n)
            if m is None or e is None:
                errors.append(f"{fn}/{n}: not in manifest/expected matrix")
                continue
            if (m["socket"], m["tag"], m["ca"]) != (e["socket"], e["tag"], e["ca"]):
                errors.append(f"{fn}/{n}: manifest construct ids differ from matrix")
            want = [lib[m["socket"]]["sequence"]] + ([lib[m["tag"]]["sequence"]] if m["tag"] else [])
            prots, ions = [], []
            for ent in job["sequences"]:
                if set(ent) == {"proteinChain"}:
                    pc = ent["proteinChain"]
                    if pc.get("count") != 1:
                        errors.append(f"{fn}/{n}: protein count != 1")
                    s = pc.get("sequence", "")
                    if set(s) - STANDARD_AA:
                        errors.append(f"{fn}/{n}: non-standard AA")
                    prots.append(s)
                elif set(ent) == {"ion"}:
                    ions.append(ent["ion"])
                else:
                    errors.append(f"{fn}/{n}: unexpected entity {list(ent)}")
            if prots != want:
                errors.append(f"{fn}/{n}: protein sequences do not match constructs.json ids")
            if m["ca"]:
                if ions != [{"ion": "CA", "count": 1}]:
                    errors.append(f"{fn}/{n}: expected exactly one CA ion, got {ions}")
            elif ions:
                errors.append(f"{fn}/{n}: mCa job contains ion {ions}")
            tok = sum(len(s) for s in prots) + len(ions)
            if tok != m["token_est"] or tok > MAX_TOKENS:
                errors.append(f"{fn}/{n}: token estimate mismatch/over limit ({tok})")
            if not n.endswith("_pCa" if m["ca"] else "_mCa"):
                errors.append(f"{fn}/{n}: name suffix disagrees with ca flag")
        return len(obj)

    all_names = [m["name"] for m in manifest["jobs"]]
    counts = {}
    counts["jobs_all.json"] = check_file("jobs_all.json", all_names, [])
    for b in ("jobs_batch01_apo", "jobs_batch02_natives_cross", "jobs_batch03_mutants_pCa"):
        names = [m["name"] for m in manifest["jobs"] if m["batch"] == b]
        counts[b + ".json"] = check_file(b + ".json", names, [])
    seed_names = [m["name"] for m in manifest["jobs"] if m["in_seeds_5"]]
    counts["jobs_seeds_5.json"] = check_file("jobs_seeds_5.json", seed_names, SEEDS_5)

    # batches partition jobs_all
    union = []
    for b in ("jobs_batch01_apo", "jobs_batch02_natives_cross", "jobs_batch03_mutants_pCa"):
        union += [j["name"] for j in json.loads((OUT / (b + ".json")).read_text())]
    if union != all_names:
        errors.append("batches do not partition jobs_all.json")

    # dedupe by (socket, tag, ca)
    keys = [(m["socket"], m["tag"], m["ca"]) for m in manifest["jobs"]]
    if len(set(keys)) != len(keys):
        errors.append("duplicate (socket, tag, ca) in manifest")

    # manifest source hashes current
    if manifest["source"]["constructs_json_sha256"] != sha256_file(CONSTRUCTS):
        errors.append("manifest constructs.json sha256 stale")

    # FASTA per job
    fa_files = sorted(FASTA_DIR.glob("*.fasta"))
    if len(fa_files) != len(all_names):
        errors.append(f"fasta_per_job has {len(fa_files)} files, expected {len(all_names)}")
    for m in manifest["jobs"]:
        fp = FASTA_DIR / f"{m['job_id']}_{m['name']}.fasta"
        if not fp.exists() or fp.read_text() != fasta_text(m, lib):
            errors.append(f"FASTA mismatch for {m['name']}")

    print("Job counts:")
    for k, v in counts.items():
        print(f"  {k:36s} {v}")
    print(f"  total unique jobs (jobs_all)         {len(all_names)}")
    print(f"  pCa / mCa                            {sum(m['ca'] for m in manifest['jobs'])} / {sum(not m['ca'] for m in manifest['jobs'])}")
    toks = [m["token_est"] for m in manifest["jobs"]]
    print(f"  token_est min/max                    {min(toks)} / {max(toks)} (limit {MAX_TOKENS})")
    if errors:
        print(f"VALIDATION FAILED ({len(errors)}):")
        for e in errors:
            print("  -", e)
        return 1
    print("VALIDATION OK: JSON arrays, required fields, sequences == constructs.json, "
          "standard AA only, CA ion only when pCa, batches partition jobs_all, FASTA match.")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="validate existing outputs only")
    a = ap.parse_args()
    if not a.check:
        build()
    sys.exit(validate())


if __name__ == "__main__":
    main()
