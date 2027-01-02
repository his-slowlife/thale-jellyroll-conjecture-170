#!/usr/bin/env python3
"""Day-7 AlphaFold Server batch for Conjecture #170: seed replicates only.

Rationale (Day-6 audit, audit/af3_server_day6/af3_day6_report.md): the native DAFE
job gave ipTM 0.44 with the Day-1 seed and 0.89 with seed 170604 on identical input.
A seed-to-seed spread of 0.45 ipTM is larger than every difference that Days 1-3 read
as biology, so no single-seed AF3 comparison in this repo can be trusted until the
seed spread of the positives is known.

This batch adds seeds to ten already-returned contents. It introduces NO new sequence:
every protein chain and every ion block is copied verbatim from the returned
*_job_request.json of the source job. Only `name` and `modelSeeds` change. --check
re-verifies that, byte for byte, against the returned requests.

Usage:
  python build_day7.py REQUEST_DIR OUT.json [--check]
REQUEST_DIR holds the returned *_job_request.json files, named <JOB_NAME>.json.
"""
import json, sys, os, collections

# (source job name, how many new seeds, why it is replicated)
# (source job name, short label used in the Day-7 name, new seeds, why it is replicated)
PLAN = [
    ("C170_P2_DRFE_WP190973958_pCa",   "DRFE",      6, "headline P2 positive, ipTM 0.90, one seed"),
    ("C170_P2_DAFE_A15R_pCa",          "DAFE_A15R", 4, "basis of the pos-5 ordering A<G<R, never replicated"),
    ("C170_XM2_P1sock_P3tag_pCa",      "XM2",       3, "positive control for every P1 comparison, ipTM 0.78"),
    ("C170_NAT_P3_WT25_pCa",           "NAT_P3",    3, "the only native pair that passes Stop-Gate 2, ipTM 0.87"),
    ("C170_D6_P1JR_P1WT20_P3tail_pCa", "P1_P3TAIL", 3, "the single P1 rescue (Day 6 job 9), one seed"),
    ("C170_NAT_P2_WT20_pCa",           "NAT_DAFE",  3, "native DAFE: pins the spread that broke Block C (0.44 vs 0.89)"),
    ("C170_P2_DRFE_R15A_pCa",          "DRFE_R15A", 2, "DRFE scaffold with Ala at pos 5, ipTM 0.89, one seed"),
    ("C170_D6_P2_WP_190976567_pCa",    "WP976567",  2, "Block D native R-tag that docked, ipTM 0.88"),
    ("C170_D6_P2_WP_190976833_pCa",    "WP976833",  2, "Block D native R-tag that docked, ipTM 0.89"),
    ("C170_D6_P3_W20L_pCa",            "W20L",      2, "borderline P3 W20L: native register, no confidence"),
]
SEED0 = 170701


def load(reqdir, name):
    with open(os.path.join(reqdir, name + ".json")) as fh:
        jobs = json.load(fh)
    assert len(jobs) == 1, name
    return jobs[0]


def build(reqdir):
    out, seed = [], SEED0
    for src, label, n, _why in PLAN:
        job = load(reqdir, src)
        for _ in range(n):
            out.append({
                "name": f"C170_D7_{label}_s{seed}",
                "modelSeeds": [str(seed)],
                "sequences": json.loads(json.dumps(job["sequences"])),
                "dialect": job["dialect"],
                "version": job["version"],
            })
            seed += 1
    return out


def check(reqdir, path):
    jobs = json.load(open(path))
    errs = []
    if len(jobs) != 30:
        errs.append(f"{len(jobs)} jobs, expected 30")
    names = [j["name"] for j in jobs]
    if len(set(names)) != len(names):
        errs.append("duplicate names: " + ",".join(n for n, c in collections.Counter(names).items() if c > 1))
    seeds = [j["modelSeeds"] for j in jobs]
    flat = [s for ss in seeds for s in ss]
    if any(len(ss) != 1 for ss in seeds):
        errs.append("every job must carry exactly one explicit seed")
    if len(set(flat)) != len(flat):
        errs.append("duplicate seeds")
    # every chain byte-identical to its source request, and seeds unused before
    used = set()
    for fn in os.listdir(reqdir):
        for j in json.load(open(os.path.join(reqdir, fn))):
            used.update(j.get("modelSeeds") or [])
    clash = sorted(set(flat) & used)
    if clash:
        errs.append("seeds already used in a returned job: " + ",".join(clash))
    want = build(reqdir)
    for a, b in zip(jobs, want):
        if a["name"] != b["name"]:
            errs.append(f"name mismatch {a['name']} != {b['name']}")
        if json.dumps(a["sequences"], sort_keys=True) != json.dumps(b["sequences"], sort_keys=True):
            errs.append(f"sequences of {a['name']} are not identical to the returned request")
        if a["dialect"] != b["dialect"] or a["version"] != b["version"]:
            errs.append(f"dialect/version mismatch in {a['name']}")
    aa = set("ACDEFGHIKLMNPQRSTVWY")
    for j in jobs:
        for s in j["sequences"]:
            if "proteinChain" in s and set(s["proteinChain"]["sequence"]) - aa:
                errs.append(f"non-standard residue in {j['name']}")
    return errs


if __name__ == "__main__":
    reqdir, out = sys.argv[1], sys.argv[2]
    if "--check" in sys.argv:
        e = check(reqdir, out)
        print("\n".join(e) if e else f"OK: {out} validates against {reqdir}")
        sys.exit(1 if e else 0)
    jobs = build(reqdir)
    with open(out, "w") as fh:
        json.dump(jobs, fh, indent=2)
        fh.write("\n")
    print(f"wrote {len(jobs)} jobs to {out}")
