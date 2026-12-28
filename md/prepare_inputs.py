#!/usr/bin/env python3
"""Extract clean MD starting structures for Conjecture #170 from AF3 Day-1 mmCIFs.

Source: folds_2026_12_28_10_42.zip (AlphaFold Server). For each source job the
sample with the highest ranking_score is used (ties -> lowest sample index,
which is also the AlphaFold Server ordering; model_0 in both jobs here).

Outputs (md/inputs/):
  p2_apo_pCa.pdb   XS2 chain A + CA            (P2 socket, C1-C33 disulfide)
  p2_apo_mCa.pdb   XS2 chain A                 (same coordinates, CA removed)
  p3_apo_pCa.pdb   NAT_P3_WT25_pCa chain A + CA
  p3_apo_mCa.pdb   NAT_P3_WT25_pCa chain A     (same coordinates, CA removed)
  p3_holo_pCa.pdb  NAT_P3_WT25_pCa chains A+B+CA
  xs2_holo_pCa.pdb XS2 chains A+B+CA           (C1-C33 disulfide)
  extraction_report.json  provenance + verification numbers

Disulfides: AF3 mmCIFs carry no struct_conn records, so the C1-C33 bond is
detected from the SG-SG distance (< 2.5 A) and written as an SSBOND record.
Only heavy atoms are present (AF3); hydrogens are added by the MD runner.
"""
import argparse, hashlib, io, itertools, json, os, zipfile
import gemmi

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_ZIP = "/workspace/conjecture170/folds_2026_12_28_10_42.zip"

SOURCES = {
    "XS2": "c170_xs2_p2sock_p1tag_pca",
    "NAT_P3": "c170_nat_p3_wt25_pca",
}
# output name -> (source key, chains to keep, socket label, state)
OUTPUTS = {
    "p2_apo_pCa.pdb":   ("XS2", ["A", "C"], "P2", "apo+Ca"),
    "p2_apo_mCa.pdb":   ("XS2", ["A"], "P2", "apo-Ca"),
    "p3_apo_pCa.pdb":   ("NAT_P3", ["A", "C"], "P3", "apo+Ca"),
    "p3_apo_mCa.pdb":   ("NAT_P3", ["A"], "P3", "apo-Ca"),
    "p3_holo_pCa.pdb":  ("NAT_P3", ["A", "B", "C"], "P3", "holo+Ca"),
    "xs2_holo_pCa.pdb": ("XS2", ["A", "B", "C"], "P2", "holo+Ca"),
}
SS_CUTOFF = 2.5


def sha256(b):
    return hashlib.sha256(b).hexdigest()


def best_sample(z, job):
    scores = []
    for i in range(5):
        name = f"{job}/fold_{job}_summary_confidences_{i}.json"
        d = json.loads(z.read(name))
        scores.append((d["ranking_score"], d.get("iptm"), i))
    best = sorted(scores, key=lambda t: (-t[0], t[2]))[0]
    return best[2], scores


def ssbond_line(serial, c1, r1, c2, r2, dist):
    return (f"SSBOND {serial:>3} CYS {c1} {r1:>4}    CYS {c2} {r2:>4}"
            f"{'':>23}{1555:>6}{1555:>6}  {dist:5.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", default=DEFAULT_ZIP)
    ap.add_argument("--outdir", default=os.path.join(HERE, "inputs"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    z = zipfile.ZipFile(args.zip)
    report = {"source_zip": os.path.abspath(args.zip),
              "source_zip_sha256": sha256(open(args.zip, "rb").read()),
              "sources": {}, "outputs": {}}
    models = {}
    for key, job in SOURCES.items():
        idx, scores = best_sample(z, job)
        cif_name = f"{job}/fold_{job}_model_{idx}.cif"
        cif = z.read(cif_name)
        st = gemmi.read_structure_string(cif.decode())
        st.setup_entities()
        models[key] = st
        report["sources"][key] = {
            "job": job, "chosen_sample": idx, "cif_member": cif_name,
            "cif_sha256": sha256(cif),
            "samples_ranking_score_iptm": [
                {"sample": i, "ranking_score": s, "iptm": ip} for s, ip, i in scores],
        }

    for out, (key, keep, socket, state) in OUTPUTS.items():
        st = models[key].clone()
        model = st[0]
        # NOTE: gemmi Chain handles kept in a list go stale after remove_chain()
        # (their .name becomes ''), so re-read chain names from the model each time.
        for name in [ch.name for ch in model]:
            if name not in keep:
                model.remove_chain(name)
        present = sorted(ch.name for ch in model)
        if present != sorted(keep):
            raise RuntimeError(f"{out}: chains present {present} != requested {sorted(keep)}")
        # disulfides by SG-SG proximity on chain A
        ss = []
        cys = [(ch.name, r.seqid.num, r.find_atom("SG", "*"))
               for ch in model for r in ch if r.name == "CYS"]
        for a, b in itertools.combinations(cys, 2):
            d = a[2].pos.dist(b[2].pos)
            if d < SS_CUTOFF:
                ss.append((a[0], a[1], b[0], b[1], d))
        pdb = st.make_pdb_string()
        lines = pdb.splitlines()
        # insert SSBOND records after SEQRES/header block, before first ATOM
        ins = next(i for i, l in enumerate(lines) if l.startswith(("ATOM", "HETATM")))
        ss_lines = [ssbond_line(k + 1, *s[:4], s[4]) for k, s in enumerate(ss)]
        header = [f"REMARK 900 CONJECTURE #170 MD INPUT {out}",
                  f"REMARK 900 SOURCE {report['sources'][key]['cif_member']} (best ranking_score sample)",
                  f"REMARK 900 KEPT CHAINS {'+'.join(keep)}; SOCKET {socket}; STATE {state}",
                  "REMARK 900 HEAVY ATOMS ONLY (AF3); HYDROGENS ADDED BY run_openmm_md.py"]
        lines = lines[:ins] + header + ss_lines + lines[ins:]
        path = os.path.join(args.outdir, out)
        with open(path, "w") as fh:
            fh.write("\n".join(lines) + "\n")

        # verification
        chk = gemmi.read_structure(path)
        m = chk[0]
        chains = {}
        for ch in m:
            res = [r for r in ch if r.name != "HOH"]
            chains[ch.name] = {
                "residues": len(res),
                "range": [res[0].seqid.num, res[-1].seqid.num],
                "atoms": sum(len(r) for r in res),
                "first_last": res[0].name + ".." + res[-1].name,
                "sequence": "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
                                    for r in res) if ch.name != "C" else res[0].name,
            }
        ca = [(ch.name, r.name, a.name, a.element.name) for ch in m for r in ch for a in r
              if a.element.name == "Ca"]
        report["outputs"][out] = {
            "source": key, "socket": socket, "state": state, "kept_chains": keep,
            "chains": chains,
            "total_atoms": sum(c["atoms"] for c in chains.values()),
            "calcium": ca,
            "ssbond_records": [l for l in lines if l.startswith("SSBOND")],
            "disulfides_detected": [
                {"cys1": f"{s[0]}:{s[1]}", "cys2": f"{s[2]}:{s[3]}", "SG_SG_A": round(s[4], 3)} for s in ss],
            "all_cys_chain_A": [r.seqid.num for r in m["A"] if r.name == "CYS"],
            "sha256": sha256(open(path, "rb").read()),
        }
    with open(os.path.join(args.outdir, "extraction_report.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    for out, d in report["outputs"].items():
        print(out, {k: (v["residues"], v["range"], v["atoms"]) for k, v in d["chains"].items()},
              "Ca:", d["calcium"], "SS:", d["disulfides_detected"], "total", d["total_atoms"])


if __name__ == "__main__":
    main()
