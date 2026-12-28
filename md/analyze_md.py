#!/usr/bin/env python3
"""Trajectory analysis for Conjecture #170 MD runs.

Reads a run directory produced by run_openmm_md.py (solvated_start.pdb topology
+ production.xtc, optionally equilibration xtcs) and writes:
  analysis/<stage>_metrics.csv   per-frame metrics
  analysis/<stage>_rmsf.csv      per-residue socket CA RMSF
  analysis/summary.json          means / sds / fractions (computed, never assumed)

Metrics
  socket_bb_rmsd_A        backbone (N,CA,C,O) RMSD of socket chain A vs the
                          starting (minimized) structure, after socket-backbone superposition
  cleft_*                 CA-CA distances between the two socket elements that flank
                          the strand-1 slot (see CLEFT below), plus the slot width
  ca_*                    Ca2+ to ligand-atom distances (socket loop carbonyls,
                          C-terminal Asp OD1/OD2, and for holo tag pos-5 carbonyl and
                          pos-7 Glu OE1/OE2), Ca2+ coordination number (protein O < 3.0 A),
                          Ca2+ displacement from its start position
  disulfide_A             SG-SG distance of C1-C33 (P2 socket only)
  hbonds_interchain       backbone-backbone H-bonds between socket (A) and tag (B)
                          (Baker-Hubbard criterion), and count of the reference
                          AF3 interface H-bonds still present (N/O...O/N < 3.5 A)
  tag_bb_rmsd_A           tag backbone RMSD after superposition on the socket
  w20_*                   tag W20 burial: heavy-atom contacts (< 4.5 A) with socket,
                          side-chain SASA, min distance to socket
"""
import argparse, json, os
import numpy as np
import mdtraj as md

HERE = os.path.dirname(os.path.abspath(__file__))

# Socket definitions (chain A numbering as in the AF3 inputs).
SOCKETS = {
    "P2": {  # XS2 socket, C1-C33 disulfide
        # strand-1 slot: N-terminal strand A:2-6 on one side, C-terminal strand A:184-188 on the other
        "cleft_pairs": {"cleft_T2_D184": (("A", 2), ("A", 184)),
                        "cleft_V3_D184": (("A", 3), ("A", 184)),
                        "cleft_R5_F186": (("A", 5), ("A", 186)),
                        "cleft_W6_F186": (("A", 6), ("A", 186))},
        "loop_pairs": {"caloop_G30_D184": (("A", 30), ("A", 184)),
                       "caloop_C33_D184": (("A", 33), ("A", 184))},
        "ca_socket_ligands": {"ca_A30O": ("A", 30, "O"), "ca_A33O": ("A", 33, "O"),
                              "ca_A184OD1": ("A", 184, "OD1"), "ca_A184OD2": ("A", 184, "OD2")},
        "disulfide": (("A", 1), ("A", 33)),
        "core_residues": None,
    },
    "P3": {  # NAT_P3 socket, no disulfide
        # strand-1 slot: N-terminal strand A:19-24 (pairs with tag tail) ... the tag core
        # IFSDGFE H-bonds to C-terminal strand A:163-165; N-terminal loop A:2-5 binds Ca.
        "cleft_pairs": {"cleft_V19_F163": (("A", 19), ("A", 163)),
                        "cleft_D21_F163": (("A", 21), ("A", 163)),
                        "cleft_S23_S165": (("A", 23), ("A", 165)),
                        "cleft_P24_S165": (("A", 24), ("A", 165))},
        "loop_pairs": {"caloop_T2_D161": (("A", 2), ("A", 161)),
                       "caloop_F5_D161": (("A", 5), ("A", 161))},
        "ca_socket_ligands": {"ca_A2O": ("A", 2, "O"), "ca_A5O": ("A", 5, "O"),
                              "ca_A161OD1": ("A", 161, "OD1"), "ca_A161OD2": ("A", 161, "OD2")},
        "disulfide": None,
        "core_residues": None,
    },
}
# Tag ligands (chain B) keyed by socket/holo system: pos-5 carbonyl and pos-7 Glu.
TAG_CA_LIGANDS = {
    "xs2_holo_pCa": {"ca_B18O_pos5": ("B", 18, "O"), "ca_B20OE1_pos7": ("B", 20, "OE1"),
                     "ca_B20OE2_pos7": ("B", 20, "OE2")},
    "p3_holo_pCa": {"ca_B11O_pos5": ("B", 11, "O"), "ca_B13OE1_pos7": ("B", 13, "OE1"),
                    "ca_B13OE2_pos7": ("B", 13, "OE2")},
}
SYSTEM_SOCKET = {"p2_apo_pCa": "P2", "p2_apo_mCa": "P2", "xs2_holo_pCa": "P2",
                 "p3_apo_pCa": "P3", "p3_apo_mCa": "P3", "p3_holo_pCa": "P3"}


def atom_index(top, chain, resseq, name):
    sel = top.select(f"chainid {ord(chain) - ord('A')} and resSeq {resseq} and name {name}")
    # mdtraj chainid is index, not name; verify via chain object
    out = [i for i in sel if top.atom(i).residue.chain.chain_id == chain
           or top.atom(i).residue.chain.index == ord(chain) - ord("A")]
    if len(out) != 1:
        # fallback: match by chain id string
        out = [a.index for a in top.atoms if a.residue.chain.chain_id == chain
               and a.residue.resSeq == resseq and a.name == name]
    if len(out) != 1:
        raise KeyError(f"atom {chain}:{resseq}:{name} found {len(out)} times")
    return out[0]


def ca_index(top):
    idx = [a.index for a in top.atoms if a.element.symbol == "Ca"]
    return idx[0] if idx else None


def detect_system(rundir, override):
    if override:
        return override
    log = os.path.join(rundir, "run_log.json")
    if os.path.exists(log):
        return json.load(open(log))["system"]
    base = os.path.basename(os.path.normpath(rundir))
    for s in SYSTEM_SOCKET:
        if s in base:
            return s
    raise SystemExit("Cannot detect system; pass --system")


def reference_hbonds(top, ref_xyz):
    """Inter-chain backbone H-bond candidates present in the reference frame (<3.5 A)."""
    A = [a.index for a in top.atoms if a.residue.chain.chain_id == "A" and a.name in ("N", "O")]
    B = [a.index for a in top.atoms if a.residue.chain.chain_id == "B" and a.name in ("N", "O")]
    pairs = []
    for i in B:
        for j in A:
            d = np.linalg.norm(ref_xyz[i] - ref_xyz[j]) * 10.0
            # only N...O pairs can be H-bonds (exclude O...O / N...N contacts)
            if d < 3.5 and top.atom(i).name != top.atom(j).name:
                pairs.append((i, j))
    return pairs


def label(top, i):
    a = top.atom(i)
    return f"{a.residue.chain.chain_id}:{a.residue.resSeq}:{a.residue.name}:{a.name}"


def analyze(rundir, stage, system, ref_pdb, stride):
    top_pdb = os.path.join(rundir, "solvated_start.pdb")
    traj_path = os.path.join(rundir, f"{stage}.xtc")
    if ref_pdb is None:
        cand = os.path.join(rundir, "minimized.pdb")
        ref_pdb = cand if os.path.exists(cand) else top_pdb
    top = md.load_topology(top_pdb)
    ref = md.load(ref_pdb)
    # strip solvent for speed
    solute = top.select("not (water or resname NA or resname CL)")
    t = md.load(traj_path, top=top_pdb, stride=stride)
    # Make molecules whole across periodic boundaries (XTC frames are wrapped),
    # then drop solvent. Without this, Ca2+ / tag distances can jump by a box length.
    anchor = [set(a for a in t.topology.atoms if a.residue.chain.index == 0)]
    if t.unitcell_vectors is not None:
        t.image_molecules(inplace=True, anchor_molecules=anchor)
    if ref.unitcell_vectors is not None:
        ref.image_molecules(inplace=True, anchor_molecules=[set(a for a in ref.topology.atoms
                                                                if a.residue.chain.index == 0)])
    t = t.atom_slice(solute)
    ref = ref.atom_slice(solute)
    top = t.topology
    socket = SYSTEM_SOCKET[system]
    S = SOCKETS[socket]
    chains = sorted({a.residue.chain.chain_id for a in top.atoms})
    holo = "B" in chains
    ca = ca_index(top)

    bbA = top.select("chainid 0 and backbone")
    caA = top.select("chainid 0 and name CA")

    out = {"time_ps": t.time}
    # RMSD of socket backbone
    t_al = t.superpose(ref, atom_indices=bbA)
    out["socket_bb_rmsd_A"] = md.rmsd(t, ref, atom_indices=bbA) * 10.0

    # RMSF of socket CA after superposition
    rmsf = md.rmsf(t, ref, atom_indices=caA) * 10.0
    resids = [top.atom(i).residue.resSeq for i in caA]
    resnames = [top.atom(i).residue.name for i in caA]

    # cleft
    for group in ("cleft_pairs", "loop_pairs"):
        cols = []
        for k, ((c1, r1), (c2, r2)) in S[group].items():
            i = atom_index(top, c1, r1, "CA"); j = atom_index(top, c2, r2, "CA")
            d = md.compute_distances(t, [[i, j]])[:, 0] * 10.0
            out[k] = d
            if group == "cleft_pairs":
                cols.append(d)
        if group == "cleft_pairs":
            out["cleft_slot_width_A"] = np.mean(cols, axis=0)

    # disulfide
    if S["disulfide"]:
        (c1, r1), (c2, r2) = S["disulfide"]
        i = atom_index(top, c1, r1, "SG"); j = atom_index(top, c2, r2, "SG")
        out["disulfide_SG_SG_A"] = md.compute_distances(t, [[i, j]])[:, 0] * 10.0

    # calcium
    if ca is not None:
        for k, (c, r, n) in S["ca_socket_ligands"].items():
            j = atom_index(top, c, r, n)
            out[k] = md.compute_distances(t, [[ca, j]])[:, 0] * 10.0
        if system in TAG_CA_LIGANDS and holo:
            for k, (c, r, n) in TAG_CA_LIGANDS[system].items():
                j = atom_index(top, c, r, n)
                out[k] = md.compute_distances(t, [[ca, j]])[:, 0] * 10.0
        prot_O = [a.index for a in top.atoms if a.element.symbol == "O" and a.residue.is_protein]
        d = md.compute_distances(t, [[ca, j] for j in prot_O]) * 10.0
        out["ca_protein_O_within_3A"] = (d < 3.0).sum(axis=1)
        out["ca_protein_O_within_3p2A"] = (d < 3.2).sum(axis=1)
        # occupancy of every protein oxygen within 3.0 A of Ca2+ (ligand exchange / recruitment)
        occ = (d < 3.0).mean(axis=0)
        lig_occ = {label(top, prot_O[k]): float(occ[k]) for k in range(len(prot_O)) if occ[k] > 0}
        # water oxygens within 3.0 A of Ca2+ (from the unstripped trajectory, loaded separately below)
        # displacement relative to start after socket alignment
        out["ca_displacement_A"] = np.linalg.norm(t_al.xyz[:, ca, :] - ref.xyz[0, ca, :], axis=1) * 10.0
        # nearest protein oxygen identity per frame (for ligand exchange detection)
        nearest = d.argmin(axis=1)
        # store nothing per-frame for identity; summarize later
    # holo metrics
    hb_ref_pairs = []
    if holo:
        bbB = [a.index for a in top.atoms if a.residue.chain.chain_id == "B" and a.is_backbone]
        out["tag_bb_rmsd_A"] = md.rmsd(t, ref, atom_indices=bbB) * 10.0  # t already superposed on socket
        hb = md.baker_hubbard(t, freq=0.0, periodic=False)
        inter = [(d_, h, a_) for d_, h, a_ in hb
                 if top.atom(d_).residue.chain.chain_id != top.atom(a_).residue.chain.chain_id
                 and top.atom(d_).name in ("N",) and top.atom(a_).name in ("O",)]
        counts = np.zeros(t.n_frames, dtype=int)
        for d_, h, a_ in inter:
            dist = np.linalg.norm(t.xyz[:, h, :] - t.xyz[:, a_, :], axis=1) * 10.0
            v1 = t.xyz[:, d_, :] - t.xyz[:, h, :]
            v2 = t.xyz[:, a_, :] - t.xyz[:, h, :]
            ang = np.degrees(np.arccos(np.clip(np.sum(v1 * v2, axis=1) /
                                              (np.linalg.norm(v1, axis=1) * np.linalg.norm(v2, axis=1)), -1, 1)))
            counts += ((dist < 2.5) & (ang > 120)).astype(int)
        out["hbonds_interchain_backbone"] = counts
        hb_ref_pairs = reference_hbonds(top, ref.xyz[0])
        if hb_ref_pairs:
            dd = md.compute_distances(t, hb_ref_pairs) * 10.0
            out["hbonds_reference_set_present"] = (dd < 3.5).sum(axis=1)
        # W20 burial (P3 tag)
        w20 = [a.index for a in top.atoms if a.residue.chain.chain_id == "B" and a.residue.resSeq == 20
               and a.residue.name == "TRP"]
        if w20:
            w20h = [i for i in w20 if top.atom(i).element.symbol != "H"]
            sock_h = [a.index for a in top.atoms if a.residue.chain.chain_id == "A" and a.element.symbol != "H"]
            pairs = [[i, j] for i in w20h for j in sock_h]
            dd = md.compute_distances(t, pairs) * 10.0
            out["w20_socket_heavy_contacts_4p5A"] = (dd < 4.5).sum(axis=1)
            out["w20_min_dist_to_socket_A"] = dd.min(axis=1)
            sasa = md.shrake_rupley(t, mode="residue") * 100.0  # nm^2 -> A^2
            ridx = [r.index for r in top.residues if r.chain.chain_id == "B" and r.resSeq == 20][0]
            out["w20_sasa_A2"] = sasa[:, ridx]
            sc = [i for i in w20 if top.atom(i).name not in ("N", "CA", "C", "O")]
            out["w20_sidechain_rmsd_A"] = md.rmsd(t, ref, atom_indices=sc) * 10.0

    outdir = os.path.join(rundir, "analysis")
    os.makedirs(outdir, exist_ok=True)
    keys = list(out.keys())
    arr = np.column_stack([np.asarray(out[k], dtype=float) for k in keys])
    csv = os.path.join(outdir, f"{stage}_metrics.csv")
    np.savetxt(csv, arr, delimiter=",", header=",".join(keys), comments="", fmt="%.4f")
    with open(os.path.join(outdir, f"{stage}_rmsf.csv"), "w") as fh:
        fh.write("resSeq,resname,rmsf_A\n")
        for r, n, v in zip(resids, resnames, rmsf):
            fh.write(f"{r},{n},{v:.4f}\n")

    summary = {"system": system, "socket": socket, "stage": stage, "trajectory": traj_path,
               "reference": ref_pdb, "n_frames": int(t.n_frames),
               "time_ps_range": [float(t.time[0]), float(t.time[-1])],
               "holo": holo, "calcium_present": ca is not None, "metrics": {}}
    for k in keys:
        if k == "time_ps":
            continue
        v = np.asarray(out[k], dtype=float)
        summary["metrics"][k] = {"start": float(v[0]), "end": float(v[-1]),
                                 "mean": float(v.mean()), "sd": float(v.std()),
                                 "min": float(v.min()), "max": float(v.max())}
    if ca is not None:
        summary["ca_protein_O_occupancy_within_3A"] = dict(sorted(lig_occ.items(), key=lambda kv: -kv[1]))
        summary["ca_water_O_within_3A"] = water_coord(rundir, stage, stride)
    if hb_ref_pairs:
        summary["reference_interchain_hbonds"] = [f"{label(top, i)}--{label(top, j)}" for i, j in hb_ref_pairs]
        summary["n_reference_interchain_hbonds"] = len(hb_ref_pairs)
    summary["socket_rmsf_A"] = {"mean": float(rmsf.mean()), "max": float(rmsf.max()),
                                "max_resSeq": int(resids[int(np.argmax(rmsf))])}
    # reference values of distances in the starting structure
    return summary, csv


def water_coord(rundir, stage, stride):
    """Per-frame count of water oxygens within 3.0 A of Ca2+, using minimum-image distances."""
    top_pdb = os.path.join(rundir, "solvated_start.pdb")
    full = md.load(os.path.join(rundir, f"{stage}.xtc"), top=top_pdb, stride=stride)
    ca = ca_index(full.topology)
    wat = [a.index for a in full.topology.atoms if a.residue.name in ("HOH", "WAT") and a.element.symbol == "O"]
    if ca is None or not wat:
        return None
    periodic = full.unitcell_vectors is not None
    d = md.compute_distances(full, [[ca, w] for w in wat], periodic=periodic) * 10.0
    n = (d < 3.0).sum(axis=1)
    return {"mean": float(n.mean()), "min": int(n.min()), "max": int(n.max())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rundirs", nargs="+")
    ap.add_argument("--stage", default="production", choices=["production", "nvt_restrained", "npt_restrained"])
    ap.add_argument("--system", default=None, choices=list(SYSTEM_SOCKET))
    ap.add_argument("--ref", default=None, help="reference PDB (default rundir/minimized.pdb)")
    ap.add_argument("--stride", type=int, default=1)
    args = ap.parse_args()
    for rd in args.rundirs:
        system = detect_system(rd, args.system)
        summ, csv = analyze(rd, args.stage, system, args.ref, args.stride)
        with open(os.path.join(rd, "analysis", f"{args.stage}_summary.json"), "w") as fh:
            json.dump(summ, fh, indent=2)
        print(f"== {rd} [{system}] {args.stage}: {summ['n_frames']} frames, "
              f"t={summ['time_ps_range']} ps -> {csv}")
        for k, v in summ["metrics"].items():
            print(f"   {k:36s} start {v['start']:8.3f}  mean {v['mean']:8.3f}  sd {v['sd']:7.3f}  "
                  f"min {v['min']:8.3f}  max {v['max']:8.3f}")


if __name__ == "__main__":
    main()
