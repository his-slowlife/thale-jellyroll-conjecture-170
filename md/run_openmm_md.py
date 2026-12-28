#!/usr/bin/env python3
"""OpenMM MD runner for Conjecture #170 apo-socket / holo controls.

Protocol (explicit solvent):
  force field  amber14-all.xml (ff14SB) + amber14/tip3pfb.xml (TIP3P-FB, ions)
  solvent      TIP3P water placed by Modeller.addSolvent, 1.0 nm padding,
               rhombic dodecahedron by default, neutralize + 0.15 M NaCl
  nonbonded    PME, 1.0 nm cutoff, HBonds constraints, rigid water
  integrator   LangevinMiddleIntegrator, 300 K, 1/ps; 2 fs (default) or
               4 fs with HMR (--hmr, hydrogenMass = 3 amu)
  barostat     MonteCarloBarostat, 1 bar, 300 K, every 25 steps
  stages       minimize -> NVT (--nvt-ps, heavy-atom restraints 500 kJ/mol/nm^2)
               -> NPT (--npt-eq-ps, same restraints) -> unrestrained NPT (--ns)

Examples
  python run_openmm_md.py --system p3_apo_pCa --outdir runs/p3_apo_pCa --ns 100
  python run_openmm_md.py --system p2_apo_pCa --outdir runs/p2_apo_pCa --smoke
  python run_openmm_md.py --system xs2_holo_pCa --outdir runs/xs2 --ns 100 --hmr
"""
import argparse, json, os, sys, time, platform as pyplatform
import numpy as np

import openmm as mm
from openmm import app, unit

HERE = os.path.dirname(os.path.abspath(__file__))
SYSTEMS = ["p2_apo_pCa", "p2_apo_mCa", "p3_apo_pCa", "p3_apo_mCa", "p3_holo_pCa", "xs2_holo_pCa"]


def pick_platform(name, cpu_threads=None):
    avail = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    props = {}
    if name == "auto":
        for cand in ("CUDA", "OpenCL", "CPU"):
            if cand in avail:
                name = cand
                break
    if name not in avail:
        raise SystemExit(f"Platform {name} not available; available: {avail}")
    if name in ("CUDA", "OpenCL"):
        props["Precision"] = "mixed"
    if name == "CPU" and cpu_threads:
        props["Threads"] = str(cpu_threads)
    return mm.Platform.getPlatformByName(name), props, avail


def ps_to_steps(ps, dt_fs):
    return int(round(ps * 1000.0 / dt_fs))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--system", choices=SYSTEMS, help="named input in md/inputs/")
    src.add_argument("--pdb", help="path to a prepared PDB")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--ns", type=float, default=100.0, help="unrestrained NPT production length, ns")
    ap.add_argument("--nvt-ps", type=float, default=100.0)
    ap.add_argument("--npt-eq-ps", type=float, default=200.0)
    ap.add_argument("--restraint-k", type=float, default=500.0, help="kJ/mol/nm^2 on solute heavy atoms")
    ap.add_argument("--padding-nm", type=float, default=1.0)
    ap.add_argument("--box-shape", default="dodecahedron", choices=["cube", "dodecahedron", "octahedron"])
    ap.add_argument("--salt-molar", type=float, default=0.15)
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--timestep-fs", type=float, default=None, help="default 2 fs, or 4 fs with --hmr")
    ap.add_argument("--hmr", action="store_true", help="hydrogen mass repartitioning (3 amu)")
    ap.add_argument("--platform", default="auto", choices=["auto", "CUDA", "OpenCL", "CPU", "Reference"])
    ap.add_argument("--cpu-threads", type=int, default=None)
    ap.add_argument("--seed", type=int, default=170)
    ap.add_argument("--report-ps", type=float, default=10.0, help="trajectory/log interval")
    ap.add_argument("--checkpoint-ps", type=float, default=1000.0)
    ap.add_argument("--smoke", action="store_true",
                    help="short pipeline check: minimize + 2 ps NVT + 5 ps restrained NPT + 5 ps free NPT")
    ap.add_argument("--resume", action="store_true", help="resume production from outdir/production.chk")
    ap.add_argument("--setup-only", action="store_true", help="build solvated system and exit")
    args = ap.parse_args()

    pdb_path = args.pdb or os.path.join(HERE, "inputs", f"{args.system}.pdb")
    name = args.system or os.path.splitext(os.path.basename(pdb_path))[0]
    os.makedirs(args.outdir, exist_ok=True)
    dt_fs = args.timestep_fs or (4.0 if args.hmr else 2.0)
    if args.hmr and dt_fs > 4.0:
        raise SystemExit("With HMR use <= 4 fs")
    if not args.hmr and dt_fs > 2.0:
        raise SystemExit("Without HMR use <= 2 fs (HBonds constraints)")

    if args.smoke:
        nvt_ps, npt_eq_ps, prod_ps = 2.0, 5.0, 5.0
    else:
        nvt_ps, npt_eq_ps, prod_ps = args.nvt_ps, args.npt_eq_ps, args.ns * 1000.0

    log = {"system": name, "input_pdb": os.path.abspath(pdb_path), "args": vars(args),
           "openmm_version": mm.__version__, "host": pyplatform.node(),
           "timestep_fs": dt_fs, "stages": {}}
    t_start = time.time()

    # ---------------- topology ----------------
    pdb = app.PDBFile(pdb_path)
    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    modeller = app.Modeller(pdb.topology, pdb.positions)
    ss_in = [(a.residue.chain.id, a.residue.id, b.residue.chain.id, b.residue.id)
             for a, b in modeller.topology.bonds() if a.name == "SG" and b.name == "SG"]
    modeller.addHydrogens(ff, pH=7.0)
    n_solute_atoms = modeller.topology.getNumAtoms()
    modeller.addSolvent(ff, model="tip3p", padding=args.padding_nm * unit.nanometer,
                        boxShape=args.box_shape, positiveIon="Na+", negativeIon="Cl-",
                        ionicStrength=args.salt_molar * unit.molar, neutralize=True)
    top = modeller.topology

    counts = {}
    for r in top.residues():
        counts[r.name] = counts.get(r.name, 0) + 1
    ss_bonds = [(a.residue.chain.id, a.residue.id, b.residue.chain.id, b.residue.id)
                for a, b in top.bonds() if a.name == "SG" and b.name == "SG"]
    cys_hg = {r.id: any(a.name == "HG" for a in r.atoms()) for r in top.residues() if r.name == "CYS"}
    ca_atoms = [a.index for a in top.atoms() if a.element is not None and a.element.symbol == "Ca"]
    log["topology"] = {
        "disulfide_bonds_in_input": ss_in, "disulfide_bonds_after_prep": ss_bonds,
        "cys_has_HG": cys_hg, "calcium_atom_indices": ca_atoms,
        "solute_atoms_with_H": n_solute_atoms, "total_atoms": top.getNumAtoms(),
        "residue_counts": counts,
        "box_vectors_nm": [list(v.value_in_unit(unit.nanometer)) for v in top.getPeriodicBoxVectors()],
    }
    if ss_in and not ss_bonds:
        raise SystemExit("Disulfide present in input but lost during preparation")

    with open(os.path.join(args.outdir, "solvated_start.pdb"), "w") as fh:
        app.PDBFile.writeFile(top, modeller.positions, fh, keepIds=True)

    # ---------------- system ----------------
    hmass = 3.0 * unit.amu if args.hmr else None
    kw = dict(nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
              constraints=app.HBonds, rigidWater=True, ewaldErrorTolerance=0.0005)
    if hmass is not None:
        kw["hydrogenMass"] = hmass
    system = ff.createSystem(top, **kw)

    # heavy-atom positional restraints on solute (protein + Ca), relative to start coords
    restraint = mm.CustomExternalForce("0.5*k_rest*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k_rest", args.restraint_k * unit.kilojoule_per_mole / unit.nanometer**2)
    for p in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(p)
    solvent = {"HOH", "WAT", "NA", "CL", "Na+", "Cl-", "NA+", "CL-"}
    pos0 = modeller.positions
    n_rest = 0
    for a in top.atoms():
        if a.index >= n_solute_atoms:
            break
        if a.residue.name in solvent:
            continue
        if a.element is None or a.element.symbol == "H":
            continue
        xyz = pos0[a.index].value_in_unit(unit.nanometer)
        restraint.addParticle(a.index, list(xyz))
        n_rest += 1
    system.addForce(restraint)
    log["topology"]["restrained_heavy_atoms"] = n_rest

    nb = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)][0]
    q = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(system.getNumParticles()))
    log["topology"]["total_charge_e"] = round(q, 4)

    T = args.temperature * unit.kelvin
    system.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, T, 25))
    barostat = [f for f in system.getForces() if isinstance(f, mm.MonteCarloBarostat)][0]

    integrator = mm.LangevinMiddleIntegrator(T, 1.0 / unit.picosecond, dt_fs * unit.femtosecond)
    integrator.setRandomNumberSeed(args.seed)
    plat, props, avail = pick_platform(args.platform, args.cpu_threads)
    sim = app.Simulation(top, system, integrator, plat, props)
    sim.context.setPositions(modeller.positions)
    sim.context.setVelocitiesToTemperature(T, args.seed)
    log["platform"] = {"requested": args.platform, "used": plat.getName(), "available": avail,
                       "properties": props}
    print(f"[{name}] platform={plat.getName()} atoms={top.getNumAtoms()} charge={q:.3f} "
          f"disulfides={ss_bonds} Ca={len(ca_atoms)} dt={dt_fs} fs", flush=True)

    with open(os.path.join(args.outdir, "system.xml"), "w") as fh:
        fh.write(mm.XmlSerializer.serialize(system))

    if args.setup_only:
        with open(os.path.join(args.outdir, "setup_log.json"), "w") as fh:
            json.dump(log, fh, indent=2, default=str)
        print("setup-only: wrote solvated_start.pdb and system.xml")
        return

    def state_info():
        st = sim.context.getState(getEnergy=True)
        return st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    # ---------------- minimization ----------------
    barostat.setFrequency(0)  # no volume moves during minimization
    e_before = state_info()
    t0 = time.time()
    sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=0)
    e_after = state_info()
    log["stages"]["minimization"] = {"E_pot_before_kJ_mol": e_before, "E_pot_after_kJ_mol": e_after,
                                     "wall_s": round(time.time() - t0, 2)}
    st = sim.context.getState(getPositions=True)
    with open(os.path.join(args.outdir, "minimized.pdb"), "w") as fh:
        app.PDBFile.writeFile(top, st.getPositions(), fh, keepIds=True)
    print(f"[{name}] minimized: {e_before:.1f} -> {e_after:.1f} kJ/mol", flush=True)

    report_steps = max(1, ps_to_steps(args.report_ps if not args.smoke else 1.0, dt_fs))

    def run_stage(stage, ps, restrained, barostat_on, traj=True):
        restraint_k = args.restraint_k if restrained else 0.0
        sim.context.setParameter("k_rest", restraint_k)
        barostat.setFrequency(25 if barostat_on else 0)
        steps = ps_to_steps(ps, dt_fs)
        sim.reporters = []
        prefix = os.path.join(args.outdir, stage)
        sim.reporters.append(app.StateDataReporter(
            prefix + "_state.csv", report_steps, step=True, time=True, potentialEnergy=True,
            kineticEnergy=True, temperature=True, volume=True, density=True, speed=True,
            separator=","))
        if traj:
            sim.reporters.append(app.XTCReporter(prefix + ".xtc", report_steps))
        t0 = time.time()
        if steps > 0:
            sim.step(steps)
        wall = time.time() - t0
        sim.reporters = []
        ns_per_day = (steps * dt_fs / 1e6) / (wall / 86400.0) if wall > 0 and steps > 0 else None
        st = sim.context.getState(getEnergy=True)
        log["stages"][stage] = {"ps": ps, "steps": steps, "restrained": restrained,
                                "barostat": barostat_on, "wall_s": round(wall, 2),
                                "ns_per_day": None if ns_per_day is None else round(ns_per_day, 2),
                                "E_pot_end_kJ_mol": st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)}
        print(f"[{name}] {stage}: {ps} ps in {wall:.1f} s"
              + (f" ({ns_per_day:.2f} ns/day)" if ns_per_day else ""), flush=True)
        sim.saveState(prefix + "_final.xml")
        sim.saveCheckpoint(prefix + "_final.chk")

    if args.resume:
        chk = os.path.join(args.outdir, "production.chk")
        sim.loadCheckpoint(chk)
        print(f"[{name}] resumed from {chk}", flush=True)
    else:
        sim.context.setVelocitiesToTemperature(T, args.seed)
        run_stage("nvt_restrained", nvt_ps, True, False)
        run_stage("npt_restrained", npt_eq_ps, True, True)

    # production with checkpointing
    sim.context.setParameter("k_rest", 0.0)
    barostat.setFrequency(25)
    steps = ps_to_steps(prod_ps, dt_fs)
    chk_steps = max(1, ps_to_steps(args.checkpoint_ps, dt_fs))
    prefix = os.path.join(args.outdir, "production")
    append = args.resume
    sim.reporters = [
        app.StateDataReporter(prefix + "_state.csv", report_steps, step=True, time=True,
                              potentialEnergy=True, kineticEnergy=True, temperature=True,
                              volume=True, density=True, speed=True, separator=",", append=append),
        app.XTCReporter(prefix + ".xtc", report_steps, append=append),
        app.CheckpointReporter(prefix + ".chk", chk_steps),
    ]
    t0 = time.time()
    done = 0
    while done < steps:
        chunk = min(chk_steps, steps - done)
        sim.step(chunk)
        done += chunk
    wall = time.time() - t0
    sim.reporters = []
    ns_per_day = (steps * dt_fs / 1e6) / (wall / 86400.0) if wall > 0 and steps > 0 else None
    log["stages"]["production"] = {"ps": prod_ps, "steps": steps, "restrained": False, "barostat": True,
                                   "wall_s": round(wall, 2),
                                   "ns_per_day": None if ns_per_day is None else round(ns_per_day, 2)}
    print(f"[{name}] production: {prod_ps} ps in {wall:.1f} s"
          + (f" ({ns_per_day:.2f} ns/day)" if ns_per_day else ""), flush=True)
    sim.saveState(prefix + "_final.xml")
    sim.saveCheckpoint(prefix + "_final.chk")
    st = sim.context.getState(getPositions=True)
    with open(os.path.join(args.outdir, "production_final.pdb"), "w") as fh:
        app.PDBFile.writeFile(top, st.getPositions(), fh, keepIds=True)

    log["total_wall_s"] = round(time.time() - t_start, 2)
    with open(os.path.join(args.outdir, "run_log.json"), "w") as fh:
        json.dump(log, fh, indent=2, default=str)
    print(f"[{name}] done, total wall {log['total_wall_s']} s", flush=True)


if __name__ == "__main__":
    main()
