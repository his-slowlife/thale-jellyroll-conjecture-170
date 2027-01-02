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

Checkpointing / resume
  During production, checkpoints are written atomically every --checkpoint-ps
  (production.chk, previous one kept as production.chk.prev) together with a
  portable serialized state (production_state.xml). production_meta.json records
  the step at which production started and the protocol, and DONE is written
  when production reaches its target length.
  --resume continues an interrupted run WITHOUT rebuilding the solvent (the
  solvent placement is not seeded, so a rebuilt box would not match the
  checkpoint): topology and System are read back from solvated_start.pdb and
  system.xml, the checkpoint is loaded, trajectory/CSV frames written after the
  checkpoint are trimmed, and only the remaining production steps are run.
  --ns is always the TOTAL production length. If the run was interrupted during
  equilibration, --resume restarts that system from the beginning.

Examples
  python run_openmm_md.py --system p3_apo_pCa --outdir runs/p3_apo_pCa --ns 100
  python run_openmm_md.py --system p3_apo_pCa --outdir runs/p3_apo_pCa --ns 100 --resume
  python run_openmm_md.py --system p2_apo_pCa --outdir runs/p2_apo_pCa --smoke
  python run_openmm_md.py --system xs2_holo_pCa --outdir runs/xs2 --ns 100 --hmr
"""
import argparse, csv, json, os, random, shutil, signal, sys, time, platform as pyplatform
import numpy as np

import openmm as mm
from openmm import app, unit

HERE = os.path.dirname(os.path.abspath(__file__))
SYSTEMS = ["p2_apo_pCa", "p2_apo_mCa", "p3_apo_pCa", "p3_apo_mCa", "p3_holo_pCa", "xs2_holo_pCa"]

EXIT_RESTART_FROM_SCRATCH = 3  # --resume found no usable production checkpoint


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


def write_json_atomic(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=2, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


class AtomicCheckpointReporter:
    """Like app.CheckpointReporter, but writes to a temp file and renames it into
    place, keeping the previous checkpoint as <file>.prev. Optionally also writes a
    portable serialized State (<state_file>) the same way."""

    def __init__(self, file, reportInterval, state_file=None):
        self._file = file
        self._reportInterval = int(reportInterval)
        self._state_file = state_file

    def describeNextReport(self, simulation):
        steps = self._reportInterval - simulation.currentStep % self._reportInterval
        return {"steps": steps, "periodic": None, "include": []}

    def report(self, simulation, state):
        save_checkpoint_atomic(simulation, self._file, self._state_file)


def _atomic_save(path, saver, prev=None):
    tmp = path + ".tmp"
    saver(tmp)
    if prev and os.path.exists(path):
        try:
            os.replace(path, prev)
        except OSError:
            pass
    os.replace(tmp, path)


def _sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _write_sha(path):
    tmp = path + ".sha256.tmp"
    with open(tmp, "w") as fh:
        fh.write(_sha256(path) + "\n")
    os.replace(tmp, path + ".sha256")


def csv_energy_at_step(path, step):
    if not os.path.exists(path):
        return None
    val = None
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split(",")
            if len(parts) < 3 or not line.endswith("\n"):
                continue
            try:
                if int(parts[0].strip('"')) == int(step):
                    val = float(parts[2])
            except ValueError:
                continue
    return val


def checkpoint_intact(path):
    """False if a sha256 sidecar exists and does not match (torn/corrupt checkpoint)."""
    side = path + ".sha256"
    if not os.path.exists(side):
        return True
    try:
        return open(side).read().strip() == _sha256(path)
    except OSError:
        return False


def finite_state(sim):
    e = sim.context.getState(getEnergy=True, getPositions=True)
    epot = e.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    xyz = np.asarray(e.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    return bool(np.isfinite(epot) and np.isfinite(xyz).all())


def save_checkpoint_atomic(simulation, chk_path, state_path=None):
    def _chk(p):
        with open(p, "wb") as fh:
            simulation.saveCheckpoint(fh)
            fh.flush()
            os.fsync(fh.fileno())
    _atomic_save(chk_path, _chk, prev=chk_path + ".prev")
    # sha256 sidecars let --resume detect a checkpoint torn by a crash / partial copy.
    if os.path.exists(chk_path + ".sha256") and os.path.exists(chk_path + ".prev"):
        shutil.copyfile(chk_path + ".sha256", chk_path + ".prev.sha256")
    _write_sha(chk_path)
    if state_path:
        def _st(p):
            simulation.saveState(p)
        _atomic_save(state_path, _st, prev=state_path + ".prev")


def read_csv_steps(path):
    """Step numbers recorded in a StateDataReporter CSV (robust to a truncated last line)."""
    steps = []
    if not os.path.exists(path):
        return steps
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            first = line.split(",")[0].strip('"')
            try:
                steps.append(int(first))
            except ValueError:
                continue
    return steps


def trim_csv(path, max_step):
    """Drop rows with Step > max_step (and any truncated/duplicate rows)."""
    if not os.path.exists(path):
        return 0
    with open(path) as fh:
        lines = fh.readlines()
    keep, seen, dropped = [], set(), 0
    for line in lines:
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            keep.append(line if line.endswith("\n") else line + "\n")
            continue
        if not line.endswith("\n"):
            dropped += 1  # truncated last line
            continue
        try:
            step = int(s.split(",")[0].strip('"'))
        except ValueError:
            dropped += 1
            continue
        if step > max_step or step in seen:
            dropped += 1
            continue
        seen.add(step)
        keep.append(line)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.writelines(keep)
    os.replace(tmp, path)
    return dropped


def trim_xtc(path, n_keep):
    """Keep only the first n_keep frames of an XTC file."""
    if not os.path.exists(path):
        return 0
    import mdtraj as md
    with md.formats.XTCTrajectoryFile(path) as f:
        xyz, times, steps, boxes = f.read()
    n = len(xyz)
    if n <= n_keep:
        return 0
    if n_keep <= 0:
        os.remove(path)  # nothing to keep; production will start a fresh XTC
        return n
    tmp = path + ".tmp"
    with md.formats.XTCTrajectoryFile(tmp, "w") as f:
        f.write(xyz[:n_keep], time=times[:n_keep], step=steps[:n_keep], box=boxes[:n_keep])
    os.replace(tmp, path)
    return n - n_keep


def expected_frames(step, start_step, report_steps):
    """Frames a reporter with interval report_steps writes between start_step and step."""
    return max(0, step // report_steps - start_step // report_steps)


def fmt_atoms(entries, limit=5):
    """One-line description of atoms from describe_pair or largest_forces. The residue id is the
    one in the topology, which runs past the atom count for added solvent, so the atom index is
    given as well."""
    return ", ".join("%s %s%s:%s (#%d)" % (e["residue"], e["chain"], e["resid"], e["atom"],
                                           e["atom_index"])
                     for e in (entries or [])[:limit])


def lj_atom_indices(topology):
    """Heavy atoms. A freshly tiled water box routinely holds hydrogen contacts down to about
    0.135 nm, in the cell and across the boundary, which minimisation clears and which cost
    little: TIP3P hydrogens carry no Lennard-Jones radius at all. Measured on boxes that run,
    the closest heavy-atom pair is 0.23 nm inside the cell and 0.18 nm across the boundary, so
    a heavy-atom contact is the signal worth acting on."""
    import numpy as _np
    return _np.array([a.index for a in topology.atoms()
                      if a.element is not None and a.element.symbol != "H"])


def closest_nonbonded_pair(topology, positions, cutoff_nm=0.2):
    """Smallest distance between two Lennard-Jones atoms that are not bonded to each other or to a common
    neighbour, found on a grid. Used to catch an overlap left by a bad solvation draw, which
    would otherwise only show up as a huge starting energy and then NaN."""
    import numpy as _np
    xyz = _np.array(positions.value_in_unit(unit.nanometer))
    keep = set(int(i) for i in lj_atom_indices(topology))
    nbr = {}
    for a, b in topology.bonds():
        nbr.setdefault(a.index, set()).add(b.index)
        nbr.setdefault(b.index, set()).add(a.index)
    cell = max(cutoff_nm, 0.05)
    keys = _np.floor(xyz / cell).astype(int)
    grid = {}
    for i, k in enumerate(map(tuple, keys)):
        if i in keep:
            grid.setdefault(k, []).append(i)
    best, best_pair = float("inf"), None
    offsets = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)]
    for k, idx in grid.items():
        cand = []
        for o in offsets:
            cand.extend(grid.get((k[0] + o[0], k[1] + o[1], k[2] + o[2]), ()))
        if not cand:
            continue
        cand = _np.array(cand)
        for i in idx:
            others = cand[cand != i]
            if others.size == 0:
                continue
            d = _np.linalg.norm(xyz[others] - xyz[i], axis=1)
            order = _np.argsort(d)
            for j_pos in order:
                j = int(others[j_pos])
                if d[j_pos] >= best:
                    break
                ni, nj = nbr.get(i, ()), nbr.get(j, ())
                if j in ni or (set(ni) & set(nj)):
                    continue
                best, best_pair = float(d[j_pos]), (i, j)
                break
    return best, best_pair


def closest_pair_across_boundary(topology, positions, box_vectors, cutoff_nm=0.2):
    """Smallest minimum-image distance between two non-bonded atoms that are near opposite faces
    of the periodic box. closest_nonbonded_pair only sees the unit cell, so a water or ion whose
    periodic image overlaps the solute is invisible to it while PME feels it in full."""
    import numpy as _np
    xyz = _np.array(positions.value_in_unit(unit.nanometer))
    box = _np.array([v.value_in_unit(unit.nanometer) for v in box_vectors])  # rows a, b, c
    inv = _np.linalg.inv(box.T)
    frac = xyz @ inv.T
    frac -= _np.floor(frac)                      # wrap into the cell
    wrapped = frac @ box
    lengths = _np.linalg.norm(box, axis=1)
    shell = _np.zeros(len(xyz), dtype=bool)
    for k in range(3):
        margin = min(0.45, 3.0 * cutoff_nm) / lengths[k]
        shell |= (frac[:, k] < margin) | (frac[:, k] > 1.0 - margin)
    lj = _np.zeros(len(xyz), dtype=bool)
    lj[lj_atom_indices(topology)] = True
    idx = _np.where(shell & lj)[0]
    if idx.size < 2:
        return float("inf"), None
    nbr = {}
    for a_, b_ in topology.bonds():
        nbr.setdefault(a_.index, set()).add(b_.index)
        nbr.setdefault(b_.index, set()).add(a_.index)

    def min_image(d):
        for k in (2, 1, 0):
            d = d - _np.outer(_np.round(d[:, k] / box[k][k]), box[k])
        return d

    best, best_pair = float("inf"), None
    pts = wrapped[idx]
    for start in range(0, idx.size, 256):
        chunk = idx[start:start + 256]
        for n, i in enumerate(chunk):
            d = min_image(pts - wrapped[i])
            dist = _np.linalg.norm(d, axis=1)
            dist[idx == i] = _np.inf
            order = _np.argsort(dist)
            for j_pos in order[:16]:
                j = int(idx[j_pos])
                if dist[j_pos] >= best:
                    break
                ni, nj = nbr.get(int(i), set()), nbr.get(j, set())
                if j in ni or (ni & nj):
                    continue
                # only report a contact that the unit cell itself does not show
                if _np.linalg.norm(xyz[int(i)] - xyz[j]) - dist[j_pos] < 1e-6:
                    continue
                best, best_pair = float(dist[j_pos]), (int(i), j)
                break
    return best, best_pair


def describe_pair(topology, pair):
    if not pair:
        return None
    atoms = list(topology.atoms())
    return [{"atom_index": int(i), "chain": atoms[i].residue.chain.id,
             "residue": atoms[i].residue.name, "resid": atoms[i].residue.id,
             "atom": atoms[i].name} for i in pair]


def largest_forces(sim, n=20):
    """The n atoms with the largest force, as (index, chain, resname, resid, atom, |F|)."""
    st = sim.context.getState(getForces=True)
    f = st.getForces(asNumpy=True).value_in_unit(
        unit.kilojoule_per_mole / unit.nanometer)
    import numpy as _np
    mag = _np.sqrt((f ** 2).sum(axis=1))
    atoms = list(sim.topology.atoms())
    order = _np.argsort(mag)[::-1][:n]
    out = []
    for i in order:
        a = atoms[int(i)]
        out.append({"atom_index": int(i), "chain": a.residue.chain.id,
                    "residue": a.residue.name, "resid": a.residue.id, "atom": a.name,
                    "force_kJ_per_mol_nm": float(mag[int(i)])})
    return out, float(mag.max())


def dump_crash(sim, out, name, stage, exc, log):
    """Leave enough on disk to diagnose a blow-up: coordinates and the worst forces."""
    info = {"stage": stage, "error": repr(exc), "step": int(sim.currentStep)}
    try:
        st = sim.context.getState(getPositions=True, getEnergy=True)
        info["E_pot_kJ_mol"] = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        with open(out("crash.pdb"), "w") as fh:
            app.PDBFile.writeFile(sim.topology, st.getPositions(), fh, keepIds=True)
        info["coordinates"] = "crash.pdb"
    except Exception as e:
        info["positions_error"] = repr(e)
    try:
        worst, fmax = largest_forces(sim)
        info["max_force_kJ_per_mol_nm"] = fmax
        info["largest_forces"] = worst
    except Exception as e:
        info["forces_error"] = repr(e)
    log["crash"] = info
    write_json_atomic(out("crash_report.json"), info)
    write_json_atomic(out("run_log.json"), log)
    print(f"[{name}] {stage} failed: {exc}", flush=True)
    print(f"[{name}] wrote crash_report.json"
          + (" and crash.pdb" if "coordinates" in info else ""), flush=True)
    if info.get("largest_forces"):
        print(f"[{name}] largest force {info['max_force_kJ_per_mol_nm']:.3g} kJ/mol/nm on "
              + fmt_atoms(info["largest_forces"]), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--system", choices=SYSTEMS, help="named input in md/inputs/")
    src.add_argument("--pdb", help="path to a prepared PDB")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--ns", type=float, default=100.0, help="TOTAL unrestrained NPT production length, ns")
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
    ap.add_argument("--resume", action="store_true",
                    help="resume production from outdir checkpoint (exit code 3 if production never started)")
    ap.add_argument("--setup-only", action="store_true", help="build solvated system and exit")
    ap.add_argument("--solvate-attempts", type=int, default=3,
                    help="redraw the water box this many times if it leaves an overlap")
    ap.add_argument("--min-contact-nm", type=float, default=0.12,
                    help="smallest acceptable distance between two non-bonded heavy atoms "
                         "after solvation, in the cell and across the periodic boundary")
    ap.add_argument("--warmup-ps", type=float, default=10.0,
                    help="restrained warm-up before NVT: small timestep, temperature ramp")
    ap.add_argument("--warmup-dt-fs", type=float, default=0.5)
    ap.add_argument("--warmup-t0", type=float, default=50.0, help="warm-up start temperature, K")
    ap.add_argument("--max-force-after-min", type=float, default=1.0e6,
                    help="kJ/mol/nm; above this the minimised structure is refused")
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

    out = lambda fn: os.path.join(args.outdir, fn)
    meta_path = out("production_meta.json")
    done_path = out("DONE")

    log = {"system": name, "input_pdb": os.path.abspath(pdb_path), "args": vars(args),
           "openmm_version": mm.__version__, "host": pyplatform.node(),
           "timestep_fs": dt_fs, "stages": {}}
    t_start = time.time()

    plat, props, avail = pick_platform(args.platform, args.cpu_threads)
    T = args.temperature * unit.kelvin

    # ======================= resume path =======================
    resume_info = None
    if args.resume:
        if os.path.exists(done_path):
            print(f"[{name}] {done_path} exists: production already complete, nothing to do", flush=True)
            return
        meta = None
        if os.path.exists(meta_path):
            meta = json.load(open(meta_path))
        chk_candidates = [out("production.chk"), out("production.chk.prev")]
        state_candidates = [out("production_state.xml"), out("production_state.xml.prev")]
        have_chk = any(os.path.exists(p) for p in chk_candidates + state_candidates)
        if not have_chk or not os.path.exists(out("system.xml")) or not os.path.exists(out("solvated_start.pdb")):
            print(f"[{name}] --resume: no production checkpoint in {args.outdir} "
                  f"(interrupted during setup/equilibration). Restart this system from scratch.",
                  flush=True)
            sys.exit(EXIT_RESTART_FROM_SCRATCH)
        if meta is None:
            # run produced by the pre-checkpoint version: infer production start from equilibration logs
            npt_steps = read_csv_steps(out("npt_restrained_state.csv"))
            if not npt_steps:
                print(f"[{name}] --resume: production_meta.json missing and cannot infer production start",
                      flush=True)
                sys.exit(EXIT_RESTART_FROM_SCRATCH)
            meta = {"production_start_step": npt_steps[-1], "dt_fs": dt_fs,
                    "report_steps": max(1, ps_to_steps(args.report_ps if not args.smoke else 1.0, dt_fs)),
                    "inferred": True}
            print(f"[{name}] production_meta.json missing; inferred production start step "
                  f"{meta['production_start_step']} from npt_restrained_state.csv", flush=True)
        if abs(float(meta["dt_fs"]) - dt_fs) > 1e-9:
            raise SystemExit(f"timestep mismatch: run used {meta['dt_fs']} fs, requested {dt_fs} fs")

        pdb = app.PDBFile(out("solvated_start.pdb"))
        top = pdb.topology
        with open(out("system.xml")) as fh:
            system = mm.XmlSerializer.deserialize(fh.read())
        if system.getNumParticles() != top.getNumAtoms():
            raise SystemExit("system.xml and solvated_start.pdb disagree on atom count")
        integrator = mm.LangevinMiddleIntegrator(T, 1.0 / unit.picosecond, dt_fs * unit.femtosecond)
        integrator.setRandomNumberSeed(args.seed)
        sim = app.Simulation(top, system, integrator, plat, props)
        barostat = [f for f in system.getForces() if isinstance(f, mm.MonteCarloBarostat)][0]

        loaded = None
        errors = []
        for p in chk_candidates + state_candidates:
            if not os.path.exists(p):
                continue
            is_state = "state" in os.path.basename(p)
            if not is_state and not checkpoint_intact(p):
                errors.append(f"{os.path.basename(p)}: sha256 mismatch (corrupt/incomplete checkpoint)")
                continue
            try:
                if is_state:
                    sim.loadState(p)
                else:
                    with open(p, "rb") as fh:
                        sim.loadCheckpoint(fh)
            except Exception as e:  # corrupt file or different GPU/driver
                errors.append(f"{os.path.basename(p)}: {e}")
                continue
            if not finite_state(sim):
                errors.append(f"{os.path.basename(p)}: non-finite energy/positions after load")
                continue
            # cross-check against the state log: a checkpoint torn in its tail can load
            # without error but hold garbage velocities (NaN a few steps later)
            e_csv = csv_energy_at_step(out("production_state.csv"), sim.currentStep)
            if e_csv is not None:
                e_now = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
                if abs(e_now - e_csv) > 0.01 * abs(e_csv) + 100.0:
                    errors.append(f"{os.path.basename(p)}: energy {e_now:.1f} differs from state log {e_csv:.1f} "
                                  f"at step {sim.currentStep} (corrupt checkpoint)")
                    continue
            loaded = ("state" if is_state else "checkpoint", p)
            break
        if loaded is None:
            raise SystemExit(f"[{name}] could not load any checkpoint/state: {errors}")
        if errors:
            print(f"[{name}] note: skipped unloadable files: {errors}", flush=True)
        if loaded[0] == "state":
            print(f"[{name}] WARNING: resumed from portable state {loaded[1]} (checkpoint not loadable, "
                  f"e.g. different GPU type); continuation is statistically valid but not bitwise identical",
                  flush=True)
        start_step = int(meta["production_start_step"])
        report_steps = int(meta["report_steps"])
        cur = sim.currentStep
        done_steps = cur - start_step
        # trim frames written after the checkpoint
        n_keep = expected_frames(cur, start_step, report_steps)
        dropped_x = trim_xtc(out("production.xtc"), n_keep)
        dropped_c = trim_csv(out("production_state.csv"), cur)
        resume_info = {"loaded_from": loaded[1], "loaded_kind": loaded[0], "checkpoint_step": cur,
                       "production_steps_done_at_resume": done_steps,
                       "trimmed_xtc_frames": dropped_x, "trimmed_csv_rows": dropped_c,
                       "platform": plat.getName(), "time": time.strftime("%Y-%m-%d %H:%M:%S")}
        prev_log = None
        if os.path.exists(out("run_log.json")):
            try:
                prev_log = json.load(open(out("run_log.json")))
            except Exception:
                prev_log = None
        if prev_log:
            log = prev_log
        log.setdefault("resumes", []).append(resume_info)
        print(f"[{name}] platform={plat.getName()} atoms={top.getNumAtoms()} dt={dt_fs} fs", flush=True)
        print(f"[{name}] resumed from {loaded[1]}: production {done_steps * dt_fs / 1e6:.4f} ns done "
              f"(trimmed {dropped_x} xtc frames, {dropped_c} csv rows written after the checkpoint)", flush=True)
    else:
        # ======================= fresh setup =======================
        pdb = app.PDBFile(pdb_path)
        ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
        # Modeller.addSolvent draws on the global random state, so the box is seeded here: the
        # setup is then reproducible, and an unlucky draw that buries a water inside the solute
        # can be detected and redrawn instead of reaching NaN in the first picoseconds.
        solvation = []
        modeller = None
        shapes = [args.box_shape] * max(1, args.solvate_attempts)
        if args.box_shape != "cube":
            # A rhombic dodecahedron is cheaper but wraps triclinically; a cube is the fallback
            # when every draw of the requested shape leaves a contact that PME would feel.
            shapes.append("cube")
        for attempt, shape in enumerate(shapes):
            random.seed(args.seed + 1009 * attempt)
            modeller = app.Modeller(pdb.topology, pdb.positions)
            ss_in = [(a.residue.chain.id, a.residue.id, b.residue.chain.id, b.residue.id)
                     for a, b in modeller.topology.bonds() if a.name == "SG" and b.name == "SG"]
            modeller.addHydrogens(ff, pH=7.0)
            n_solute_atoms = modeller.topology.getNumAtoms()
            modeller.addSolvent(ff, model="tip3p", padding=args.padding_nm * unit.nanometer,
                                boxShape=shape, positiveIon="Na+", negativeIon="Cl-",
                                ionicStrength=args.salt_molar * unit.molar, neutralize=True)
            d_min, pair = closest_nonbonded_pair(modeller.topology, modeller.positions)
            d_per, pair_per = closest_pair_across_boundary(
                modeller.topology, modeller.positions,
                modeller.topology.getPeriodicBoxVectors())
            solvation.append({"attempt": attempt, "seed": args.seed + 1009 * attempt,
                              "box_shape": shape, "atoms": modeller.topology.getNumAtoms(),
                              "closest_nonbonded_nm": round(d_min, 4),
                              "closest_pair": describe_pair(modeller.topology, pair),
                              "closest_across_boundary_nm": (None if d_per == float("inf")
                                                             else round(d_per, 4)),
                              "closest_pair_across_boundary": describe_pair(modeller.topology,
                                                                            pair_per)})
            print(f"[{name}] solvation attempt {attempt} ({shape}): "
                  f"{modeller.topology.getNumAtoms()} atoms, closest non-bonded pair "
                  f"{d_min:.3f} nm, closest across the boundary "
                  + ("none" if d_per == float("inf") else f"{d_per:.3f} nm"), flush=True)
            if min(d_min, d_per) >= args.min_contact_nm:
                break
            which = describe_pair(modeller.topology, pair if d_min <= d_per else pair_per)
            print(f"[{name}] that is below --min-contact-nm {args.min_contact_nm} "
                  + ("(inside the cell)" if d_min <= d_per else "(across the periodic boundary)")
                  + ": " + fmt_atoms(which, 2) + "; redrawing", flush=True)
        log["solvation_attempts"] = solvation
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

        with open(out("solvated_start.pdb"), "w") as fh:
            app.PDBFile.writeFile(top, modeller.positions, fh, keepIds=True)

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

        system.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, T, 25))
        barostat = [f for f in system.getForces() if isinstance(f, mm.MonteCarloBarostat)][0]

        integrator = mm.LangevinMiddleIntegrator(T, 1.0 / unit.picosecond, dt_fs * unit.femtosecond)
        integrator.setRandomNumberSeed(args.seed)
        sim = app.Simulation(top, system, integrator, plat, props)
        sim.context.setPositions(modeller.positions)
        sim.context.setVelocitiesToTemperature(T, args.seed)
        device = ""
        try:
            if "DeviceName" in plat.getPropertyNames():
                device = plat.getPropertyValue(sim.context, "DeviceName")
        except Exception:
            device = ""
        log["platform"] = {"requested": args.platform, "used": plat.getName(), "available": avail,
                           "properties": props, "device": device}
        print(f"[{name}] openmm {mm.version.version} platform={plat.getName()}"
              + (f" device={device}" if device else "")
              + f" precision={props.get('Precision', 'default')}", flush=True)
        print(f"[{name}] platform={plat.getName()} atoms={top.getNumAtoms()} charge={q:.3f} "
              f"disulfides={ss_bonds} Ca={len(ca_atoms)} dt={dt_fs} fs", flush=True)

        with open(out("system.xml"), "w") as fh:
            fh.write(mm.XmlSerializer.serialize(system))

        def state_info():
            st = sim.context.getState(getEnergy=True)
            return st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        n_atoms = top.getNumAtoms()
        e_start = state_info()
        worst_start, f_start = largest_forces(sim)
        log["topology"]["E_pot_solvated_kJ_mol"] = e_start
        log["topology"]["E_pot_solvated_per_atom"] = e_start / n_atoms
        log["topology"]["max_force_solvated_kJ_per_mol_nm"] = f_start
        log["topology"]["largest_forces_solvated"] = worst_start[:10]
        print(f"[{name}] solvated: {e_start:.1f} kJ/mol ({e_start / n_atoms:.2f} per atom), "
              f"max force {f_start:.3g} kJ/mol/nm on " + fmt_atoms(worst_start, 3),
              flush=True)
        # written before anything can blow up, so a crash still leaves the setup on disk
        write_json_atomic(out("setup_log.json"), log)
        if args.setup_only:
            print("setup-only: wrote solvated_start.pdb, system.xml and setup_log.json")
            print(f"[{name}] solvated E = {e_start:.1f} kJ/mol ({e_start / n_atoms:.1f} per atom), "
                  f"max force {f_start:.3g} kJ/mol/nm")
            return

        # ---------------- minimization ----------------
        barostat.setFrequency(0)  # no volume moves during minimization
        e_before = e_start
        t0 = time.time()
        sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=0)
        e_after = state_info()
        worst, f_after = largest_forces(sim)
        log["stages"]["minimization"] = {"E_pot_before_kJ_mol": e_before, "E_pot_after_kJ_mol": e_after,
                                         "E_pot_after_per_atom": e_after / n_atoms,
                                         "max_force_before_kJ_per_mol_nm": f_start,
                                         "max_force_after_kJ_per_mol_nm": f_after,
                                         "largest_forces_after": worst[:5],
                                         "wall_s": round(time.time() - t0, 2)}
        write_json_atomic(out("setup_log.json"), log)
        st = sim.context.getState(getPositions=True)
        with open(out("minimized.pdb"), "w") as fh:
            app.PDBFile.writeFile(top, st.getPositions(), fh, keepIds=True)
        print(f"[{name}] minimized: {e_before:.1f} -> {e_after:.1f} kJ/mol "
              f"({e_after / n_atoms:.2f} per atom), max force {f_after:.3g} kJ/mol/nm", flush=True)
        if f_after > args.max_force_after_min:
            write_json_atomic(out("run_log.json"), log)
            print(f"[{name}] worst atoms after minimisation: " + fmt_atoms(worst),
                  flush=True)
            raise SystemExit(
                f"[{name}] minimisation left a force of {f_after:.3g} kJ/mol/nm, above the "
                f"--max-force-after-min limit of {args.max_force_after_min:.3g}. Dynamics would "
                f"reach NaN within a few steps. See setup_log.json and minimized.pdb for the atoms "
                f"involved; the usual causes are an overlap left by solvation or a stretched bond "
                f"in the input structure.")

    report_steps = max(1, ps_to_steps(args.report_ps if not args.smoke else 1.0, dt_fs))

    def run_stage(stage, ps, restrained, barostat_on, traj=True, dt=None, ramp_from=None):
        """One equilibration stage. dt overrides the timestep; ramp_from heats from that
        temperature up to the target over the stage, in ten steps."""
        stage_dt = dt or dt_fs
        integrator.setStepSize(stage_dt * unit.femtosecond)
        restraint_k = args.restraint_k if restrained else 0.0
        sim.context.setParameter("k_rest", restraint_k)
        barostat.setFrequency(25 if barostat_on else 0)
        steps = ps_to_steps(ps, stage_dt)
        stage_report = max(1, ps_to_steps(args.report_ps if not args.smoke else 1.0, stage_dt))
        sim.reporters = []
        prefix = out(stage)
        sim.reporters.append(app.StateDataReporter(
            prefix + "_state.csv", stage_report, step=True, time=True, potentialEnergy=True,
            kineticEnergy=True, temperature=True, volume=True, density=True, speed=True,
            separator=","))
        if traj:
            sim.reporters.append(app.XTCReporter(prefix + ".xtc", stage_report))
        t0 = time.time()
        try:
            if steps > 0 and ramp_from is not None:
                t_lo = ramp_from * unit.kelvin
                integrator.setTemperature(t_lo)
                sim.context.setVelocitiesToTemperature(t_lo, args.seed)
                n_chunks = 10
                for i in range(n_chunks):
                    frac = (i + 1) / n_chunks
                    integrator.setTemperature(
                        (ramp_from + frac * (args.temperature - ramp_from)) * unit.kelvin)
                    chunk = steps // n_chunks if i < n_chunks - 1 else steps - (steps // n_chunks) * (n_chunks - 1)
                    if chunk > 0:
                        sim.step(chunk)
            elif steps > 0:
                sim.step(steps)
        except Exception as exc:
            sim.reporters = []
            integrator.setStepSize(dt_fs * unit.femtosecond)
            integrator.setTemperature(T)
            dump_crash(sim, out, name, stage, exc, log)
            raise
        integrator.setStepSize(dt_fs * unit.femtosecond)
        integrator.setTemperature(T)
        wall = time.time() - t0
        sim.reporters = []
        ns_per_day = (steps * stage_dt / 1e6) / (wall / 86400.0) if wall > 0 and steps > 0 else None
        st = sim.context.getState(getEnergy=True)
        log["stages"][stage] = {"ps": ps, "steps": steps, "timestep_fs": stage_dt,
                                "ramp_from_K": ramp_from, "restrained": restrained,
                                "barostat": barostat_on, "wall_s": round(wall, 2),
                                "ns_per_day": None if ns_per_day is None else round(ns_per_day, 2),
                                "E_pot_end_kJ_mol": st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)}
        print(f"[{name}] {stage}: {ps} ps in {wall:.1f} s"
              + (f" ({ns_per_day:.2f} ns/day)" if ns_per_day else ""), flush=True)
        sim.saveState(prefix + "_final.xml")
        sim.saveCheckpoint(prefix + "_final.chk")

    if not args.resume:
        # Gentle start: a short restrained run at a small timestep with the temperature ramped
        # up from warmup_t0. A minimised solvated box can still hold enough local strain to
        # reach NaN within a few steps at the full timestep and temperature.
        warm_ps = min(args.warmup_ps, 1.0) if args.smoke else args.warmup_ps
        if warm_ps > 0:
            run_stage("warmup", warm_ps, True, False, traj=False,
                      dt=min(args.warmup_dt_fs, dt_fs), ramp_from=args.warmup_t0)
        sim.context.setVelocitiesToTemperature(T, args.seed)
        run_stage("nvt_restrained", nvt_ps, True, False)
        run_stage("npt_restrained", npt_eq_ps, True, True)
        # remove stale production outputs from an earlier attempt in this folder
        for fn in ("production.xtc", "production_state.csv", "production.chk", "production.chk.prev",
                   "production_state.xml", "production_state.xml.prev", "DONE",
                   "production.chk.sha256", "production.chk.prev.sha256", "production_meta.json"):
            if os.path.exists(out(fn)):
                os.remove(out(fn))

    # ---------------- production with checkpointing ----------------
    sim.context.setParameter("k_rest", 0.0)
    barostat.setFrequency(25)
    target_steps = ps_to_steps(prod_ps, dt_fs)
    chk_steps = max(1, ps_to_steps(args.checkpoint_ps, dt_fs))
    prefix = out("production")
    chk_path = prefix + ".chk"
    state_path = prefix + "_state.xml"

    if args.resume:
        start_step = int(meta["production_start_step"])
        report_steps = int(meta["report_steps"])
        append = os.path.exists(prefix + ".xtc")
    else:
        start_step = sim.currentStep
        append = False
        write_json_atomic(meta_path, {"production_start_step": start_step, "dt_fs": dt_fs,
                                      "report_steps": report_steps, "target_steps": target_steps,
                                      "checkpoint_steps": chk_steps, "system": name,
                                      "openmm_version": mm.__version__})
        # checkpoint at the very beginning of production, so an early crash can resume
        save_checkpoint_atomic(sim, chk_path, state_path)

    if append and not os.path.exists(prefix + ".xtc"):
        append = False
    reporters = [AtomicCheckpointReporter(chk_path, chk_steps, state_file=state_path)]
    csv_append = append and os.path.exists(prefix + "_state.csv")
    reporters.insert(0, app.StateDataReporter(prefix + "_state.csv", report_steps, step=True, time=True,
                                              potentialEnergy=True, kineticEnergy=True, temperature=True,
                                              volume=True, density=True, speed=True, separator=",",
                                              append=csv_append))
    if append or not os.path.exists(prefix + ".xtc"):
        reporters.insert(1, app.XTCReporter(prefix + ".xtc", report_steps, append=append))
    else:
        reporters.insert(1, app.XTCReporter(prefix + ".xtc", report_steps, append=False))
    sim.reporters = reporters

    # save a checkpoint on SIGTERM (e.g. Colab/scheduler preemption) before exiting
    def _on_term(signum, frame):
        try:
            sim.reporters = []
            save_checkpoint_atomic(sim, chk_path, state_path)
            print(f"[{name}] signal {signum}: checkpoint saved at step {sim.currentStep}", flush=True)
        finally:
            os._exit(128 + signum)
    for s in (signal.SIGTERM,):
        try:
            signal.signal(s, _on_term)
        except Exception:
            pass

    done_steps = sim.currentStep - start_step
    remaining = target_steps - done_steps
    if remaining < 0:
        remaining = 0
    t0 = time.time()
    left = remaining
    while left > 0:
        chunk = min(chk_steps, left)
        try:
            sim.step(chunk)
        except Exception as exc:
            sim.reporters = []
            dump_crash(sim, out, name, "production", exc, log)
            raise
        left -= chunk
        el = time.time() - t0
        cur_done = sim.currentStep - start_step
        spd = ((remaining - left) * dt_fs / 1e6) / (el / 86400.0) if el > 0 else 0.0
        eta_h = (left * dt_fs / 1e6) / spd * 24.0 if spd > 0 else float("nan")
        print(f"[{name}] progress: {cur_done * dt_fs / 1e6:.3f}/{target_steps * dt_fs / 1e6:.3f} ns "
              f"({spd:.1f} ns/day this session, ETA {eta_h:.2f} h)", flush=True)
    wall = time.time() - t0
    sim.reporters = []
    ns_per_day = (remaining * dt_fs / 1e6) / (wall / 86400.0) if wall > 0 and remaining > 0 else None
    prod_entry = {"ps": prod_ps, "steps": target_steps, "restrained": False, "barostat": True,
                  "wall_s": round(wall, 2),
                  "ns_per_day": None if ns_per_day is None else round(ns_per_day, 2)}
    if args.resume:
        prod_entry["resumed"] = True
        prod_entry["steps_this_session"] = remaining
        log.setdefault("stages", {})
        prev = log["stages"].get("production")
        if prev:
            log.setdefault("production_sessions", []).append(prev)
        log["stages"]["production"] = prod_entry
    else:
        log["stages"]["production"] = prod_entry
    print(f"[{name}] production: {remaining * dt_fs / 1e3:.1f} ps this session in {wall:.1f} s"
          + (f" ({ns_per_day:.2f} ns/day)" if ns_per_day else ""), flush=True)
    sim.saveState(prefix + "_final.xml")
    sim.saveCheckpoint(prefix + "_final.chk")
    st = sim.context.getState(getPositions=True)
    with open(prefix + "_final.pdb", "w") as fh:
        app.PDBFile.writeFile(top, st.getPositions(), fh, keepIds=True)

    log["total_wall_s"] = round(time.time() - t_start, 2)
    write_json_atomic(out("run_log.json"), log)
    final_done = sim.currentStep - start_step
    if final_done >= target_steps:
        write_json_atomic(done_path, {"system": name, "production_ns": final_done * dt_fs / 1e6,
                                      "target_ns": target_steps * dt_fs / 1e6,
                                      "finished": time.strftime("%Y-%m-%d %H:%M:%S")})
    print(f"[{name}] done, total wall {log['total_wall_s']} s", flush=True)


if __name__ == "__main__":
    main()
