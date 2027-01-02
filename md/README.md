# Conjecture #170 — apo-socket molecular dynamics (OpenMM)

Pipeline for the MD test recommended by Artur (UCSF): **does the empty strand-1 socket stay open, and does Ca²⁺ stabilise it?** Four apo systems (P2 and P3 sockets, each ± Ca²⁺) plus two holo controls with the tag bound (`NAT_P3_WT25_pCa`, `XS2`).

Everything below was built and smoke-tested on 2026-12-28. **No production MD has been run.** The smoke tests are 12 ps per system and only show that the pipeline runs without errors. They say nothing about stability.

## Files

| Path | Purpose |
|---|---|
| `prepare_inputs.py` | Extracts the 6 starting PDBs from `folds_2026_12_28_10_42.zip` (needs `gemmi`) |
| `inputs/*.pdb` | Starting structures, heavy atoms only, with SSBOND records |
| `inputs/extraction_report.json` | Provenance: source zip sha256, per-sample ranking scores, atom counts, disulfides, output sha256 |
| `run_openmm_md.py` | Minimisation → restrained warm-up → restrained NVT → restrained NPT → unrestrained NPT production |
| `analyze_md.py` | Trajectory metrics (RMSD/RMSF, cleft, Ca²⁺ ligands, disulphide, holo H-bonds, W20 burial) |
| `smoke/*.pdb|xtc|json|csv` | Smoke-test outputs (4 systems) |
| `requirements.txt` | Python dependencies |
| `colab_openmm_100ns.ipynb` | Google Colab notebook: 100 ns on a Colab GPU for the six systems, with Drive backup, resume and analysis |

## Starting structures

Source: best `ranking_score` sample of each AF3 Day-1 job. For `NAT_P3_WT25_pCa`, model_0 scores 0.96 and the others 0.95 or 0.94. For `XS2`, all five samples are reported as 0.96, and model_0 has the highest ipTM (0.92 vs 0.91), so model_0 was used for both.

The apo structures are the holo complexes with the tag (chain B) deleted. The ±Ca versions therefore start from identical socket coordinates and differ only by the Ca²⁺ ion. The AF3 mmCIFs contain no `struct_conn` records, so the C1–C33 disulphide is detected from the SG–SG distance (< 2.5 Å) and written as an `SSBOND` record. The dummy gemmi `CRYST1` (1 Å cell) is ignored because the solvent box is built from padding.

| File | Source | Chains | Residues | Heavy atoms | Ca²⁺ | C1–C33 SG–SG |
|---|---|---|---|---|---|---|
| `p2_apo_pCa.pdb` | XS2 model_0 | A + C | A 1–202 | 1559 | yes | 2.04 Å |
| `p2_apo_mCa.pdb` | XS2 model_0 | A | A 1–202 | 1558 | no | 2.04 Å |
| `p3_apo_pCa.pdb` | NAT_P3_WT25_pCa model_0 | A + C | A 1–171 | 1310 | yes | no Cys |
| `p3_apo_mCa.pdb` | NAT_P3_WT25_pCa model_0 | A | A 1–171 | 1309 | no | no Cys |
| `p3_holo_pCa.pdb` | NAT_P3_WT25_pCa model_0 | A + B + C | A 1–171, B 1–25 | 1494 | yes | no Cys |
| `xs2_holo_pCa.pdb` | XS2 model_0 | A + B + C | A 1–202, B 1–20 | 1713 | yes | 2.04 Å |

Chain C is the Ca²⁺ ion. P2 chain A also has a free Cys198, which stays protonated (SG–HG present). OpenMM reads the SSBOND indirectly: PDBFile calls `createDisulfideBonds`, which bonds SG atoms of Cys residues that have no HG and are close together. The bonded cysteines get CYX parameters: SG charge −0.1081, and −0.0984 for the N-terminal Cys1. Cys198 keeps CYS parameters (SG −0.3119, HG present).

## Protocol

- Force field: `amber14-all.xml` (ff14SB) + `amber14/tip3pfb.xml` (TIP3P-FB water; Ca²⁺, Na⁺, Cl⁻ parameters).
- Hydrogens added with Modeller at pH 7.0.
- Solvent: `addSolvent` with 1.0 nm padding and a rhombic dodecahedron. The system is neutralised, then NaCl is added to 0.15 M. The final charge is 0.000 e in every system checked. The draw is seeded, and the solvated box is checked twice: the closest non-bonded heavy-atom pair inside the cell, and the closest one across the periodic boundary under the minimum-image convention, which the cell alone does not show but which PME feels in full. Below `--min-contact-nm` (default 0.12 nm) the box is redrawn, up to `--solvate-attempts` times (default 3), and then once more as a cube, which avoids triclinic wrapping altogether. Hydrogens are left out of this check on purpose: a freshly tiled water box holds hydrogen contacts down to about 0.135 nm that cost almost nothing, because TIP3P hydrogens carry no Lennard-Jones radius, while a box that runs has its closest heavy-atom pair at about 0.23 nm in the cell and 0.18 nm across the boundary.
- Nonbonded: PME, 1.0 nm cutoff, HBonds constraints, rigid water.
- Integrator: LangevinMiddle, 300 K, friction 1/ps, 2 fs timestep. With `--hmr`, hydrogen mass is 3 amu and the timestep is 4 fs.
- Barostat: MonteCarloBarostat, 1 bar, 300 K, every 25 steps. It is switched off during minimisation and NVT.
- Restraints: harmonic positional restraints, 500 kJ/mol/nm², on all solute heavy atoms (protein + Ca²⁺), applied during NVT and NPT equilibration and released for production.
- Stages:
  1. Minimisation, tolerance 10 kJ/mol/nm. The largest force afterwards is logged, and a structure above `--max-force-after-min` (default 10⁶ kJ/mol/nm) is refused with the offending atoms named, rather than being carried into dynamics that would reach NaN.
  2. Warm-up, 10 ps, restrained, 0.5 fs timestep, temperature ramped from 50 K to 300 K in ten steps (`--warmup-ps 0` skips it).
  3. NVT, 100 ps, restrained.
  4. NPT, 200 ps, restrained.
  5. NPT production, `--ns` (default 100), unrestrained.
- Output: XTC every 10 ps, a state CSV, checkpoints every 1 ns (`production.chk`), `run_log.json` with the platform, topology checks, energies and ns/day per stage. `--resume` continues production from the checkpoint.
- Platform: `--platform auto` picks CUDA, then OpenCL, then CPU. CUDA/OpenCL use mixed precision.
- Seed: 170, for velocities and for water and ion placement, so a rerun with the same inputs and flags builds the same box.
- The solvated energy, the largest force and the atoms carrying it are printed and logged before minimisation, so a system that starts far from a sane energy names its own cause. A healthy box here is about -6 kJ/mol per atom with a largest force of 10⁵ kJ/mol/nm on a water oxygen, falling to -19 kJ/mol per atom and 3·10³ kJ/mol/nm after minimisation.
- If a stage raises (`Particle coordinate is NaN` and the like), the run writes `crash_report.json` with the stage, step, energy and the twenty largest forces, and `crash.pdb` with the coordinates at that moment, so the cause can be found from the files alone. `setup_log.json` is written before minimisation and again after it, so it survives a crash.

## Analysis metrics (`analyze_md.py`)

Frames are first made whole across periodic boundaries (`image_molecules`, anchored on chain A). The reference is `minimized.pdb`.

- **Socket backbone RMSD** (N, CA, C, O of chain A) after superposition on the socket backbone, plus **per-residue socket CA RMSF**.
- **Empty cleft / strand-1 slot width**: CA–CA distances between the two socket elements that flank the slot where the tag strand binds.
  - P2 socket: N-terminal strand vs C-terminal strand. Pairs are T2–D184, V3–D184, R5–F186 and W6–F186, and `cleft_slot_width_A` is their mean. The Ca-loop distances G30–D184 and C33–D184 are also reported.
  - P3 socket: the strand A:19–24 (which pairs with the tag tail S21–S24) vs the C-terminal strand A:163–165. Pairs are V19–F163, D21–F163, S23–S165 and P24–S165. The Ca-loop distances T2–D161 and F5–D161 are also reported.
  - These pairs were chosen from the AF3 holo models, where the tag H-bonds to these residues. They are geometric definitions, not validated order parameters.
- **Ca²⁺ coordination**:
  - Distance from Ca²⁺ to each named ligand. P2 socket: A30:O, A33:O, A184:OD1/OD2. P3 socket: A2:O, A5:O, A161:OD1/OD2. XS2 tag: B18:O (pos 5), B20:OE1/OE2 (pos 7). P3 tag: B11:O (pos 5), B13:OE1/OE2 (pos 7).
  - Number of protein oxygens within 3.0 and 3.2 Å.
  - Occupancy of every protein oxygen within 3.0 Å, which shows ligand exchange or recruitment (e.g. D162, D185).
  - Number of water oxygens within 3.0 Å.
  - Ca²⁺ displacement from its reference position after socket alignment.
- **Disulphide** SG–SG distance for C1–C33 (P2 socket).
- **Holo only**:
  - Tag backbone RMSD after superposition on the socket.
  - Inter-chain backbone H-bonds (Baker–Hubbard: H···A < 2.5 Å, angle > 120°).
  - How many of the reference inter-chain backbone N···O pairs (< 3.5 Å in the reference) are still present.
  - Tag W20 burial (P3 tag): heavy-atom contacts with the socket < 4.5 Å (atom pairs, not residue contacts), W20 SASA, minimum distance to the socket, and W20 side-chain RMSD.

## Smoke tests (box CPU, 2026-12-28)

Hardware: no GPU (`nvidia-smi` not present). 8× Intel Xeon CPU, 15 GB RAM. OpenMM 8.6.1 with the CPU and Reference platforms only, mdtraj 1.11.2, gemmi 0.7.5, Python 3.12. Installed with `uv` into `/workspace/md170/.venv`.

Smoke protocol (`--smoke`): minimisation, 2 ps restrained NVT, 5 ps restrained NPT, 5 ps unrestrained NPT, 2 fs timestep, 8 CPU threads. All four runs finished with no force-field, topology, Ca²⁺ or disulphide errors.

| System | Atoms (solvated) | Waters | Na⁺/Cl⁻ | Minimisation E (kJ/mol) | Production speed | Total wall |
|---|---|---|---|---|---|---|
| `p3_apo_pCa` | 23,974 | 7,134 | 25/19 | −137,690 → −452,708 | 7.75 ns/day | 215.7 s |
| `p3_holo_pCa` | 21,294 | 6,126 | 26/17 | −124,228 → −396,495 | 8.04 ns/day | 211.5 s |
| `p2_apo_pCa` | 23,503 | 6,826 | 38/19 | −144,959 → −447,599 | 7.82 ns/day | 228.3 s |
| `p2_apo_mCa` | 23,801 | 6,925 | 40/19 | −135,827 → −452,792 | 7.67 ns/day | 241.6 s |

The C1–C33 disulphide stayed bonded in the P2 runs: SG–SG mean 2.056 Å (range 2.004–2.118) in `p2_apo_pCa` and mean 2.024 Å (1.994–2.063) in `p2_apo_mCa` over the 5 ps production.

Observations from the smoke runs. These come from 5 ps after minimisation and are **not** stability results:

- **`p3_apo_pCa`: Ca²⁺ changes its coordination already during minimisation.** In the AF3 input the ligands are A2:O 2.35, A5:O 2.35, A161:OD1 2.60 and A161:OD2 2.56 Å. After minimisation, A5:O is at 4.16 Å, and Ca²⁺ is instead coordinated by A2:O 2.41, A2:OG1 2.58, A161:OD1/OD2 2.42/2.42, A162:OD1 2.31 Å and one water (2.43 Å). Over the 5 ps production, A5:O stays away (mean 4.49 Å). A2:O, A2:OG1, A161:OD1, A161:OD2 and A162:OD1 are within 3.0 Å in every frame, with on average 2.2 waters.
- **`p2_apo_pCa`:** the socket ligands stay (A30:O, A33:O, A184:OD1/OD2), and the neighbouring A185:OD1/OD2 also coordinate (6 protein O within 3.0 Å in every frame, plus on average 1.8 waters).
- **`p3_holo_pCa`:** the full bridge is kept. A2:O, A5:O, A161:OD1/OD2, B11:O and B13:OE2 are within 3.0 Å in every frame, and A2:OG1 is as well (7 protein O, 0 waters). Inter-chain backbone H-bonds: 10 at the first production frame, mean 8.8 (range 8–10). All 10 reference N···O pairs are present at the start (mean 9.8).
- Density was still rising at the end of these short runs (about 1.03–1.05 g/mL), so the box had not fully equilibrated.

The apo P3 Ca²⁺ rearrangement should be checked in the production runs. If it persists, the empty P3 socket does not hold the AF3 Ca²⁺ geometry on its own, and the tag may be needed to complete the site. It could also be a minimisation or force-field effect. 5 ps cannot tell these apart.

## Run in Google Colab

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/his-slowlife/thale-jellyroll-conjecture-170/blob/main/md/colab_openmm_100ns.ipynb)

Direct link: <https://colab.research.google.com/github/his-slowlife/thale-jellyroll-conjecture-170/blob/main/md/colab_openmm_100ns.ipynb>

1. Open the link, choose **Runtime → Change runtime type → GPU**, then **Runtime → Run all**.
2. The notebook mounts Google Drive (results go to `MyDrive/thale_c170_md/`), installs OpenMM with its CUDA plugin (`openmm[cuda13]`, falling back to `openmm[cuda12]`) and checks that the CUDA platform loads, then clones this repository and checks the six input PDBs.
3. The form fields in the configuration cell set which systems to run (`all`, `apo_first`, or a comma-separated list), the production length (default 100 ns), the platform, checkpoint and report intervals, optional HMR (4 fs), and how often the run folder is copied to Drive.
4. The systems run one after another. Each run folder is copied to Drive every few minutes and at the end of each system. When the runs finish, the notebook writes `analysis/summary_metrics.tsv` and `analysis/md_diagnostics.png`, and can zip the summaries, figures and logs (trajectories and checkpoints are left out of the zip).

**Checkpoints and resume.** `run_openmm_md.py` writes `production.chk` atomically every `--checkpoint-ps` (default 1000 ps = 1 ns) and keeps the previous checkpoint as `production.chk.prev`, each with a `.sha256` sidecar, plus a portable `production_state.xml`. `production_meta.json` records where production started, and `DONE` is written when production reaches its target length. On SIGTERM the runner saves a checkpoint before exiting.

If a Colab session disconnects, reconnect to a GPU runtime and choose **Runtime → Run all** again. The notebook restores each run folder from Drive. Systems with `DONE` are skipped, and interrupted systems continue with `--resume` from their last valid checkpoint (falling back to `production.chk.prev` or `production_state.xml` if the newest checkpoint is damaged). Frames written after that checkpoint are trimmed from `production.xtc` and `production_state.csv`. `--ns` is always the total production length. A system interrupted during equilibration has no production checkpoint and starts again from the beginning. On the command line the same resume is:

```bash
python run_openmm_md.py --system p3_apo_pCa --outdir runs/p3_apo_pCa --ns 100 --resume
```

## Running on a GPU machine (Colab / RunPod / Vast.ai)

```bash
git clone https://github.com/his-slowlife/thale-jellyroll-conjecture-170.git
cd thale-jellyroll-conjecture-170/md
pip install -r requirements.txt          # or: conda install -c conda-forge openmm mdtraj gemmi
python -c "import openmm as mm; print([mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())])"

# optional smoke test on the GPU first (about 12 ps)
python run_openmm_md.py --system p3_apo_pCa --outdir smoke_gpu/p3_apo_pCa --smoke

# production: 100 ns each, all six systems
for s in p2_apo_pCa p2_apo_mCa p3_apo_pCa p3_apo_mCa p3_holo_pCa xs2_holo_pCa; do
  python run_openmm_md.py --system $s --outdir runs/$s --ns 100 --platform auto
done
python analyze_md.py runs/*
```

With HMR, add `--hmr` (4 fs). Resume an interrupted run with `--resume` (see "Run in Google Colab" above).

Wall-time estimates:

- **This box (CPU, measured):** 7.67–8.04 ns/day in production. 100 ns would take about 12.4–13.0 days per system, or about 75–78 days for 6 systems run one after another. Equilibration adds 0.3 ns per system. This machine is not practical for production.
- **GPU:** not measured, because the box has no GPU. Run the GPU smoke test above and read `ns_per_day` for the production stage in `run_log.json`. Hours per system ≈ (100.3 ns / ns_per_day) × 24, including equilibration. Multiply by 6 for all systems on one GPU.

## Reproducing the inputs

```bash
python prepare_inputs.py --zip /workspace/conjecture170/folds_2026_12_28_10_42.zip --outdir inputs
```

## Repository note

The repo `.gitignore` excludes `/md/` and `*.pdb`. Committing this folder needs `git add -f md/...`. Nothing was committed or pushed.
