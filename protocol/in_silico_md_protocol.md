# Pre-Registered In Silico & Molecular Dynamics Protocol — Claude Conjectures #170

**Hypothesis:** A naturally split bacterial jelly-roll domain ("socket") missing its first β-strand binds exported proteins carrying a C-terminal `IFxDGFE`-type motif ("tag") via intermolecular β-strand complementation, potentially coordinated by a structural Ca²⁺ ion analogous to intact jelly-roll domains `3ZYP` and `8Q2A`.

**Project status:** This is a **non-profit, open-science research project**. Non-commercial license restrictions therefore do not limit tool choice, and the protocol uses the best available predictors, including **AlphaFold 3** (local weights or AlphaFold Server) as a first-class primary co-folding engine. License terms are still recorded factually in Section 7.

**Construct manifest:** All 45 verified protein and peptide sequences, residue boundaries, Trp statuses, and source SHA-256 hashes are generated reproducibly by [`scripts/step3_select_constructs.py`](../scripts/step3_select_constructs.py) and stored in [`protocol/constructs.fasta`](constructs.fasta), [`protocol/constructs.json`](constructs.json), and [`protocol/constructs_summary.md`](constructs_summary.md).

---

## 1. Executive Summary & Inverted Experimental Logic

Standard computational triage of a protein–peptide interaction begins with multimer co-folding and only later runs molecular dynamics (MD). For Conjecture #170, we **deliberately invert this order** and make **apo-socket MD the mandatory Stop-Gate 1** prior to interpreting any tag co-folding results:

1. **Coevolution hallucination risk (UCSF structural-biology review):** Structure predictors (AlphaFold2/3, ESMFold2, Boltz, Chai-1) trained on homologous intact jelly-roll folds can use evolutionary couplings to "hallucinate" a rigid, open cleft where the first β-strand is missing without dropping pLDDT/pTM scores. In physical solvent, however, an uncomplemented jelly-roll edge strand may immediately collapse inward, slide out of register, or be self-plugged by the socket's own N-terminal leader.
2. **Known co-folding false-positive rate:** The Conjecture #170 report documents that ESMFold2 docks cross-genus long tags into sockets 33/33 times and tolerates most single-point mutations. High co-folding confidence in isolation is therefore **non-diagnostic**; specificity must be established by pre-registered margins over scrambled, reversed, Trp-mismatched, and point-mutant controls, with cross-predictor agreement that includes AlphaFold 3 plus at least one of Boltz-2 or Chai-1.
3. **Proteomics context (Step 2, `PXD021036`):** In *Wenzhouxiangella* sp. AB-CW3, the socket (`WP_190974567.1`, 1,110 PSM) and its most abundant tagged cargo (`WP_190975311.1`, 1,413 PSM) are co-expressed with the C-terminal `IFHDAFEADQ` tag preserved intact (39 PSM, `q <= 0.05`), while the co-occurring exosortase H (`xrtH`) is explained by the socket's adjacent `IPTL-CTERM` operon partner (`WP_190974566.1`, 247 PSM). Thus sorting/cleavage is weakened as a confound, leaving **biophysical fold stability and binding specificity** as the decisive open questions.

All thresholds below are **pre-registered before running simulations**. Thresholds and controls will not be adjusted post hoc.

---

## 2. Verified Model Systems & Pre-Simulation Structural Verification

### 2.1 Four Socket Systems + Two Experimental Whole-Domain Controls
- **Whole-domain positive MD controls (experimental X-ray):**
  - `CTRL_3ZYP_A` (*Hypocrea jecorina* Cip1, PDB `3ZYP` chain A, 1.50 Å, 217 aa): experimental Ca²⁺ ligands (<3.0 Å) verified from PDB: `D5:O` (2.36 Å), `E7:OE2` (2.42 Å) on strand 1; `S37:OG/O` (2.40/2.43 Å), `N40:O` (2.38 Å) on loop; `D206:OD1/OD2` (2.50/2.52 Å) on C-terminal strand.
  - `CTRL_8Q2A_A` (*Teredinibacter turnerae* TtX122B, PDB `8Q2A` chain A, 2.20 Å, 234 aa): experimental Ca²⁺ ligands (<3.0 Å): `D9:O` (2.40 Å), `E11:OE2` (2.29 Å) on strand 1; `S52:O/OG` (2.28/2.40 Å), `Q55:O` (2.21 Å) on loop; `D224:OD1/OD2` (2.38/2.44 Å) on C-terminal strand.
- **AFDB open-slot benchmark:** `BENCH_A0A357KMR9_JR` (`A0A357KMR9`, res `24..234`, 211 aa). Verified by DSSP as having an open strand-1 cleft, a `C24–C52` disulfide (2.02 Å), and pocket `W29` 5.5 Å from C-terminal edge-strand `F219`.
- **Pair 1 (*Ahniella affigens* `GCF_003015185.1`, short tag + Trp+ socket):**
  - Socket: `P1_SOCK_WP146151713_JR` (`WP_146151713.1`, res `26..226`, 201 aa; SignalP `1..25` cleaved via UniProt `A0A2P1PMF9` +10-aa offset; C-terminal Type I dockerin tandem repeats `227..288` excluded; retains `C26–C56` disulfide and pocket `W31`; C-terminal Ca²⁺-anchor candidate `D211`). N-cap deletion control: `P1_SOCK_WP146151713_NTRIM` (`36..226`).
  - Native tag: `P1_TAG_WP106889764_WT20` (`WP_106889764.1`, res `660..679`, `AQGSGTILDDDNRIFIDGFE`, strict `IF.DGFE` with 0 trailing residues, UniProt SignalP `1..21`, non-TM, non-PEP-CTERM).
- **Pair 2 (*Wenzhouxiangella* sp. AB-CW3 `GCF_014725735.1` / `PXD021036`, proteomics-backed short tag + Trp+ socket):**
  - Socket: `P2_SOCK_WP190974567_JR_MAT` (`WP_190974567.1`, res `29..234`, 206 aa, retains 4-aa native leader `ALPT` before `C33–C64` / `W38`; C-terminal dockerin repeats `235..303` excluded) and `P2_SOCK_WP190974567_JR_NTRIM` (`33..234`, 202 aa). C-terminal Ca²⁺-anchor candidates: `D216/D217`.
  - Native tag: `P2_TAG_WP190975311_MS36` (exact 36-aa MS-detected C-terminal peptide `1051..1086`, 39 PSM in `PXD021036`) and `P2_TAG_WP190975311_WT20` (`1067..1086`, `MPVQLNVAPDIFHDAFEADQ`).
- **Pair 3 (*Thermoanaerobaculia* / GTDB *Multivoradales* `GCA_028066595.1`, long Trp+ tag + Trp-minus socket):**
  - Socket: `P3_SOCK_MDA8020971_MAT` (`MDA8020971.1`, res `21..201`, 181 aa; lacks N-terminal `CxxxxWT` motif; retains 10-aa native leader `VSLDVIGAAA` for N-terminal competition test; no C-terminal dockerin) and `P3_SOCK_MDA8020971_NTRIM` (`31..201`, 171 aa). C-terminal Ca²⁺-anchor candidates: `D191/D192`.
  - Native long Trp+ tags: `P3_TAG_MDA8020158_WT25` (`MDA8020158.1`, `484..508`, `LVPNDSIFSDGFESGNTSAWSSTSP`, conserved `W503` at +7 after `FE`) and backup `P3_TAG_MDA8020153_WT25` (`MDA8020153.1`, `393..417`).

### 2.2 Pre-MD Structural Alignment Check (Ca²⁺ Loop Ligands)
Sequence alignment unambiguously identifies the C-terminal edge-strand acidic anchor (`D211` in Pair 1; `D216/D217` in Pair 2; `D191/D192` in Pair 3) and the tag's `D`/`E` ligands (homologous to `3ZYP` `D5/E7` and `8Q2A` `D9/E11`). However, because sequence identity in the `3ZYP` `S37/N40` (`8Q2A` `S52/Q55`) loop is ~20–25% with indels, **exact residue indices of the socket loop Ca²⁺ ligands MUST be finalized by 3D structural superposition** of each predicted socket onto `3ZYP` and `8Q2A` (TM-align / Foldseek / PyMOL `cealign`) before finalizing Ca²⁺ placement or loop-mutant MD. No loop mutation is pre-assigned without 3D verification.

---

## 3. Stop-Gate 1 — Apo-Socket MD Stability (±Ca²⁺ & N-Terminal Self-Plugging)

**Mandatory first gate.** Execute before interpreting any co-folding complex.

### 3.1 Systems & Conditions
Run 4 sockets (`BENCH_A0A357KMR9_JR`, `P1_SOCK_WP146151713_JR` + `NTRIM`, `P2_SOCK_WP190974567_JR_MAT` + `NTRIM`, `P3_SOCK_MDA8020971_MAT` + `NTRIM`) plus 2 whole-domain positive controls (`CTRL_3ZYP_A`, `CTRL_8Q2A_A`).
For each socket construct, simulate **two ion conditions**:
- **Condition A (+Ca²⁺):** Single structural Ca²⁺ placed at the superposed `3ZYP`/`8Q2A` coordination site (with conserved `C–C` disulfide bonds explicitly patched for `A0A357KMR9`, Pair 1, and Pair 2).
- **Condition B (−Ca²⁺):** Apo protein without structural Ca²⁺ (tests whether Ca²⁺ is required to hold the cleft open or only arrives with the tag).

### 3.2 Simulation Protocol (Reproducible Standard)
- **Engines:** GROMACS (≥2024, LGPL-2.1) or OpenMM (≥8.1, MIT/LGPL).
- **Force field & Ca²⁺ sensitivity check:** Primary production in **AMBER ff19SB + OPC water** with **Li–Merz 12-6-4 or 12-6 HFE/IOD Ca²⁺ parameters** (or **CHARMM36m + TIP3P + NBFIX** for Ca²⁺–carboxylate interactions). *Mandatory caveat:* Standard additive Ca²⁺ parameters overestimate carboxylate binding affinity; therefore, key +Ca²⁺ trajectories that pass Stop-Gate 1 should be cross-checked with a second Ca²⁺ parameter set (e.g., ECCR / scaled-charge Ca²⁺ or CHARMM36m NBFIX) to rule out force-field over-stabilization.
- **Box & ions:** Dodecahedral or cubic box, ≥1.2 nm padding, 150 mM NaCl + neutralizing counterions.
- **Equilibration:** Steepest-descent energy minimization (<1,000 kJ·mol⁻¹·nm⁻¹), 100 ps NVT (300 K, V-rescale), 500 ps NPT (1 bar, C-rescale/Parrinello–Rahman) with heavy-atom positional restraints (1,000 kJ·mol⁻¹·nm⁻²), followed by 5 ns unrestrained relaxation.
- **Production:** **3–5 independent replicas × 300–500 ns** each (≥1.0 µs aggregate per condition), 2 fs timestep (LINCS/SHAKE on H-bonds), PME electrostatics (1.0 nm cutoff), frames saved every 100 ps.

### 3.3 Pre-Registered Metrics & Stop-Gate 1 Decision Criteria
Computed over the final 200 ns of each replica (discarding equilibration):
1. **Core β-sheet Cα RMSD** (excluding flexible loops and N-terminal leaders) relative to initial fold and compared against `CTRL_3ZYP_A` / `CTRL_8Q2A_A` (expected benchmark: ≤1.5–2.0 Å).
2. **Edge-strand cleft width ($d_{\text{cleft}}$):** Mean Cα–Cα distance across the missing strand-1 slot (between the two flanking edge strands of the jelly-roll sheets) relative to the initial open-slot geometry ($\Delta d_{\text{cleft}}$).
3. **Cleft solvent-accessible surface area (SASA)** of the hydrophobic cleft-lining residues.
4. **Native β-sheet backbone H-bond retention** (DSSP β-sheet residue fraction relative to $t=0$).
5. **N-terminal self-plugging occupancy:** Fraction of frames in which ≥2 backbone H-bonds form between the socket's own N-terminal leader (`MAT` constructs) and either flanking edge strand of the missing-strand slot.
6. **Structural Ca²⁺ retention (+Ca²⁺ runs):** Fraction of frames with Ca²⁺ within 3.0 Å of at least two verified socket oxygen ligands.

| Outcome | Pre-Registered Criteria | Action |
|---|---|---|
| **GO (Stable open apo-socket)** | In ≥2 of the 4 sockets (in +Ca²⁺ and/or −Ca²⁺): core β-sheet RMSD ≤ 2.5 Å, native β-sheet fraction ≥ 80%, cleft stays open ($|\Delta d_{\text{cleft}}| \le 2.0$ Å, cleft SASA ≥ 70% of $t=0$), and N-terminal self-plugging occupancy < 20% in ≥3/5 replicas. | Proceed immediately to **Stop-Gate 2** (post-translational capture mechanism is biophysically plausible). |
| **CONDITIONAL-GO (Reversible collapse or self-plugging)** | Core fold remains intact (RMSD ≤ 3.5 Å, β-sheet ≥ 70%), **but** the cleft transiently narrows ($\Delta d_{\text{cleft}}$ −2.0 to −4.0 Å) or the native N-terminal leader occupies the slot (20–80% occupancy) reversibly across replicas. | **Do NOT claim a rigid pre-formed SpyCatcher-like socket.** Proceed to Stop-Gate 2 **only** under an explicit induced-fit / strand-displacement / co-translational hypothesis, requiring native tags to outcompete the full-length `MAT` N-terminus in Stop-Gate 2 and remain bound in Stop-Gate 3. |
| **NO-GO (Irreversible fold collapse)** | Across all 4 sockets (both +Ca²⁺ and −Ca²⁺): core jelly-roll RMSD > 4.0 Å, native β-sheet fraction drops < 60%, or irreversible hydrophobic collapse / strand-slippage seals the cleft permanently (>90% of final 200 ns in all replicas) with no reversible opening. | **STOP.** Record that the AFDB/ESMFold open-slot structure is a coevolutionary artifact of an unstable truncated fold. Do not invest in wet-lab pull-downs without revising the biological hypothesis (e.g., obligate co-translational partner or alternative domain boundary). |

---

## 4. Stop-Gate 2 — Multi-Model Co-Folding & Specificity Benchmark

Designed specifically to defeat the **ESMFold2 33/33 cross-genus false-positive artifact**.

### 4.1 Predictors
Because this is a non-profit open-science project, run **all three primary co-folding engines** on the full control matrix, each with explicit Ca²⁺ ion modeling:
- **Primary Model 1:** **AlphaFold 3** — local inference with released weights (`google-deepmind/alphafold3`) or **AlphaFold Server**, with one `CA` ligand (CCD `CA`) per complex in the +Ca²⁺ condition. Weights are under non-commercial terms, which this project's non-profit status satisfies.
- **Primary Model 2:** **Boltz-2** (MIT License — code and weights; supports protein + Ca²⁺ ion co-folding).
- **Primary Model 3:** **Chai-1** (Apache-2.0 License — code and weights; supports multimer + ion co-folding).

Record the exact model/weights version, seed, and Ca²⁺ specification used for each engine. If AlphaFold Server is used, note its job limits and any ligand options available at run time rather than assuming them.

For each socket–tag pair, generate **≥5 diffusion seeds × 5 samples** per model, both **with 1× Ca²⁺** and **without Ca²⁺**.

### 4.2 Full Pre-Registered Control Matrix
For each of the 3 model pairs (Pair 1 *A. affigens*, Pair 2 *Wenzhouxiangella* [MS-backed], Pair 3 *Multivoradales*), evaluate:
1. **Native WT tag** (20/25-aa window + extended `WT30` / `MS36` context check).
2. **N-terminal competition:** Native WT tag + full-length mature socket (`MAT` retaining native leader) vs `NTRIM` core.
3. **Trp-incompatible cross-pairs** (`CROSS_MISMATCH_1`: P3 Trp− socket + P1 short Trp− tag; `CROSS_MISMATCH_2/3`: P1/P2 Trp+ sockets + P3 long Trp+ tag).
4. **Same-class cross-genus probe** (`CROSS_SAMECLASS_1/2`: P1 ↔ P2) to quantify genus-level vs class-level specificity.
5. **Reversed tag** (`REV`) and **3× deterministic composition-matched scrambles** (`SCR1–SCR3`).
6. **Point mutants:** Hydrophobic anchor (`IF→AA`), acidic motif (`D→A`, `E→A`, `DE→KK`), conserved long-tag Trp (`W20A` in Pair 3), socket Trp (`W31A` / `W38A`), and C-terminal Ca²⁺ anchor (`D211A` / `D216A_D217A` / `D191A_D192A`).

### 4.3 Pre-Registered Metrics & Stop-Gate 2 Decision Criteria
For every prediction, compute:
- **ipTM** and **min / mean interface PAE** (between tag motif residues and socket edge strands).
- **Inter-chain β-sheet H-bonds** (via `mkdssp` on the predicted complex): count of backbone H-bonds directly pairing the tag `IFxDGFE` segment with the socket's missing-strand edge β-strands.
- **Correct strand register & orientation** (parallel/antiparallel polarity matching `3ZYP`/`8Q2A` strand 1) and **buried surface area (BSA, Å²)**.

| Outcome | Pre-Registered Criteria (must hold in **AlphaFold 3 and at least one of Boltz-2 or Chai-1**) | Action |
|---|---|---|
| **GO (Specific β-complementation)** | In ≥2 of the 3 model pairs (including MS-backed Pair 2 or long-tag Pair 3): (i) native WT achieves ipTM ≥ 0.70, mean interface PAE ≤ 6.0 Å, and ≥4 inter-chain β-sheet H-bonds in the `3ZYP`/`8Q2A` strand-1 register; **(ii) Specificity margin:** native WT beats the **best** of `SCR1–SCR3` and `REV` by **ΔipTM ≥ +0.15** (and ΔPAE ≤ −3.0 Å); **(iii) Mechanistic sensitivity:** `IF→AA` and `DE→KK` drop ipTM by ≥ 0.15 (or lose ≥50% of β-sheet H-bonds); and **(iv) Trp complementarity:** native pairs outperform Trp-incompatible `CROSS_MISMATCH` pairs by ΔipTM ≥ +0.10. | Advance top native complexes + negative controls to **Stop-Gate 3 (Holo MD & ΔΔG)**. |
| **NO-GO (Non-specific docking artifact)** | Native tags fail to beat `SCR1–SCR3` / `REV` by ΔipTM ≥ +0.10, **or** `IF→AA` / `DE→KK` / `CROSS_MISMATCH` dock with indistinguishable ipTM and β-sheet H-bond counts (reproducing the ESMFold2 false-positive behavior). | **STOP.** Co-folding does not discriminate true sequence-specific binding from generic β-edge stickiness. Do not proceed to wet lab on these pairs. |

---

## 5. Stop-Gate 3 — Holo-Complex MD, Energetics (ΔΔG) & Ca²⁺ Dependence

### 5.1 Holo-Complex MD Matrix
Simulate the top passing pairs (target: Pair 2 *Wenzhouxiangella* MS-backed + Pair 3 *Multivoradales* long-tag; optionally Pair 1 *A. affigens*) using the exact same MD engine, force field, and replica count (**3–5 replicas × 300–500 ns**, ≥1.0 µs/condition) as Stop-Gate 1:
- **Native WT complex (+Ca²⁺)** vs **Native WT complex (−Ca²⁺)** (directly tests Ca²⁺ dependence).
- **Mutant complexes (+Ca²⁺):** `IF→AA`, `E→A` (Ca²⁺-bridging glutamate), `DE→KK`, and (for Pair 3) `W20A`.
- **Negative decoy complexes (+Ca²⁺):** Best-scoring Trp-incompatible `CROSS_MISMATCH` complex and best-scoring `SCR` decoy from Stop-Gate 2 (tests whether MD ejects false-positive co-fold poses).

### 5.2 Quantitative Hybrid β-Sheet Stability Metrics
- **Tag heavy-atom RMSD** (after aligning on the socket core β-sheet) over the final 200 ns.
- **Persistent inter-chain β-sheet backbone H-bonds** (fraction of frames with ≥4 intact H-bonds to the flanking edge strands).
- **Key contact occupancy:** Hydrophobic burial of `IF` side chains, conserved Trp packing distance (<4.5 Å heavy-atom contact), and Ca²⁺ octahedral/pentagonal-bipyramidal coordination distance (<2.8 Å to tag `D:O`/`E:OE2` and socket `D:OD1/OD2` + loop ligands).

### 5.3 Two-Tier Binding Energetics (ΔΔG)
1. **Tier 1 — Relative Triage Only (MM/GBSA or MM/PBSA):** Compute per-residue decomposition on the final 200 ns across replicas using `gmx_MMPBSA` (GPL-3.0) or `MMPBSA.py` (AmberTools, GPL/LGPL). *Explicit limitation:* Implicit-solvent MM/GBSA systematically overestimates absolute $\Delta G$ at highly charged Ca²⁺-bridged interfaces; it is used **strictly for relative ranking** within matched charge states and never reported as an experimental $K_d$.
2. **Tier 2 — Rigorous Free-Energy Calculations (Alchemical FEP/TI or Umbrella Sampling PMF):**
   - For the top 1–2 passing pairs, run **alchemical free-energy perturbation / thermodynamic integration (FEP/TI)** in OpenMM (`perses`/`openfe`, MIT) or GROMACS (`pmx`/TI) to compute $\Delta\Delta G_{\text{bind}}$ for neutral-charge or well-behaved perturbations (`IF→AA`, `W20A`, `E→A` with co-alchemical counterion neutrality), and/or **umbrella sampling / steered MD PMF** along the tag unbinding coordinate (±Ca²⁺) to estimate relative barrier height and $\Delta G_{\text{unbind}}$ without implicit-solvent artifacts.

### 5.4 Pre-Registered Go / No-Go Criteria to Minimal Wet-Lab Validation

| Criterion | Required GO Threshold | NO-GO Failure Mode |
|---|---|---|
| **1. Hybrid β-sheet stability (WT +Ca²⁺)** | Tag motif heavy-atom RMSD ≤ 2.5 Å (socket-aligned) and ≥4 persistent inter-chain β-sheet H-bonds in ≥80% of final 200 ns across ≥3/5 replicas. | Tag detaches, slides out of register, or RMSD > 4.0 Å in majority of replicas. |
| **2. Discrimination vs mutants & decoys** | `IF→AA`, `DE→KK`, and top `SCR` decoy show significantly higher RMSD (+≥2.0 Å) or H-bond loss (≥50% drop) and unfavorable $\Delta\Delta G_{\text{bind}} \ge +2.5$ kcal/mol (alchemical FEP/TI) or PMF drop ≥ 3 kcal/mol. | Mutants or scrambled decoys remain just as stably bound as WT. |
| **3. Trp complementarity (Pair 3 vs Mismatch)** | Pair 3 `W20A` and `CROSS_MISMATCH` pairs destabilize relative to native Pair 3 ($\Delta\Delta G \ge +1.5$ kcal/mol or persistent steric distortion). | Trp-mismatch pairs bind indistinguishably from native pairs. |
| **4. Ca²⁺ dependence diagnosis** | Clearly classifies system as **Ca²⁺-dependent** (removal of Ca²⁺ drops stability / $\Delta G$ by ≥2 kcal/mol) or **Ca²⁺-independent** (stable both ±Ca²⁺) to set wet-lab buffer conditions (CaCl₂ vs EDTA). | Uninterpretable instability across both ±Ca²⁺. |

---

## 6. Minimal Wet-Lab Validation Plan (Triggered ONLY After Passing Stop-Gates 1–3)

No crystallography or cryo-EM is required for initial proof-of-concept:
1. **Constructs (*E. coli* expression, e.g., SHuffle T7 Express or Origami for disulfide-containing Pair 1/2 sockets; BL21(DE3) for disulfide-free Pair 3):**
   - **Sockets:** N-terminal `His6-TEV`-tagged soluble jelly-roll cores (`P2_SOCK_WP190974567_JR_MAT` + `NTRIM`; `P3_SOCK_MDA8020971_MAT` + `NTRIM`; plus `W→A` and `DD→AA` controls). Verify monodispersity by SEC and disulfide formation by non-reducing SDS-PAGE.
   - **Tags:** C-terminal fusions onto a soluble carrier (`MBP-` or `GST-linker-tag`: WT, `IF→AA`, `DE→KK`, `W20A`, `SCR1`, and `CROSS_MISMATCH`), plus synthetic biotinylated 20/25-aa peptides for BLI.
2. **Primary binding assay (Pull-down ± Ca²⁺ / EDTA):** Ni-NTA or amylose pull-down in **20 mM Tris pH 7.5, 150 mM NaCl** supplemented with **2 mM CaCl₂** vs **5 mM EDTA**. Positive signal requires WT pull-down with clean loss on `IF→AA`, `DE→KK`, and `SCR1`.
3. **Quantitative biophysics (BLI or ITC):** Measure $K_d$, $k_{\text{on}}$, $k_{\text{off}}$, and stoichiometry ($n \approx 1.0$) on immobilized biotinylated tag peptide (BLI) or soluble tag fusion (ITC) ± 2 mM CaCl₂ vs 5 mM EDTA.

---

## 7. Tool & License Documentation

All licenses below were verified against upstream repositories and terms of use on 2026-12-27. They are recorded as factual documentation. This project is non-profit open-science research, so the non-commercial terms of the AlphaFold 3 weights and AlphaFold Server are satisfied and do not restrict their use as primary engines.

| Tool / Model | Role in Protocol | Verified License / Terms | Commercial / Downstream Constraints |
|---|---|---|---|
| **Boltz-1 / Boltz-2** (`jwohlwend/boltz`) | Primary co-folding engine (Stop-Gate 2) | **MIT License** (code & model weights) | Permissive; allowed for academic & commercial use. |
| **Chai-1** (`chaidiscovery/chai-lab`) | Primary co-folding engine (Stop-Gate 2) | **Apache-2.0 License** (code & model weights) | Permissive; allowed for academic & commercial use (incl. drug discovery). |
| **ESMFold / ESM-2** (`facebookresearch/esm`) | Historical baseline reference only | **MIT License** (code & weights) | Permissive; **not** used as primary specificity gate due to 33/33 false positives. |
| **AlphaFold 3** (`google-deepmind/alphafold3`) | Primary co-folding engine (Stop-Gate 2), with explicit Ca²⁺ | **Code: Apache-2.0**; **Weights & outputs: Non-Commercial Terms of Use** (non-commercial organizations only) | Non-commercial use only; **satisfied** by this project's non-profit status. |
| **AlphaFold Server** | Primary co-folding engine (Stop-Gate 2) if local AF3 weights are not used, with explicit Ca²⁺ | **Non-commercial research Terms of Service** | Non-commercial research only; **satisfied** by this project's non-profit status. |
| **GROMACS** | All-atom MD & FEP/TI (Stop-Gates 1 & 3) | **LGPL-2.1** | Permissive for running simulations and publishing/commercializing outputs. |
| **OpenMM** | All-atom MD & alchemical FEP (Stop-Gates 1 & 3) | **MIT / LGPL** | Permissive; widely used for academic & commercial MD/FEP. |
| **MKDSSP (DSSP)** | Secondary structure & β-sheet H-bond analysis | **BSD-2-Clause** | Permissive. |
| **HMMER3** | Domain / exosortase HMM audits | **BSD-3-Clause** | Permissive. |
| **NCBI BLAST+** | Sequence alignments | **Public Domain** (US Gov) | Permissive. |
| **gmx_MMPBSA / AmberTools** | Tier-1 MM/GBSA triage | **GPL-3.0 / GPL-2.0 / LGPL** | Permitted for internal analysis; outputs are not encumbered. |
