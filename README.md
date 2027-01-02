# Claude Conjectures #170 — Split Jelly-Roll Socket / Tag Project

Independent verification, proteomics audit, and pre-registered in silico / molecular dynamics (MD) protocol for **Claude Conjectures #170**:
> *"A naturally split jelly-roll domain may enable one protein to bind dozens of exported bacterial proteins"*
> Source: https://conjectures.claude.com/genome-gazing/170

This is a **non-profit, open-science research project**. Non-commercial restrictions therefore do not limit tool choice: **AlphaFold 3** (local weights or AlphaFold Server, with explicit Ca²⁺ modeling) is a first-class primary co-folding engine alongside **Boltz-2** and **Chai-1**.

> All structural results from AlphaFold Server (Days 1–7 and the cross-day audit) are **predictions**, not experimental observations. AlphaFold Server outputs are governed by the AlphaFold Server Output Terms of Use (non-commercial). Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).

## Repository Structure

- `scripts/download_data.py` & `scripts/audit_step1.py` — Step 1 data download (with SHA-256 manifest) and genomic/structural audit of *Ahniella affigens* (`GCF_003015185.1`), *Thermoanaerobaculia*/GTDB *Multivoradales* (`GCA_028066595.1`), PDB references (`8Q2A`, `3ZYP`, `6SXT`, `2Y3N`), and AlphaFold DB models.
- `scripts/step2_download_pxd021036.py` & `scripts/step2_pxd021036.py` — Step 2 proteomics audit of `PXD021036` (*Wenzhouxiangella* sp. AB-CW3, `GCF_014725735.1`) testing the exosortase H sorting/cleavage confound.
- `scripts/step3_select_constructs.py` — Step 3 programmatic selection and verification of 45 model-pair and control constructs (sockets, native tags, whole-domain controls, mutants, reversed/scrambled decoys).
- `scripts/audit_af3_day*.py` and `scripts/audit_af3_cross_day.py` — audits of the returned AlphaFold Server jobs (Day 1 to Day 7) and the cross-day audit.
- `audit/` — Reproducible TSV/JSON/Markdown summaries for Steps 1 and 2, the genomics audit (`audit/genomics/`), the AF3 audits (`audit/af3_server_day1/` … `audit/af3_server_day7/`) and the cross-day audit (`audit/af3_cross_day/`).
- `data/` — Download manifests and SHA-256 checksums (raw genomes, `.pep.xml`, and structures are excluded from git via `.gitignore`).
- `protocol/` — Pre-registered in silico & MD protocol (`in_silico_md_protocol.md`), verified construct library (`constructs.fasta`, `constructs.json`, `constructs_summary.md`), and AlphaFold Server job files (`protocol/alphafold_server/`).
- `md/` — OpenMM MD pipeline (`run_openmm_md.py`, `analyze_md.py`), inputs for six systems, and the Google Colab notebook (`colab_openmm_100ns.ipynb`); see [`md/README.md`](md/README.md).
- `docs/structural_biologist_teaser.md` — One-page technical teaser for an external structural biologist.
- `docs/data_request_draft.md` — Missing-data list from the Step 1–2 audits and the email draft to the Claude Conjectures team.
- `docs/TZ_thale_health_experiment_170.md` — Specification for adding this experiment as a second study on thale.health.

## Progress Summary

### Step 1 — Public Data Audit (Complete)
- Verified the 3-gene *A. affigens* socket operon (`NZ_CP027860.1:538,902–542,286`; socket `WP_146151713.1`), presence of exosortase H (`C7S18_RS09880`, `xrtH`), and absence of PEP-CTERM-like transmembrane tails on the 76 relaxed-motif tagged proteins.
- Flagged key vulnerabilities: unshared 9-position scoring matrix (87 tagged genes not reproduced from regex alone), GTDB vs NCBI taxonomy discrepancy on MAG contigs, and DSSP verification showing `A0A357KMR9` is a clean open-slot socket whereas `A0A1G6YD17` self-plugs with its N-terminus and `A0A7W8FZL3` has a full high-pLDDT N-terminal strand.

### Step 2 — Proteomics Audit of `PXD021036` (Complete)
- In *Wenzhouxiangella* sp. AB-CW3, the most abundant tagged protein (`abcw3|04772` / `WP_190975311.1`, S8 peptidase, 1,413 PSM) retains its **intact C-terminal `IFHDAFEADQ` tag** in the mature Sec-processed protein (39 PSM at `q <= 0.05`, `max XCorr = 8.36`, 0 PSM in the N-terminal signal peptide).
- The socket (`abcw3|03504` / `WP_190974567.1`) is massively co-expressed (1,110 PSM, 57.98% coverage), peaking in the same peptone condition as `abcw3|04772`.
- **Exosortase H confound resolved mechanistically:** 32 bp from the socket sits `abcw3|03501` (`WP_190974566.1`, 247 PSM), the **only `IPTL-CTERM` protein in the entire genome**, matching the annotation of `xrtH` as `IPTLxxWG-CTERM-specific`. Thus `xrtH` likely anchors the socket's operon partner rather than cleaving tags off the 29 cargo proteins.

### Step 3 — Model Constructs & Pre-Registered MD Protocol (Complete)
- Generated **45 verified constructs** across 3 model pairs (Pair 1: *A. affigens* short tag + Trp+ socket; Pair 2: proteomics-backed *Wenzhouxiangella* short tag + Trp+ socket; Pair 3: *Thermoanaerobaculia*/GTDB *Multivoradales* long Trp+ tag + Trp− socket), plus `3ZYP`, `8Q2A`, and `A0A357KMR9` benchmarks.
- Published the pre-registered 3-gate protocol in [`protocol/in_silico_md_protocol.md`](protocol/in_silico_md_protocol.md):
  1. **Stop-Gate 1 (Mandatory First Gate):** Apo-socket MD (±Ca²⁺ and N-terminal self-plugging) to test whether the open jelly-roll cleft actually survives in solvent or is a coevolutionary hallucination.
  2. **Stop-Gate 2:** Multi-model co-folding specificity benchmark (AlphaFold 3 + Boltz-2 + Chai-1, ±Ca²⁺) with strict pre-registered margins over scrambled, reversed, point-mutant, and Trp-mismatched controls. GO requires the criteria to hold in AlphaFold 3 and at least one of Boltz-2 or Chai-1.
  3. **Stop-Gate 3:** Holo-complex MD, two-tier ΔΔG (MM/GBSA triage + alchemical FEP/TI or umbrella sampling PMF), Ca²⁺ dependence, and Go/No-Go criteria before minimal *E. coli* pull-down / BLI / ITC validation.

### Step 4 — Teaser & Data Request Draft (Complete)
- Updated the protocol for the project's non-profit open-science status and promoted AlphaFold 3 to a primary Stop-Gate 2 engine.
- [`docs/data_request_draft.md`](docs/data_request_draft.md) lists five missing data items (scoring matrix and 87 *A. affigens* locus tags; 576 tag-rich genome table and GTDB ↔ NCBI mapping; AlphaFold socket model identities; ESMFold2 pair and mutation lists; RNA-seq and `PXD021036` analysis outputs) and keeps the original email draft. A request was sent on 28 Dec 2026; the team replied that additional data could not be shared at this time.
- [`docs/structural_biologist_teaser.md`](docs/structural_biologist_teaser.md) is a one-page English summary of the hypothesis, the Step 1–2 checks, and the three-gate compute plan.

### Genomics Audit — Motif Position 5 and Socket Neighborhoods (Complete)
- [`audit/genomics/genomic_neighborhood_and_pos5_audit.md`](audit/genomics/genomic_neighborhood_and_pos5_audit.md): in *Wenzhouxiangella* sp. AB-CW3 (Pair 2), no protein carries `.F.DGFE` anywhere in the 3,230-protein proteome; among 27 relaxed C-terminal hits, position 5 is R in 23, A in 2, D in 1 and Q in 1. Pair 1 is G/S-dominated and Pair 3 is G-dominated at position 5.
- All 126 Pair-3 proteins with a relaxed C-terminal hit carry a W after `FE`, versus 1/41 in Pair 1 and 2/27 in Pair 2.
- Exosortase H occurs once in each genome and is never a socket neighbor; the PEP-CTERM HMM finds no hits. This is consistent with exosortase H serving CTERM proteins, but does not show that tags are never cleaved.

### AlphaFold Server Co-folding, Days 1–5 (Returned; predictions only)
60 unique returned jobs (Day 1: 29, Day 2: 12, Day-3 swaps plus the Day-4 Pair-1 diagnosis set: 14, Day 5: 5 of 6 planned); Day 6 added 30 more and Day 7 another 30 seed replicates, both summarised below. Day 7 shows the confident complexes reproduce across seeds to within 0.06 ipTM, while single-seed values in the 0.4-0.8 band can move by up to 0.49, so read the middling comparisons in this section with that caveat. The Day-5 job `C170_P1JR_WP106892599_1_pCa` was not returned. Reports: [`audit/af3_server_day1/`](audit/af3_server_day1/), [`audit/af3_server_day2/af3_day2_report.md`](audit/af3_server_day2/af3_day2_report.md), [`audit/af3_server_day3/af3_day3_report.md`](audit/af3_server_day3/af3_day3_report.md), [`audit/af3_server_day5/af3_day5_5samples_audit.md`](audit/af3_server_day5/af3_day5_5samples_audit.md).
- **Pair 3** docks natively (ipTM 0.87, full Ca²⁺ bridge 5/5). The P3 tag also docks on the P1 socket (XM2, ipTM 0.78) and the P2 socket (XM3). `W20A` collapsed the P3 complex (core ipAE 19.83 Å).
- **Pair 2:** the native `DAFE` tag is not confidently docked (ipTM 0.44, core ipAE 11.38 Å), but the consensus `DRFE` tag docks (ipTM 0.90, core ipAE 2.51 Å), also without Ca²⁺. The P1 tag docks on the P2 socket (XS2). Position 5 is not decisive on its own: on the `DRFE` scaffold A, R and G all dock (ipTM 0.87–0.90), while on the `DAFE` scaffold A gives 0.44, G 0.73 and R 0.84. So glycine at position 5 is not required. Day 7 replicated these three with fresh seeds: the ordering does not survive, and position 5 sets how reliably the docked pose is found rather than its score.
- **Pair 1:** the native P1 socket (26–226) does not dock its own tag, three other native P1 tags, or `DRFE` (core ipAE 17.1–20.8 Å), although the same socket docks the P3 tag. The Day-4 suggestion that the P1 edge is occupied was withdrawn: the same edge pairing is present in XM2, where the P3 tag binds. The XM2 tag cut after `FE` does not dock (16.25 Å), but cutting also reduced its tag MSA from 115 sequences to 1. The P1 construct lacks the C-terminal dockerin, which remains an open explanation.

### Cross-day AF3 Audit (Complete; predictions only)
[`audit/af3_cross_day/af3_cross_day_report.md`](audit/af3_cross_day/af3_cross_day_report.md), script [`scripts/audit_af3_cross_day.py`](scripts/audit_af3_cross_day.py), combined table [`audit/af3_cross_day/all_jobs_combined.tsv`](audit/af3_cross_day/all_jobs_combined.tsv).
1. **Tag MSA depth** does not by itself explain the failures: XS2 and DRFE dock with a tag MSA of 1 sequence, while the 30-aa native P1 tag fails with 2,011 sequences (only 5 cover the whole motif). All docking without tag homologs is on the P2 socket; on P1 and P3 only the full P3 tag (115 sequences) docks. Cutting XM2 and `W20A` also reduce its MSA, so those two effects remain confounded.
2. **AF3 `contact_probs`:** the native P1 tag (registered score 0.217), the Day-5 P1 tags, DRFE on P1 and cut XM2 (0.097–0.167) are within or below the range of the reversed and scrambled controls on the same socket (0.14–0.25), so AF3 shows no hidden registered interface for them. XM2 scores 0.890.
3. **Register:** all confidently docked complexes, including the cross-socket ones, share one antiparallel register on structurally equivalent edge residues, consistent with AF3 recognising a motif class. Only three sockets and a few independent tag sequences are available, and the native P1 pairs still fail.

### Day-6 AlphaFold Server Batch (Returned; predictions only)
All 30 jobs of [`protocol/alphafold_server/day6_batch30.json`](protocol/alphafold_server/day6_batch30.json) ran on 30 Dec 2026 and were audited in [`audit/af3_server_day6/af3_day6_report.md`](audit/af3_server_day6/af3_day6_report.md) against the pre-registered readings in [`day6_batch30_design.md`](protocol/alphafold_server/day6_batch30_design.md).
- **The dockerin does not rescue Pair 1.** On the full mature P1 socket (26-288) the P3 tag docks better than on 26-226 (ipTM 0.91, core ipAE 2.49 A, full bridge 5/5), while the native P1 tag fails (0.40, 15.6 A) at the level of its own reversed control. `DRFE` improves to partial but does not dock.
- **The native P1 tag does dock on its own socket when given the P3 tail** (ipTM 0.76, full bridge 5/5), so the P1 motif can be placed correctly; tail sequence and tag MSA depth stay confounded.
- **Pair 3:** `W20F` collapses like `W20A`, `W20L` keeps the native register with a half bridge but no confidence, and a second native P3 tag docks (0.83).
- **Seed instability is the main result.** The native `DAFE` job returns ipTM 0.44 with the Day-1 seed and 0.89 with seed 170604 on identical input: a between-seed spread of 0.45 ipTM, larger than every difference that Days 1-3 read as biology. The Day-3 position-5 ordering A < G < R in the `DAFE` scaffold is therefore **not seed-stable and is withdrawn as stated**; the `W20A` collapse and the P1 failures reproduce. Every other content in Days 1-5 was run with one seed.
- One docking call had to be rejected on geometry: the job with the tail cut at W20 meets the score thresholds but 4 of its 5 samples contain 66-99 inter-chain clashes below 2 A, which AF3's own `has_clash` flag reports as 0.

### Day-7 AlphaFold Server Batch (Returned; predictions only)
All 30 seed replicates of [`protocol/alphafold_server/day7_seed_replicates.json`](protocol/alphafold_server/day7_seed_replicates.json) ran on 2 Jan 2027, audited in [`audit/af3_server_day7/af3_day7_report.md`](audit/af3_server_day7/af3_day7_report.md) (script [`scripts/audit_af3_day7.py`](scripts/audit_af3_day7.py)) against the pre-registered readings in [`day7_seed_replicates_design.md`](protocol/alphafold_server/day7_seed_replicates_design.md). The batch introduced no new sequence: all 30 returned requests carry chains byte-identical to the originals and the planned seed ([`af3_day7_input_verification.tsv`](audit/af3_server_day7/af3_day7_input_verification.tsv)).
- **The server is not generally seed-unstable.** Seven of the ten replicated contents move by at most 0.06 ipTM across seeds: native P3 gives 0.870 in all four seeds, `DRFE` 0.898-0.902 in seven, and `DRFE R15A`, `WP_190976567.1`, XM2, the P1 rescue and `DAFE A15R` are all within 0.06. The Day-1 to Day-6 comparisons between a confident positive and a clear negative therefore stand.
- **Where it is unstable, it flips between two discrete poses.** Native `DAFE` over five seeds gives 0.444, 0.890, 0.892, 0.400, 0.876 with nothing in between; the low seeds keep a stripped version of the same ladder (4 backbone H-bonds instead of 6-7, no full Ca bridge). `WP_190976833.1` does the same, docking at 0.890 on the Day-6 seed and sliding one residue out of register at 0.780 and 0.750 on the new ones. Comparisons inside the 0.4-0.8 band are not evidence.
- **A tight five-sample spread does not predict seed stability.** Both contents that turned out unstable had given the same ipTM in all five samples of their first seed.
- **`W20L` resolves against the tag.** Called partial on Day 6 at 0.44, it gives 0.204 and 0.200 in the new seeds (core ipAE 21 A), in one of them binding a different site. The requirement for `W20` in Pair 3 is strengthened.
- **Position 5 sets reliability, not score:** Arg docks in 5/5 seeds (0.84-0.89, half bridge), Gly in 2/2 at the edge of the rule (0.71-0.75), the native Ala flips. The Day-3 ordering stays withdrawn.
- `has_clash` missed inter-chain clashes a second time: one seed of the P1 rescue returned samples with 19 and 91 heavy-atom pairs below 2 A (closest 0.55 A) at ipTM 0.71-0.75 with the flag at 0.
- **Protocol consequence:** any AlphaFold Server claim now needs at least three seeds, docking in every seed with a Ca bridge in the majority of samples, and clash counts taken from the coordinates. This is self-consistency within one engine; the apo MD (Stop-Gate 1) and a second co-folding engine remain the independent tests, and both are still unrun.

### Molecular Dynamics (Prepared; production not run)
The OpenMM pipeline and the Colab notebook are ready and smoke-tested (12 ps per system on CPU, about 7.7–8.0 ns/day). **No production MD has been run**, and GPU speed in Colab has not been measured. See [`md/README.md`](md/README.md).
