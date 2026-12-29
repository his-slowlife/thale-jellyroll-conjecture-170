# Cross-day AF3 audit for Conjecture #170 (Days 1-5 returns)

> AlphaFold Server outputs are governed by the **AlphaFold Server Output Terms of Use (non-commercial)** and are not covered by the repository's open license. Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).

**All structures and scores below are AlphaFold 3 predictions, not experimental observations.** Each job has one seed and five samples.

Reproduce with `/workspace/md170/.venv/bin/python scripts/audit_af3_cross_day.py [DATA_ROOT] [REPO_DIR]` (defaults `/workspace/conjecture170` and the repository root). The figure is regenerated when matplotlib is importable (for example `/workspace/conjecture170/.venv_fig/bin/python`). The script reuses the parsing and thresholds of the Day-1/2/3 audits: Ca ligands are protein O/N/S < 3.2 Å, backbone H-bonds are inter-chain N···O ≤ 3.3 Å, and ipAE(S) = 0.5·(mean PAE[socket,S] + mean PAE[S,socket]). ipTM is the socket-tag `chain_pair_iptm`, as in the Day-2/3/5 audits.

## Data and combined table

- 60 unique returned jobs: Day 1 (29), Day 2 (12), the Day-3 position-5 swaps plus the Day-4 Pair-1 diagnosis set (14, including 2 apo sockets), Day 5 (5 of the 6 planned jobs; `C170_P1JR_WP106892599_1_pCa` was not returned).
- DAFE A15R was returned twice. The two copies have identical models, full-data files and MSAs; only the two template `query_to_hit` files differ (`duplicate_dafe_a15r_check.tsv`). It is counted once.
- `all_jobs_combined.tsv`: per job, socket type and variant, tag family and sequence, Ca count, motif window, mean ipTM, mean core ipAE, bridge counts, and all MSA columns.
- Descriptive outcome bins, used only to group jobs (not a protocol gate): **docked** if mean core ipAE ≤ 6.0 Å, **intermediate** if ≤ 8.0 Å, otherwise **not_docked**. Reversed/scrambled controls without a motif are `control_no_motif`; apo sockets are `apo_no_tag`. Counts: 13 docked, 1 intermediate (DAFE A15G, 6.17 Å), 30 not docked, 14 controls, 2 apo.
- The 13 docked jobs are native P3 +Ca, mature P3 ±Ca, XM2 +Ca, XM3 ±Ca, XS2 ±Ca, DRFE ±Ca, DRFE R15A, DRFE R15G and DAFE A15R.

## 1. Tag MSA depth and coverage vs docking outcome

Depth is the number of sequences in the tag MSA, including the query. Coverage is counted per alignment column. "Sequences covering the motif" excludes the query. Files: `msa_depth_per_job.tsv`, `msa_within_socket_family.tsv`, `msa_outcome_association_descriptive.tsv`.

**Bottom line: loss of tag MSA depth does not by itself explain the failures.** Depth and outcome are only loosely related, and there are clear counterexamples in both directions.

| Case | Tag unpaired depth | Sequences covering the whole motif | Mean core ipAE (Å) | Outcome |
|---|---:|---:|---:|---|
| XS2, P1 tag on P2 socket, ±Ca | 1 | 0 | 2.18 / 2.64 | docked |
| DRFE on P2, ±Ca | 1 | 0 | 2.51 / 2.98 | docked |
| DRFE R15G / R15A on P2 | 1 / 2 | 0 / 1 | 2.78 / 2.57 | docked |
| DAFE A15R on P2 | 4 | 1 | 3.30 | docked |
| DAFE A15G on P2 | 5 | 4 | 6.17 | intermediate |
| XM2, P3 tag on P1, +Ca | 115 | 113 | 5.06 | docked |
| Native P3 +Ca / mature P3 ±Ca | 115 | 113 | 1.98-2.65 | docked |
| Native P3 no Ca | 115 | 113 | 17.34 | not docked (same pose, see section 3) |
| P1 WT30, 30-aa native tag | 2011 | 5 | 20.83 | not docked |
| P1 NTRIM WT30 | 2011 | 5 | 21.15 | not docked |
| Mature P2 MS36 DAFE ±Ca | 13 | 0 | 16.91 / 22.25 | not docked |
| Native P2 DAFE +Ca | 1 | 0 | 11.38 | not docked |
| Native P1 WT20 +Ca | 1 | 0 | 17.83 | not docked |
| Day-5 native P1 tags (3) | 2 | 0 | 17.11-20.23 | not docked |
| DRFE on P1 | 1 | 0 | 18.05 | not docked |
| XM2 cut after FE, on P1 | 1 | 0 | 16.25 | not docked |
| P3 W20A | 20 | 19 | 19.83 | not docked |
| P3 IF2AA / DE2KK | 29 / 28 | 13 / 27 | 11.55 / 19.02 | not docked |

- **Tags that dock with depth 1:** XS2 and DRFE (and DRFE without Ca, and DRFE R15G). A deep tag MSA is not required for AF3 to place a tag in the registered pose.
- **Tags that fail with a deep MSA:** the 30-aa native P1 tag has 2011 sequences, but coverage falls along the motif: 388, 257, 192, 106, 40, 18, 6 from m1 to m7, and only 5 non-query sequences cover the whole motif. The N-terminal flank is covered by about 1800-2011 sequences. So raw depth overstates the information at the motif. Mature P2 MS36 (depth 13, 0 sequences covering the motif) also fails. Native P3 without Ca has the full depth of 115 and keeps the docked register geometrically (section 3), yet its core ipAE is 17.34 Å.
- **The two highlighted cases are confounded.** Cutting XM2 after FE drops the depth from 115 to 1, but it also removes the 12-residue tail and shortens the tag from 25 to 13 residues. W20A drops the depth from 115 to 20 (motif coverage 20, tail mean 13.1), but it also removes the conserved tryptophan. In both cases sequence, length and MSA change together, so the failure cannot be assigned to MSA loss. Day-6 Block B is designed to separate tail, length and MSA.
- **Within the same socket and tag family**, depth does not order the outcomes. On P2, the DAFE scaffold goes from depth 1 (native DAFE, 11.38 Å) to 4 (A15R, 3.30 Å) and 5 (A15G, 6.17 Å); the DRFE scaffold docks at depth 1-2. On P1, all native-tag jobs fail at depth 1, 2 or 2011.
- Descriptive Spearman correlation of tag unpaired depth with core ipAE: 0.01 over all 44 motif jobs, 0.04 over the 33 motif jobs with Ca, 0.37 on the P1 socket, 0.32 on P2, and -0.81 on P3 (n = 6). Depth bins over all motif jobs: depth 1, 5 docked / 16 not docked (21 jobs); depth 2-30, 2 docked / 1 intermediate / 10 not docked (13); depth > 30, 6 docked / 4 not docked (10).
- Mutations change the sequence and the MSA at the same time, and jobs share sockets, tags and the single seed. These correlations are descriptive only; no significance is claimed.

## 2. AF3 contact_probs at the motif register

- `contact_probs` is present in every job. Token order is chain A (socket), chain B (tag), then the ion chain; in apo jobs the ion follows chain A. Ions are appended after the protein chains, so protein token indices are not shifted. Chain-A token = residue − 1 and chain-B tokens are sequential in all 60 jobs (`contact_probs_token_check.tsv`). The contact map is identical across the five samples of every job, so per-sample contact scores are identical; the samples differ only in geometry and PAE.
- **Registered pairs** are backbone H-bond pairs (N···O ≤ 3.3 Å) between motif positions m1-m7 and the socket that occur in ≥ 3/5 samples of a reference and in at least half of that socket's references. References are the confidently docked jobs of that socket: P1, XM2 +Ca only; P2, 9 jobs; P3, 3 jobs. The pairs were fixed from the references before scoring the test jobs.
  - P1: m1-A190, m2-A190, m4-A188.
  - P2: m1-A188 (8/9), m2-A188 (9/9), m4-A186 (9/9), m6-A2 (9/9).
  - P3: m1-A165, m2-A165, m4-A163.
  - A broader heavy-atom contact set (< 4.5 Å) is stored too, but it is less register-specific.
- **Circularity:** P2 and P3 references are scored with leave-one-reference-out pair sets, which gave the same pairs. P1 has only one reference, so XM2 is scored against its own geometry (`fixed_geometry_reference`); its score is therefore optimistic and is used only as the P1 positive.
- **Registered score** = mean contact_prob over the registered pairs. **Background** = for each registered motif position, the mean contact_prob to socket residues other than the partner ± 2. Shifted registers (tag ±1, ±2) and the reversed motif are also scored (`contact_probs_registered_scores.tsv`, `contact_probs_per_sample.tsv`).

**Calibration.** Docked references score 0.89-1.00 (XM2 0.890; P2 references 0.953-1.000; P3 references 0.987-1.000), with background 0.014-0.026. Reversed and scrambled controls score ≤ 0.30 on every socket (P1 0.04-0.25, P2 0.007-0.297, P3 0.00-0.12). The score separates confident docks from controls, but it is not sharply register-specific: docked jobs also score high at a +1 tag shift (for example XS2 0.995, mature P3 0.993-0.997), because neighbouring motif residues contact the same edge. Reversed scores of docked jobs are 0.24-0.33. So a high score means the motif is predicted to touch the binding edge in roughly the right orientation, not that the exact register is fixed.

**Key question: do the P1 tags carry registered contact signal above the P1 negatives despite high PAE? No, not the native P1 tags.**

| P1-socket job | Registered score | Background | Mean core ipAE (Å) |
|---|---:|---:|---:|
| XM2 +Ca (reference) | 0.890 | 0.016 | 5.06 |
| XM2 no Ca | 0.673 | 0.015 | 13.64 |
| XS1, DAFE on P1, +Ca | 0.443 | 0.014 | 13.87 |
| P1 IF2AA | 0.297 | 0.015 | 13.34 |
| P1 scramble 2 | 0.250 | 0.020 | 18.53 |
| P1 DE2KK | 0.247 | 0.017 | 15.79 |
| **Native P1 WT20 +Ca** | **0.217** | 0.019 | 17.83 |
| P1 reversed | 0.207 | 0.022 | 19.79 |
| P1 scramble 1 | 0.183 | 0.013 | 19.24 |
| P1 WT30 | 0.180 | 0.017 | 20.83 |
| **DRFE on P1** | **0.167** | 0.023 | 18.05 |
| **Day-5 VFRDGFE (WP_106891365)** | **0.167** | 0.022 | 19.45 |
| P1 scramble 3 | 0.140 | 0.024 | 19.08 |
| **XM2 cut after FE** | **0.140** | 0.027 | 16.25 |
| P1 W31A | 0.137 | 0.025 | 17.01 |
| **Day-5 LFADGFE (WP_106890007)** | **0.130** | 0.026 | 17.11 |
| **Day-5 IFADGFE (WP_170113253)** | **0.097** | 0.025 | 20.23 |
| Native P1 WT20 no Ca | 0.093 | 0.020 | 18.07 |
| NTRIM / D211A native P1 | 0.027-0.040 | 0.017-0.019 | 15.11-21.15 |

Native P1 WT20 (0.217) is at the level of the reversed tag (0.207) and within the scrambled range (0.14-0.25). The Day-5 native tags, DRFE on P1 and cut XM2 (0.097-0.167) are at or below that level. The contact head therefore does not show a hidden registered interface for these tags that PAE would be hiding. Two non-docked P1 jobs do carry partial signal: XM2 without Ca (0.673) and XS1 (0.443). Both keep part of the register geometrically in some samples but are not confident docks.

On the other sockets the contact head does retain register signal when confidence is low: native P2 DAFE +Ca 0.753 and no Ca 0.677 (core ipAE 11.38 / 12.97 Å), DAFE A15G 0.920, native P3 no Ca 0.787 (17.34 Å, docked register in 5/5 samples), and P3 IF2AA 0.667. P3 W20A scores 0.067, at the level of the P3 controls. So a low-confidence pose can still carry registered contact probability, but this does not happen for the native P1 tags.

## 3. Register comparison across sockets

Sockets were superposed with an iterative structure-based alignment and core refit (< 3.0 Å): P1→P2, 150 core pairs, Cα RMSD 1.18 Å; P3→P2, 133 pairs, 1.40 Å. The direct P1→P3 alignment failed (171 pairs, 16.76 Å), so P1 and P3 are compared through the P2 frame. Edge correspondence in the P2 frame: P1 186/188/190/192 = P2 184/186/188/190 = P3 161/163/165/167; P1 1/2 = P2 1/2; P3 5/6 = P2 33/34 (`register_edge_correspondence.tsv`, `register_socket_superposition_maps.tsv`). Backbone H-bonds of each sample are listed in the P2 frame (`register_hbonds_per_sample.tsv`), and motif Cα RMSD to the socket's docked reference is in `register_motif_geometry_per_sample.tsv`.

**The confidently docked complexes share one antiparallel register on all three sockets.**

| Complex | m−1–190 | m1–188 | m2–188 | m4–186 | m6–2 | Motif RMSD forward / reversed (Å) |
|---|---|---|---|---|---|---|
| XM2 +Ca (P1 socket) | 5/5 | 5/5 | 5/5 | 5/5 | 2/5 | 0.00-0.24 / 12.10-12.17 |
| XM2 no Ca | 5/5 | 5/5 | 5/5 | 5/5 | 3/5 | 0.35-0.47 (4 samples), 2.80 (1) / ~12.1-12.5 |
| Native P3 +Ca | 5/5 | 5/5 | 5/5 | 5/5 | – | 0.00-0.22 / 12.16-12.21 |
| Native P3 no Ca | 5/5 | 5/5 | 5/5 | 5/5 | – | 0.15-0.31 / 12.13-12.21 |
| Mature P3 ±Ca | 4-5/5 | 5/5 | 5/5 | 5/5 | – | 0.27-0.35 / 12.12-12.16 |
| XS2 ±Ca (P1 tag on P2) | 5/5 | 5/5 | 5/5 | 5/5 | 5/5 | 0.49-0.85 / 11.85-11.94 |
| XM3 ±Ca (P3 tag on P2) | 5/5 | 5/5 | 5/5 | 5/5 | 5/5 | 0.45-0.94 / 11.86-12.06 |
| DRFE ±Ca, R15A, R15G (P2) | – | 5/5 | 5/5 | 5/5 | 5/5 | 0.00-0.72 / 11.77-11.99 |
| DAFE A15R (P2) | m0–190 3/5 | – | 5/5 | 5/5 | 5/5 | 1.25-1.40 / 11.64-11.69 |

Socket residues are in the P2 frame; counts are samples with the H-bond. The nearest reference motif positions are 1..7 in 5/5 samples of every docked job, and the reversed RMSD is about 12 Å, so the orientation is forward in all of them. P3 complexes add tail H-bonds (m15/m16–47, m18–45, P2 frame) in 5/5 samples. The DRFE scaffold lacks the m−1–190 bond that XS2, XM2, XM3 and native P3 have, but keeps m1, m2, m4 and m6.

**Variants of the register:**
- DAFE A15R keeps m2–188, m4–186 and m6–2 but uses m0–190 (3/5) instead of m−1/m1; its motif is displaced by 1.25-1.40 Å, still in the forward orientation.
- DAFE A15G is shifted: motif RMSD 2.37-2.61 Å, nearest positions not 1..7, m0–190 and m6–2 in 5/5, m2–188 in 5/5, but not m4–186.
- Native P2 DAFE is mixed: 3/5 samples shifted (forward, 2.21-2.36 Å) and 2/5 reversed (reversed RMSD 4.70 and 5.55 Å) with Ca; without Ca, 3/5 shifted and 2/5 reversed (4.07 and 4.73 Å).
- P3 IF2AA keeps m2–188 and m4–186 in 5/5 but is shifted (3.08-3.15 Å in 4 samples, 7.21 Å in 1).
- P1 failures are scattered. Native P1 WT20 +Ca shows m1–188 in 3/5 and m3–186 in 2/5, a register shifted by about one to two positions (motif RMSD 2.82-4.88 Å). DRFE on P1 has one near-register sample (1.82 Å), one shifted, one reversed and two elsewhere. Cut XM2 is near the register only in sample 0 (2.42 Å). XS1 (DAFE on P1) is shifted (2.25-2.99 Å) with m4–186 in 5/5.

**Implication for "AF3 recognises motif class, not partner".** Every confidently docked complex, including the cross-socket ones (XM2: P3 tag on P1; XS2: P1 tag on P2; XM3: P3 tag on P2), uses the same antiparallel register on structurally equivalent edge residues. That is consistent with AF3 recognising a shared motif-class binding mode rather than a partner-specific one. The support is limited: there are only three sockets, and the docked jobs reuse a few tag sequences (the P3 tag appears on all three sockets; XS2 and the P1 native tag share a sequence; the DRFE variants differ by one residue). Also, class recognition is not sufficient: the native P1 tags, including three other native P1 tags and DRFE, do not dock on the P1 socket, and the native P2 DAFE tag is not confidently docked on its own socket. Whether the shared register reflects a real shared binding mode needs an independent engine and experiment.

## Limitations

- Predictions only; one seed per job; five samples are not independent replicates.
- P1 has a single docked reference (XM2), so its registered contact pairs and its reference score are defined by that one job.
- The registered contact score is sensitive to contacts with the binding edge but not sharply specific to the exact register (high scores at ±1 shifts).
- Structure-based superposition is a custom alignment, not TM-align; the P1→P3 comparison goes through P2.
- MSA depth counts include the query and are not effective sequence counts (no clustering or weighting).
- Outcome bins are descriptive groupings of core ipAE, not pre-registered gates.

## Files

- `all_jobs_combined.tsv`, `duplicate_dafe_a15r_check.tsv`
- `msa_depth_per_job.tsv`, `msa_within_socket_family.tsv`, `msa_outcome_association_descriptive.tsv`
- `contact_probs_token_check.tsv`, `contact_reference_pairs_geometry.tsv`, `contact_registered_pair_definitions.tsv`, `contact_probs_registered_scores.tsv`, `contact_probs_per_sample.tsv`
- `register_socket_superposition_maps.tsv`, `register_edge_correspondence.tsv`, `register_hbonds_per_sample.tsv`, `register_motif_geometry_per_sample.tsv`
- `cross_day_summary.png`
