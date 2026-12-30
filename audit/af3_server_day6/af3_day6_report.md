# Day-6 AlphaFold Server batch (30 jobs): audit

> AlphaFold Server outputs are governed by the **AlphaFold Server Output Terms of Use (non-commercial)** and are not covered by the repository's open license. Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).

All structures here are AF3 predictions, not experimental evidence. Every job has one seed and five samples. Design and pre-stated readings: [`protocol/alphafold_server/day6_batch30_design.md`](../../protocol/alphafold_server/day6_batch30_design.md). Script: [`scripts/audit_af3_day6.py`](../../scripts/audit_af3_day6.py). It imports the cross-day, Day-3, Day-2 and Day-1 audits, so the thresholds are unchanged: Ca ligands are protein O/N/S < 3.2 Å; backbone H-bonds are inter-chain N···O ≤ 3.3 Å; core ipAE is over the motif window from `day6_batch30_jobs.tsv`; clashes are inter-chain heavy-atom pairs < 2.0 Å; the registered contact_probs score uses the fixed per-socket pairs in `audit/af3_cross_day/contact_registered_pair_definitions.tsv`; registers are compared in the P2 frame.

Pre-stated docking rule (design): **docks** = mean core ipAE ≤ 6 Å, motif RMSD to the docked reference ≤ 3 Å, and a FULL or HALF bridge in ≥ 3/5 samples. **Fails** = mean core ipAE ≥ 13 Å and no FULL bridge. Anything else is **partial**. The design also says differences below about 0.2 ipTM or 2–3 Å core ipAE between non-docking jobs are not interpretable.

## Input verification

All 30 returned jobs match `day6_batch30.json` in name, protein sequences and Ca count ([`af3_day6_input_verification.tsv`](af3_day6_input_verification.tsv)). The explicit seeds of jobs 27–30 are 170601–170604 as designed. All five models of every job match their request. Every tag matches the jobs TSV, and every motif window matches the relaxed pattern `[ILMV]F.[DE].[FY]E` (blank only for the reversed tag and the two apo jobs, which have no motif). The four seed replicates have the same sequences as their earlier jobs but different seeds (earlier seeds: DAFE A15G 516164154, W20A 1744898437, native DAFE 1239760980). Their tag unpaired MSAs and templates are the same as in the earlier runs.

**Full P1 socket numbering.** The 26–288 socket has 263 residues. Its residues 1–201 are identical to the 26–226 construct, so construct residue *c* = WP residue *c* + 25, and the socket numbering used for 26–226 applies unchanged. Dockerin loop 1 is WP 227–238 = construct 202–213; loop 2 is WP 259–270 = construct 234–245; the predicted disulfide C225–C284 is construct C200–C259. The P2-frame mapping is the same as before (P1 186/188/190/192 ↔ P2 184/186/188/190).

For jobs with 3 Ca, the bridge class is computed on the ion at the socket site (Q28/C31/D186). If no ion is there, it is computed on the ion at the alternative site (N45/P47/D168). If neither site holds an ion, the class is `NO_SOCKET_CA`.

## Bottom line

1. **The dockerin does not rescue native P1 docking.** On the full mature P1 socket (26–288, 3 Ca), XM2 docks better than on 26–226 (ipTM 0.91 vs 0.78, core 2.49 vs 5.06 Å, FULL 5/5), so XM2 stays the positive control. The native P1 tag WT20 fails (ipTM 0.40, core 15.6 Å, no bridge). DRFE improves from failing on 26–226 to partial (core 18.1 → 10.9 Å, in register in 4/5 samples, FULL 2/5), but it does not dock. With 3 Ca the ions occupy both dockerin loops and the socket site. With 1 Ca the single ion goes to a dockerin loop and the socket site is empty, yet XM2 still docks in the same register.
2. **Block B does not separate the tail from the MSA.** The GS tail and the reversed tail fail. The tail cut at W20 meets the docking rule by scores, but 4/5 of its samples are physically impossible (66–99 clashes, tag W20 superimposed on socket W6). The native P1 tag plus the P3 tail docks (core 5.4 Å, FULL 5/5). The N-extension test came out opposite to the pre-stated expectation: the native N-extension ending at FE fails, while the GS N-extension is partial with low core ipAE (5.6 Å) but a shifted, non-canonical pose.
3. **Block C cannot be read as designed.** All six flank swaps dock (ipTM 0.87–0.90). But the native DAFE baseline itself docks in a new seed (ipTM 0.89, FULL 5/5), so "DAFE swap docks" cannot be attributed to the swap.
4. **Block D is mixed.** Two other native P2 R-tags dock (including `VFSDRFE`), and one (`LFMDRFE`) fails.
5. **Block E.** W20F collapses like W20A. W20L keeps the native register with a half bridge in 4/5 samples but with low confidence (core 14.0 Å). The second native P3 tag docks (ipTM 0.83, FULL 5/5).
6. **Block G is the most consequential result.** Seed-to-seed spread for native DAFE is 0.45 ipTM and 8.8 Å core ipAE, larger than the Day-3 differences that were read as position-5 epistasis. DAFE A15G is stable across three seeds (ipTM 0.71–0.75, shifted half bridge). The W20A collapse is stable (ipTM 0.24 vs 0.28).

![Day-6 summary](af3_day6_summary.png)

## Blocks A and F: full mature P1 socket with dockerin

Table: [`af3_day6_blockAF_p1full_and_ions.tsv`](af3_day6_blockAF_p1full_and_ions.tsv); ions per sample: [`af3_day6_ca_ions_per_sample.tsv`](af3_day6_ca_ions_per_sample.tsv).

| Job | ipTM (samples) | Core ipAE, Å (range) | Motif RMSD, Å (samples 0–4) | Bridge | Registered hb contact score | Outcome |
|---|---|---|---|---|---|---|
| XM2, full P1, 3 Ca | 0.91 (0.91–0.91) | 2.49 (2.44–2.55) | 0.23, 0.28, 0.27, 0.22, 0.20 | FULL 5/5 | 0.997 | docks |
| XM2, full P1, 1 Ca | 0.82 (0.79–0.86) | 4.42 (3.49–5.01) | 0.26, 0.18, 0.38, 0.35, 0.18 | NO_SOCKET_CA 5/5 | 0.987 | partial by rule; pose docked 5/5 |
| WT20 native P1, full, 3 Ca | 0.40 (0.37–0.43) | 15.57 (13.12–18.22) | 2.63, 2.00, 16.25, 2.80, 15.01 | A_ONLY 3, NON_CANONICAL 2 | 0.360 | fails |
| WT20 native P1, full, 1 Ca | 0.44 (0.39–0.55) | 13.25 (9.41–17.28) | 2.53, 16.36, 1.98, 3.37, 2.32 | NO_SOCKET_CA 5/5 | 0.323 | fails |
| WT20 reversed, full, 3 Ca | 0.45 | 15.78 (14.30–18.41) | 11.0–13.7 | A_ONLY / NON_CANONICAL | 0.040 | negative level |
| DRFE, full P1, 3 Ca (Block F) | 0.53 (0.39–0.62) | 10.89 (7.70–17.10) | 0.57, 1.68, 0.33, 1.73, 13.81 | FULL 2, HALF 2, NON_CANONICAL 1 | 0.647 | partial |
| XM2 on P1 26–226 (Day 1) | 0.78 | 5.06 | ≤ 0.24 | FULL 5/5 | 0.890 | docks |
| WT20 on P1 26–226 + Ca (Day 2) | 0.26 | 17.83 | 2.8–4.9 | none | 0.217 | fails |
| DRFE on P1 26–226 (Day 5) | 0.27 | 18.05 | 2.07, 17.80, 1.82, 12.29, 11.78 | HALF 1 | 0.167 | fails |

**Where the ions sit.**
- **3 Ca, all jobs:** in 34 of 35 samples the three ions occupy dockerin loop 2 (WP 259–270), dockerin loop 1 (WP 227–238) and the socket site Q28/C31/D186. The exception is reversed-tag sample 0, where the third ion is at the alternative site N45/P47/D168.
- **Apo, 3 Ca:** the socket site is occupied in 5/5 samples (ion pLDDT 87–89), and the alternative site is never used.
- **1 Ca:** the single ion is always in a dockerin loop and never at the socket site. For XM2 it is in loop 2 in 5/5 samples. For WT20 it is in loop 2 in 2/5 and loop 1 in 3/5. For apo it is in loop 2 in 3/5 and loop 1 in 2/5.
- **Disulfides and dockerin:** C200–C259 (SG–SG 1.92–2.06 Å), C1–C31 and C235–C248 are formed in every full-socket sample. Dockerin pLDDT is 96–97, except 86–93 in the XM2 1-Ca job.

**Against the pre-stated readings.**
- *"XM2 docks on the full socket (3 Ca) and WT20 does not, with the reversed tag at the negative level. The dockerin does not explain the P1 failure. The Day-5 conclusion stands, and the next step is another engine (Boltz-2 / Chai-1) with XM2 as positive control."* **This reading holds.** XM2 docks, WT20 fails, and the reversed tag is at the negative level (core 15.8 Å).
- *"WT20 docks on the full socket ... The truncated construct caused the native P1 failure."* This did not happen. WT20 does sit near the XM2 register in 3/5 samples (RMSD 2.0–2.8 Å), but without a bridge (pos-5 O 6.3–7.2 Å from Ca in those samples) and with core ipAE 13–15 Å. The tag touches the dockerin in 4/5 samples (minimum distance 2.1–3.4 Å).
- *"WT20 rises only to the level of the reversed control, or docks only in some samples. Report as partial."* WT20 is at the reversed-control level (ipTM 0.40 vs 0.45, core 15.6 vs 15.8 Å), so it is not a rescue.
- *"XM2 fails on the full socket with 3 Ca."* This did not happen. XM2 is better on the full socket than on 26–226.
- **1-Ca arm:** *"If XM2 docks with 3 Ca but not with 1 Ca, check where the single ion sits; if it is in a dockerin loop, the 1-Ca result is an ion-placement artefact."* XM2 with 1 Ca is partial only because the bridge cannot form without a socket ion. Its pose is the XM2 register in 5/5 (RMSD ≤ 0.38 Å, 6–8 H-bonds, contact score 0.987). So the pose does not need the socket ion in AF3, and the formal "partial" is the ion-placement artefact the design anticipated. WT20 fails in both arms.
- **Apo:** *"If the apo socket site (Q28/C31/D186) is occupied when the dockerin is present, while the truncated apo socket put Ca at N45/P47/D168, the alternative apo site was a truncation effect."* **Supported:** with 3 Ca the apo socket site is occupied in 5/5. With 1 Ca the ion prefers a dockerin loop.
- **Block F:** *"If DRFE docks on the full socket, the dockerin stabilises the P1 interface ... If it stays partial or fails, the dockerin does not rescue DRFE."* DRFE stays **partial**. It is clearly better than on 26–226: in register in 4/5 samples, FULL 2/5 and HALF 2/5, core 10.9 Å, contact score 0.647 vs 0.167. But it does not meet the docking rule. The dockerin helps DRFE on P1 without rescuing it, and it does not help the native WT20.

## Block B: XM2 tail vs length vs N-flank vs MSA (P1 26–226)

Table: [`af3_day6_blockB_tail_msa.tsv`](af3_day6_blockB_tail_msa.tsv).

| Job | Tag | ipTM | Core ipAE, Å (range) | Motif RMSD, Å | Bridge | Tag MSA seqs / covering motif | Clashes < 2 Å | Outcome |
|---|---|---|---|---|---|---|---|---|
| full XM2 (Day 1) | `LVPNDSIFSDGFESGNTSAWSSTSP` | 0.78 | 5.06 | ≤ 0.24 | FULL 5/5 | 115 / 113 | 0–5 | docks |
| cut after FE (Day 5) | `LVPNDSIFSDGFE` | 0.37 | 16.25 | 2.4–12.6 | HALF 1 | 1 / 0 | 0–1 | fails |
| 7 native N-ext, ends at FE | `VSQADSNPGCLDLVPNDSIFSDGFE` | 0.48 | 13.50 (12.49–14.43) | 2.11–2.19 | NON_CANONICAL 4, A_ONLY 1 | 3 / 0 | 1–2 | fails |
| 8 GS tail | `LVPNDSIFSDGFEGSGSGSGSGSGS` | 0.30 | 16.04 (14.40–17.61) | 2.76–3.91 | none/A_ONLY | 6 / 5 | 0–2 | fails |
| 9 P1 WT20 + P3 tail | `AQGSGTILDDDNRIFIDGFESGNTSAWSSTSP` | 0.76 | 5.44 (5.27–5.69) | 0.57–1.19 | FULL 5/5 | 86 / 83 | 0–1 | docks |
| 10 reversed tail | `LVPNDSIFSDGFEPSTSSWASTNGS` | 0.30 | 19.66 (17.49–21.11) | 14.9–19.3 | A_ONLY 5 | 2 / 1 | 1–3 | fails |
| 11 tail to W20 | `LVPNDSIFSDGFESGNTSAW` | 0.82 | 4.18 (3.93–4.53) | 0.36–0.66 | FULL 5/5 | 66 / 64 | **0, 75, 99, 75, 66** | docks by rule, **clashes in 4/5** |
| 12 GS N-ext, ends at FE | `GSGSGSGSGSGSLVPNDSIFSDGFE` | 0.76 | 5.57 (5.49–5.66) | 2.29–2.38 | NON_CANONICAL 5/5 | 3 / 0 | 0 | partial |

**Job 11 geometry.** In samples 1–4 the closest inter-chain heavy-atom distance is 0.10–0.59 Å. Tag residues 15–20 overlap socket residues 2–8, and the tag W20 side chain is superimposed on the socket W6 side chain (W20–W6 closest atoms 0.10–0.59 Å; in full XM2 the same distance is 12–16 Å). Sample 0 is clash-free (minimum 2.44 Å). AF3's own `has_clash` flag is 0.0 for the clashing samples, so the flag does not catch this. The motif itself is in the XM2 register with a full bridge, but the tail pose is not physical. I therefore do not count job 11 as evidence that the proximal tail is sufficient.

**Job 7 and job 12 poses.** Both end at FE and both are non-canonical at Ca: pos-5 O is about 7 Å from Ca, and the terminal E carboxyl coordinates it. Job 7 is near the XM2 register by RMSD (about 2.15 Å) and keeps the canonical edge H-bonds (m1:B188, m2:A188, m4:B186), but its core ipAE is 13.5 Å. Job 12 has low core ipAE (5.6 Å) and contact score 0.853, but a shifted register (m2:A188, m2:B188, m4:B186, without m1:B188).

**Against the pre-stated readings.**
- *"Job 8 (GS tail) docks. The native tail sequence is not required ..."* **Did not happen.** Job 8 fails, and its Ca is off the socket site in most samples.
- *"Job 8 fails and job 10 (reversed tail) fails, while full XM2 docks. The native tail sequence matters, or the MSA that the native tail recruits matters."* **This pattern holds.** The MSA depths fit it: jobs 8 and 10 have 6 and 2 sequences, job 11 has 66, job 9 has 86 and full XM2 has 115. But the two explanations still cannot be separated, because no job has the native tail with a shallow MSA or a non-native tail with a deep MSA.
- *"Job 10 docks but job 8 fails. Tail composition ... is sufficient."* Did not happen.
- *"Job 11 docks. The proximal tail through W20 is sufficient; the last five residues are dispensable."* Formally job 11 docks, but 4/5 samples clash severely, so this reading is **not supported as a physical result**.
- *"Job 7 (native N-extension, ends at FE) docks, and job 12 (GS N-extension) does not. Upstream native context, not length alone, rescues an FE-terminal tag."* **Contradicted in direction.** Job 7 fails and job 12 is partial, with much better confidence (ipTM 0.76 vs 0.48, core 5.6 vs 13.5 Å). Neither has a canonical bridge. Both have shallow MSAs (3 sequences, 0 covering the motif), so job 12 shows that low core ipAE can occur without MSA depth, but only in a shifted, non-canonical pose.
- *"Jobs 7 and 12 both dock. Length 25 is sufficient and the tail is not needed."* Did not happen.
- *"Jobs 7 and 12 both fail, and job 8 docks."* Did not happen.
- *"Job 9 (native P1 tag + P3 tail) docks. The P3 tail (or its MSA) can rescue the native P1 tag on its own socket; the P1 tag sequence is then not the reason for the P1 failure."* **Holds:** job 9 docks with the XM2 register and FULL 5/5. The native P1 tag `AQGSGTILDDDNRIFIDGFE` fails alone on this socket (Day 2) and on the full socket (Block A). Again the tail and the MSA it brings (86 sequences) are confounded. This is a prediction about AF3 behaviour, and it says the P1 motif can be placed correctly when given the P3 tail.

## Block C: P2 flank swaps, pos-5 = A

Table: [`af3_day6_blockCD_p2_flanks_and_native_tags.tsv`](af3_day6_blockCD_p2_flanks_and_native_tags.tsv).

| Job | Tag | ipTM | Core ipAE, Å | Motif RMSD, Å | Bridge | Outcome |
|---|---|---|---|---|---|---|
| DAFE A (Day 1) | `MPVQLNVAPDIFHDAFEADQ` | 0.44 | 11.38 | 2.2–13.1 | HALF 3 | partial |
| DAFE A (seed 170604) | same | 0.89 | 2.56 | 0.26–0.55 | FULL 5/5 | docks |
| DRFE R15A (Day 3) | `PVQLEVGSPPIFHDAFEADD` | 0.89 | 2.58 | 0.19–0.61 | FULL 3, HALF 2 | docks |
| 13 DAFE D10P | `MPVQLNVAPPIFHDAFEADQ` | 0.89 | 2.51 | 0.23–0.85 | FULL 2, HALF 3 | docks |
| 14 DAFE Q20D | `MPVQLNVAPDIFHDAFEADD` | 0.90 | 2.52 | 0.37–0.47 | FULL 5/5 | docks |
| 15 DRFE(A) D20Q | `PVQLEVGSPPIFHDAFEADQ` | 0.87 | 2.81 | 0.24–0.48 | FULL 3, HALF 2 | docks |
| 16 DRFE(A) P10D | `PVQLEVGSPDIFHDAFEADD` | 0.88 | 2.70 | 0.33–0.73 | FULL 5/5 | docks |
| 17 DAFE N9 swap | `PVQLEVGSPDIFHDAFEADQ` | 0.88 | 2.63 | 0.26–0.77 | FULL 4, HALF 1 | docks |
| 18 DRFE(A) N9 swap | `MPVQLNVAPPIFHDAFEADD` | 0.90 | 2.63 | 0.24–0.56 | FULL 5/5 | docks |

All six swaps are in the DRFE register (m1:B188, m2:A188, m4:A186/B186) with registered contact scores of 0.992–0.998.

**Against the pre-stated readings.**
- *"A segment is causal if swapping it into DAFE makes DAFE dock and swapping it out of DRFE A makes DRFE A fail."* Every swap into DAFE docks, and no swap out of DRFE(A) fails. By the letter of the rule, each segment is sufficient and none is necessary.
- *"No single swap changes the outcome: the scaffold effect needs a combination of segments ..."* This is not what happened either, because the DAFE-side swaps do change the outcome relative to the Day-1 baseline.
- **The baseline is not seed-stable.** The Day-1 DAFE job (0.44) and the seed-170604 replicate (0.89) are the same input. So a DAFE-side swap "making DAFE dock" cannot be separated from a seed that happens to dock DAFE. The Block C result is therefore **uninterpretable as a flank assignment**. What it does show is that every tested A-background chimera can dock in AF3. The Day-1 DAFE result is one of at least two AF3 solutions for that sequence, not a stable property of the DAFE flanks.

## Block D: other native P2 tags

| Job | Tag (motif) | ipTM | Core ipAE, Å | Motif RMSD, Å | Bridge | MSA | Outcome |
|---|---|---|---|---|---|---|---|
| DRFE WP_190973958 (Day 2) | `PVQLEVGSPPIFHDRFEADD` | 0.90 | 2.51 | ≤ 0.55 | FULL 4, HALF 1 | 1 | docks |
| 19 WP_190976567 | `WEFFIDFTIFSDRFESGNAW` (`IFSDRFE`) | 0.88 | 3.10 | 0.40–0.87 | FULL 4, HALF 1 | 1 | docks |
| 20 WP_190974593 | `TAGAYSIRSTDTLFMDRFEF` (`LFMDRFE`) | 0.37 | 17.83 | 11.3–24.6 | none | 2 | fails |
| 21 WP_190976833 | `FALAEIIDVVFSDRFELEGP` (`VFSDRFE`) | 0.89 | 2.62 | 0.57–0.74 | FULL 5/5 | 1 | docks |

Jobs 19 and 21 are in the DRFE register. Job 20 is not in register in any sample, and its Ca leaves the socket site in sample 3.

**Against the pre-stated readings.**
- *"All three dock like DRFE ... DRFE docking is general for native P2 consensus tags ..."* Not all three dock.
- *"None docks: DRFE docking depends on its own flanks."* Not the case either.
- **The outcome is mixed**, which the design says to read by comparing flanks with Block C. Block C cannot assign flanks (see above), so the comparison does not resolve it. DRFE docking is **not unique to one paralog**, but it is **not general** across the three MS-detected R-tags tested. `VFSDRFE` docks, so V at motif position 1 is compatible with docking, which supports the relaxed motif pattern. `LFMDRFE` does not dock in this tag, but L also occurs together with other flank differences, so the L itself is not shown to be the cause. No reversed-tag controls were run for jobs 19 and 21; the design says to run them only if a tag docks, so they are now worth running.

## Block E: P3 W20 and a second native P3 tag

Table: [`af3_day6_blockE_p3_w20.tsv`](af3_day6_blockE_p3_w20.tsv).

| Job | ipTM | Core ipAE, Å (range) | Motif RMSD, Å | Bridge | Registered hb contact score | Tag MSA / covering motif | Outcome |
|---|---|---|---|---|---|---|---|
| native P3 (Day 1) | 0.87 | 2.65 | ≤ 0.22 | FULL 5/5 | 0.987 | 115 / 113 | docks |
| W20A (Day 2) | 0.28 | 19.83 | 5.4–36.3 | HALF 1 | 0.067 | 20 / 19 | fails |
| W20A (seed 170603) | 0.24 | 20.24 | 8.6–33.5 | none | 0.100 | 20 / 19 | fails |
| 22 W20F | 0.40 | 18.43 | 30.1–33.3 | A_ONLY 1 | 0.007 | 47 / 46 | fails |
| 23 W20L | 0.44 | 13.97 (12.89–16.94) | 1.97, 1.89, 2.00, 2.07, 12.14 | HALF 5/5 | 0.687 | 30 / 29 | fails by rule |
| 24 MDA8020153 `TGTGPALFTDGFESGNTASWSATVD` | 0.83 | 3.45 | 0.29–0.59 | FULL 5/5 | 0.967 | 61 / 60 | docks |

**Against the pre-stated readings.**
- *"W20F and W20L dock like native: the collapse is specific to alanine ..."* Did not happen.
- *"W20F docks, W20L fails: an aromatic residue is required."* Did not happen. W20F fails completely: it is out of register in 5/5 samples, and its contact score (0.007) is at the negative-control level.
- *"Both fail like W20A: W20 itself is required ..."* Only partly. W20F fails like W20A. W20L formally fails (mean core 13.97 Å ≥ 13, no FULL bridge), but in 4/5 samples it is in the native register (RMSD 1.9–2.1 Å) with a half bridge and the canonical edge H-bonds, and its contact score is 0.687. That is closer to the Day-2 IF2AA pattern (partial, half bridge, shifted) than to the W20A collapse. So the collapse is **not strictly alanine-specific**, but Trp is not shown to be strictly required either: Leu keeps the pose without confidence. The MSA depth does not order these outcomes cleanly (W20F 47, W20L 30, W20A 20).
- *"Job 24 docks: P3 docking is not specific to one native tag."* **Holds.** The second native tag docks with FULL 5/5 in the native register.

## Block G: seed replicates

Table: [`af3_day6_blockG_seed_replicates.tsv`](af3_day6_blockG_seed_replicates.tsv).

| Content | Seed | ipTM mean (range) | Core ipAE mean (range), Å | Motif RMSD, Å | Bridge | Outcome |
|---|---|---|---|---|---|---|
| DAFE A15G | Day 3, 516164154 | 0.73 (0.71–0.75) | 6.17 (5.48–7.14) | 2.37–2.61 | HALF 5/5 | partial |
| DAFE A15G | 170601 | 0.75 (0.73–0.77) | 5.41 (5.24–5.75) | 2.39–3.02 | HALF 5/5 | docks (core ≤ 6) |
| DAFE A15G | 170602 | 0.71 (0.66–0.73) | 6.59 (6.14–7.09) | 2.36–2.67 | HALF 5/5 | partial |
| DAFE A15G | pooled 15 samples | 0.73 (0.66–0.77) | 6.05 (5.24–7.14) | | | |
| native DAFE | Day 1, 1239760980 | 0.44 (0.31–0.57) | 11.38 (8.27–15.18) | 2.36, 2.21, 2.26, 12.06, 13.09 | HALF 3 | partial |
| native DAFE | 170604 | 0.89 (0.89–0.89) | 2.56 (2.42–2.76) | 0.26–0.55 | FULL 5/5 | docks |
| native DAFE | pooled 10 samples | 0.67 (0.31–0.89) | 6.97 (2.42–15.18) | | | |
| W20A | Day 2, 1744898437 | 0.28 (0.25–0.33) | 19.83 (18.17–21.87) | | HALF 1 | fails |
| W20A | 170603 | 0.24 (0.18–0.29) | 20.24 (18.66–22.01) | | none | fails |

The Day-3 shifted register of A15G (m0:A190, m2:B188; pos-5 O about 7–8 Å from Ca, pos-7 Glu about 2–3 Å) is reproduced in both new seeds, in all 10 samples. The Day-1 DAFE samples 0–2 had this same shifted half-bridge register, and samples 3–4 were undocked. Seed 170604 gives the canonical DRFE register with a full bridge in 5/5.

**Against the pre-stated reading.** *"If DAFE A15G and DAFE stay in their earlier ranges, the Day-3 ordering A < G < R in the DAFE scaffold is seed-stable. If W20A docks in the new seed, the collapse was seed-dependent ... The DAFE replicate also gives the baseline seed spread for Block C."*
- A15G stays in its earlier range. Its between-seed range of means is 0.04 ipTM and 1.18 Å core ipAE.
- **DAFE does not stay in its earlier range.** Its between-seed difference is 0.45 ipTM and 8.8 Å core ipAE. The ordering A < G < R is therefore **not seed-stable**, because in seed 170604 A (0.89) is above G (0.71–0.75) and at the level of R (0.84).
- W20A does not dock in the new seed, so the collapse is not seed-dependent in the two seeds tested.

**What this means for earlier conclusions.**
- **Does not survive as stated: "position 5 acts differently in the two scaffolds" (epistasis), read from DAFE A 0.44 vs A15G 0.73 vs A15R 0.84.** The baseline A itself moves from 0.44 to 0.89 between seeds. A15R was run with one seed only and has not been replicated. What survives is narrower: A15G gives a reproducible shifted half-bridge pose across three seeds, which differs from the canonical full-bridge pose that DAFE reached in one of two seeds. Whether A15R is seed-stable is unknown.
- **Survives:** DRFE-scaffold docking. DRFE and DRFE R15A docked, and all three DRFE(A) flank swaps dock, but each of these is still one seed.
- **Survives:** the W20A collapse on P3 (two seeds, both fail).
- **Survives, with a caveat:** the P1 failure of native tags. Native P1 failed across Day 1, Day 2, Day 5 and now the full socket with 3 and 1 Ca, and several different native P1 tags failed. These are different inputs rather than seed replicates, but they agree. The one P1 rescue (job 9) changes the tag.
- **Weakened in general:** any single-seed AF3 difference of up to about 0.4 ipTM for a borderline complex. Sample spread within one seed underestimates seed spread: the Day-1 DAFE samples spanned 0.31–0.57, and a new seed gave 0.89.

## Remaining confounds

- One seed per job, except the three replicated contents. Block C, Block D and job 9 each rest on one seed.
- Tag MSA depth changes with sequence and cannot be fixed on the Server. In Block B, tail sequence and MSA depth remain confounded. Job 12 is an exception to "deep MSA means docking confidence", but only in a shifted pose.
- Job 11 shows that AF3 confidence scores and its `has_clash` flag can accept sterically impossible models. Clash counts should be checked for every "docking" call.
- Dockerin Ca binding is inferred from sequence, not measured.
- The 1-Ca full-socket jobs cannot be scored for bridges, because the socket site is empty.

## Most decisive next steps

1. **Seed replicates for the key P2 positives**: DAFE A15R, DRFE, DRFE R15A, and the Block D tags WP_190976567 and WP_190976833, plus reversed controls for the two docking Block D tags. Until the seed spread of the positives is known, flank and position-5 conclusions on P2 should be treated as provisional.
2. **Cross-engine check (Boltz-2 or Chai-1) with fixed MSAs** for native P1 vs XM2 on P1 (26–226 and full), W20A/W20F/W20L on P3, and DAFE vs A15G vs A15R on P2. A fixed MSA also separates tail sequence from MSA depth for job 9.
3. **A small binding panel** remains more informative than more AF3 jobs: P3 native and second native tag, P2 DRFE and DAFE, P1 native vs P1 native + P3 tail, each with a reversed control and with Ca²⁺ vs EDTA.
