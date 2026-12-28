# AF3 Server Day-1: all 5 samples (model_0..4) + PAE audit, 29 jobs

Source: `folds_2026_12_28_10_42.zip` (29 jobs × 5 samples = 145 models). Script: `scripts/audit_af3_day1_5samples_pae.py`.
Tables: `af3_day1_5samples_pae.tsv` (one row per job) and `af3_day1_5samples_pae_per_sample.tsv` (one row per sample, with every Ca ligand and H-bond pair).
Every value below was computed from the mmCIF / `full_data_*.json` files. Nothing was committed or pushed.

## Definitions

- **Ca²⁺ ligands:** protein O/N/S atoms at distance **< 3.2 Å** from the CA ion.
- **Canonical tag site:** the motif `IF.D.FE` in chain B (this matches IFIDGFE, IFSDGFE and IFHDAFE). Position 7 is the motif's terminal E, and position 5 is two residues before it (G in GxE, A in AxE).
- **FULL_BRIDGE:** socket ligands, plus the tag's position-5 backbone `O`, plus the tag's position-7 `E:OE1/OE2`.
- **HALF_BRIDGE:** socket ligands, plus exactly one of those two tag ligands.
- **NON_CANONICAL:** socket ligands, plus tag ligands that include neither canonical ligand. If the motif is absent (scrambles, reversed tags, IF→AA), the canonical site is undefined, so any tag ligand counts as NON_CANONICAL.
- **any_bridge** = FULL + HALF.
- **Residue pLDDT** is the mean over the residue's heavy atoms. This matches the earlier Day-1 report (for example, XM2 W20 = 42.1).
- **H-bonds:** backbone N···O, counted in both directions. `scripts/analyse_interchain_hbonds.py` uses **≤ 3.3 Å**, not the 3.5 Å quoted in the task, so 3.3 Å is the primary cutoff here and it reproduces the published Day-1 counts exactly (NAT_P3 10, XS2 9, XM3 7, NAT_P2 4, P2_SCR3 4 …). Counts at ≤ 3.5 Å are also in the TSV.
- **ipAE(S)** = 0.5·(mean PAE[A,S] + mean PAE[S,A]), in Å. The core is the 7-residue motif. For tags without the motif, the core is the lowest-scoring 7-residue window of chain B, chosen per sample.
- **W20 contacts** = the number of chain-A residues with any heavy atom < 4.5 Å from B:W20. This matches the earlier `contacts_A`.
- **±** is the sample standard deviation (ddof = 1) over the 5 samples. model_0 is the top-ranked sample in all 29 jobs.

## Bottom line

1. **The full Ca²⁺ bridge is stable in 5/5 samples in every Ca²⁺-containing complex whose tag carries `IFxDGFE` with G at position 5.** These are NAT_P3_WT25_pCa, NAT_P3_MAT_WT25_pCa, XS2_pCa, XM3_pCa and **XM2_pCa**. Three of the four unique complexes (XS2, XM3, XM2) are cross-species mismatches. So the bridge follows the motif class, not the cognate partner, and this holds across all samples, not just the best one.
2. **The Pair-2 `IFHDAFE` tag (A at position 5) never forms a full bridge (0/5).** NAT_P2_WT20_pCa gives a half-bridge (E17 only) in 3/5 samples and is A_ONLY in 2/5. XS1_pCa gives a half-bridge in 5/5. NAT_P2_MAT_MS36_pCa gives a half-bridge in 1/5 and is A_ONLY in 4/5.
3. **No scramble, reversed tag, IF→AA mutant or XM1 sample forms a canonical bridge (0/5 full, 0/5 half).** P2_SCR3 is NON_CANONICAL in 5/5 through B:D8:OD1/OD2, even though its CA pLDDT is high (91.79 ± 0.46).
4. **PAE separates the core from the tail in the 25-aa P3 tag.** In NAT_P3_pCa (WT25 and MAT), both the core and the tail are confidently placed. In XM2_pCa and XM3_pCa the core is confident but the tail (B14–25, including W20) is not. The tail ipAE is 19.90 ± 0.20 in XM2_pCa and 15.33 ± 0.18 in XM3_pCa, against 3.64 ± 0.05 in NAT_P3_WT25_pCa.
5. **W20 in XM3_pCa is mostly solvent-exposed, but not with zero contacts in every sample.** It has 0 socket contacts in 3/5 samples and 1 contact in 2/5 (B:W20–A:S50 in sample 1, B:W20–A:R5 in sample 4). Its pLDDT is 46.3 ± 1.2, and the W6–W20 ring distance is 10.44–17.20 Å.
6. **W20 in XM2_pCa is uncertain in 5/5 samples, and it is not ejected.** It contacts 5–8 socket residues in every sample (median 7), but its pLDDT is 39.6 ± 1.9 and the W6–W20 ring distance is 14.22–16.25 Å. Its partners (A:P19/P20, G17/G18, G29/G30, C31, R26) are not the W6 pocket.
7. **Without Ca²⁺, XM2_mCa is physically implausible in 3/5 samples.** Samples 1, 3 and 4 have severe inter-chain clashes: 24, 75 and 91 atom pairs below 2.0 Å, with minimum distances of 0.75, 0.52 and 0.29 Å. W20 overlaps the W6 ring (ring distances 1.20, 0.57 and 0.74 Å). Their H-bond counts are inflated to 21, 25 and 29. Sample 2 has a broken disulfide (C1–C31 = 19.83 Å). The XM2_mCa H-bond and contact numbers should not be read as binding.
8. **Ca²⁺ changes confidence far more than geometry in NAT_P3_WT25.** Without Ca²⁺, NAT_P3_WT25_mCa still has 10 H-bonds in 5/5 samples and W20 in the pocket (5 contacts in 5/5). Yet its ipAE is high: core 17.34 ± 1.19 and tail 18.18 ± 1.02, against 2.65 and 3.64 with Ca²⁺. The MAT construct does not show this drop: NAT_P3_MAT_WT25_mCa has core ipAE 2.19 ± 0.02 and tail 2.65 ± 0.02. So the Ca dependence of AF3 confidence for Pair 3 is construct-dependent.

## 1. Ca²⁺ bridge across 5 samples

| job | full bridge | half | non-canonical | A_ONLY | classes (samples 0–4) | CA pLDDT mean ± sd |
|---|---|---|---|---|---|---|
| nat_p3_wt25_pca | **5/5** | 0/5 | 0/5 | 0/5 | FULL ×5 | 96.73 ± 0.41 |
| nat_p3_mat_wt25_pca | **5/5** | 0/5 | 0/5 | 0/5 | FULL ×5 | 98.23 ± 0.11 |
| xs2_p2sock_p1tag_pca | **5/5** | 0/5 | 0/5 | 0/5 | FULL ×5 | 97.92 ± 0.19 |
| xm3_p2sock_p3tag_pca | **5/5** | 0/5 | 0/5 | 0/5 | FULL ×5 | 96.02 ± 0.74 |
| xm2_p1sock_p3tag_pca | **5/5** | 0/5 | 0/5 | 0/5 | FULL ×5 | 89.05 ± 0.93 |
| nat_p2_wt20_pca | 0/5 | 3/5 | 0/5 | 2/5 | HALF, HALF, HALF, A_ONLY, A_ONLY | 88.09 ± 3.04 |
| xs1_p1sock_p2tag_pca | 0/5 | 5/5 | 0/5 | 0/5 | HALF ×5 | 84.04 ± 1.23 |
| nat_p2_mat_ms36_pca | 0/5 | 1/5 | 0/5 | 4/5 | HALF, A_ONLY ×4 | 83.00 ± 0.69 |
| p2_scr3_pca | 0/5 | 0/5 | 5/5 | 0/5 | NONCAN ×5 (B:D8) | 91.79 ± 0.46 |
| xm1_p3sock_p1tag_pca | 0/5 | 0/5 | 0/5 | 5/5 | A_ONLY ×5 | 89.01 ± 3.96 |
| p2_rev_pca / p2_rev_pca_2 | 0/5 | 0/5 | 0/5 | 5/5 | A_ONLY ×5 | 85.19 ± 4.36 / 81.81 ± 1.04 |
| p2_if2aa_pca | 0/5 | 0/5 | 4/5 | 1/5 | A_ONLY, NONCAN ×4 | 85.66 ± 0.94 |
| p2_scr1_pca | 0/5 | 0/5 | 4/5 | 1/5 | NONCAN, NONCAN, A_ONLY, NONCAN, NONCAN | 81.97 ± 1.85 |
| p2_scr2_pca | 0/5 | 0/5 | 2/5 | 2/5 | B_ONLY, A_ONLY, A_ONLY, NONCAN, NONCAN | 80.83 ± 8.03 |
| p1_if2aa_pca | 0/5 | 0/5 | 3/5 | 2/5 | NONCAN, A_ONLY, NONCAN, A_ONLY, NONCAN | 77.55 ± 5.89 |
| p1_rev_pca | 0/5 | 0/5 | 4/5 | 1/5 | A_ONLY, NONCAN ×4 | 67.05 ± 4.13 |
| p1_scr1_pca | 0/5 | 0/5 | 4/5 | 1/5 | NONCAN, NONCAN, A_ONLY, NONCAN, NONCAN | 67.97 ± 4.96 |
| p1_scr2_pca | 0/5 | 0/5 | 1/5 | 4/5 | A_ONLY ×4, NONCAN | 60.37 ± 4.58 |
| p1_scr3_pca | 0/5 | 0/5 | 1/5 | 4/5 | A_ONLY, NONCAN, A_ONLY ×3 | 58.55 ± 20.16 |

The 9 mCa jobs have no Ca ion (NO_CA in 5/5).

Ligand details for the full bridges (all 5 samples, tag side): G:O and E:OE1/OE2 are both within 3.2 Å in every sample. In XM2_pCa, B:G11:O is 2.60–2.65 Å and B:E13:OE2 is 2.17–2.31 Å. In XS2_pCa, sample 2 uses E:OE1 (2.80 Å) instead of OE2.

Caveat on the IF→AA mutants: the motif regex does not match them, so their canonical site is undefined by the rule above.
- P2_IF2AA keeps E at B17. Sample 2 has B:E17:OE2 at 2.18 Å, which is the canonical Glu position of the parent tag, without A15:O. By parent-tag numbering that would be a half-bridge, but it is labelled NON_CANONICAL here.
- P1_IF2AA sample 2 has B:G18:O at 3.15 Å, the parent position-5 carbonyl, without E20. By parent numbering that would also be a half-bridge.

Neither changes the conclusion: no mutant reaches a full bridge in any sample.

## 2. Trp geometry across 5 samples (jobs with B:W20 = Trp)

| job | W20 contacts to A, samples 0–4 (min/median/max) | W20 pLDDT mean ± sd | A:W6 pLDDT mean | W6–W20 ring min distance, samples 0–4 (min over 5) | disulfide, samples 0–4 |
|---|---|---|---|---|---|
| nat_p3_wt25_pca | 5,5,5,5,5 (5/5/5) | 98.7 ± 0.0 | — (G6) | — | — |
| nat_p3_wt25_mca | 5,5,5,5,5 (5/5/5) | 78.0 ± 2.5 | — (G6) | — | — |
| nat_p3_mat_wt25_pca | 5,5,5,5,5 (5/5/5) | 98.9 ± 0.0 | — | — | — |
| nat_p3_mat_wt25_mca | 5,5,5,5,5 (5/5/5) | 98.8 ± 0.0 | — | — | — |
| xm2_p1sock_p3tag_pca | 6,5,8,8,7 (5/7/8) | 39.6 ± 1.9 | 94.2 | 14.71, 15.82, 14.22, 15.32, 16.25 (14.22) | C1–C31: 2.02, 1.97, 1.98, 2.01, 2.00 |
| xm2_p1sock_p3tag_mca | 8,11,6,11,12 (6/11/12) | 39.0 ± 5.3 | 67.7 | 5.74, **1.20**, 17.75, **0.57**, **0.74** (0.57) | C1–C31: 1.97, 1.93, **19.83**, 1.88, 1.95 |
| xm3_p2sock_p3tag_pca | 0,1,0,0,1 (0/0/1) | 46.3 ± 1.2 | 97.9 | 17.20, 11.58, 15.85, 14.15, 10.44 (10.44) | C1–C33: 2.03, 2.03, 2.05, 2.02, 2.05 |
| xm3_p2sock_p3tag_mca | 3,4,0,0,5 (0/3/5) | 38.8 ± 3.5 | 97.1 | 9.59, 9.17, 22.09, 20.30, 14.07 (9.17) | C1–C33: 2.07, 2.01, 2.03, 2.06, 2.03 |

- In NAT_P3 (WT25 and MAT, with or without Ca²⁺), W20 contacts the same five socket residues in all 5 samples: V/Q/D at the N-terminal strand, M, and F.
- In XM3_mCa, W20 touches 3–5 socket residues in 3/5 samples, but at varying places (A185–187; A4–7 including W6; A30–32/185/197). Its pLDDT stays at 34–43, so its placement is not reproducible.
- In XM2_pCa, sample 2 has 5 inter-chain atom pairs below 2.0 Å (minimum 1.53 Å), a mild clash.

## 3. Inter-chain PAE, Pair-3 25-aa tag: core (B7–13, IFSDGFE) vs tail (B14–25)

| job | ipAE core mean ± sd (samples 0–4) | ipAE tail mean ± sd (samples 0–4) | core pLDDT mean | tail pLDDT mean |
|---|---|---|---|---|
| nat_p3_mat_wt25_pca | 1.98 ± 0.04 (1.95, 1.97, 1.98, 1.97, 2.04) | 2.49 ± 0.08 (2.41, 2.45, 2.58, 2.43, 2.58) | 98.3 | 98.0 |
| nat_p3_mat_wt25_mca | 2.19 ± 0.02 (2.16, 2.22, 2.18, 2.20, 2.20) | 2.65 ± 0.02 (2.64, 2.68, 2.64, 2.65, 2.63) | 97.3 | 97.0 |
| nat_p3_wt25_pca | 2.65 ± 0.05 (2.70, 2.59, 2.64, 2.62, 2.70) | 3.64 ± 0.05 (3.65, 3.57, 3.62, 3.64, 3.71) | 97.8 | 96.1 |
| nat_p3_wt25_mca | 17.34 ± 1.19 (15.50, 17.42, 17.55, 17.43, 18.81) | 18.18 ± 1.02 (16.62, 18.13, 18.43, 18.23, 19.47) | 79.2 | 75.7 |
| xm3_p2sock_p3tag_pca | 2.81 ± 0.11 (2.71, 2.75, 3.00, 2.77, 2.81) | 15.33 ± 0.18 (15.30, 15.31, 15.20, 15.23, 15.64) | 96.3 | 53.3 |
| xm3_p2sock_p3tag_mca | 3.63 ± 0.09 (3.47, 3.64, 3.65, 3.69, 3.69) | 18.87 ± 1.14 (17.73, 19.23, 20.19, 19.56, 17.64) | 93.5 | 44.8 |
| xm2_p1sock_p3tag_pca | 5.06 ± 0.21 (4.84, 4.85, 5.16, 5.15, 5.31) | 19.90 ± 0.20 (20.20, 19.73, 19.73, 19.86, 19.97) | 90.5 | 46.8 |
| xm2_p1sock_p3tag_mca | 13.64 ± 2.06 (10.42, 12.84, 14.53, 14.88, 15.55) | 21.76 ± 2.03 (21.98, 22.25, 18.26, 23.07, 23.26) | 63.2 | 40.3 |

The whole-chain ipAE of XM2 and XM3 sits between the core and tail values because it averages them: XM3_pCa 10.75 ± 0.19, XM2_pCa 14.43 ± 0.13. The core/tail split is what shows that the high ipTM of XM2 and XM3 comes from the docked `IFSDGFE` core while the W20 tail is unplaced.

## 4. All 29 jobs

| job | tag | Ca class (samples 0–4) | full | any bridge | CA pLDDT mean ± sd | H-bonds ≤ 3.3 Å (0–4) | ipAE whole mean ± sd | ipAE core mean ± sd | core |
|---|---|---|---|---|---|---|---|---|---|
| nat_p1_wt20_mca | AQGSGTILDDDNRIFIDGFE | noCa ×5 | 0/5 | 0/5 | — | 3,8,5,3,4 | 19.56 ± 0.54 | 18.07 ± 1.73 | IFIDGFE@14-20 |
| nat_p2_mat_ms36_mca | SAFCVLSNDPERPVTLMPVQLNVAPDIFHDAFEADQ | noCa ×5 | 0/5 | 0/5 | — | 4,5,4,2,4 | 21.39 ± 0.36 | 22.25 ± 1.99 | IFHDAFE@27-33 |
| nat_p2_mat_ms36_pca | SAFCVLSNDPERPVTLMPVQLNVAPDIFHDAFEADQ | HALF, A_ONLY ×4 | 0/5 | 1/5 | 83.00 ± 0.69 | 13,3,7,5,5 | 19.23 ± 0.31 | 16.91 ± 1.68 | IFHDAFE@27-33 |
| nat_p2_wt20_mca | MPVQLNVAPDIFHDAFEADQ | noCa ×5 | 0/5 | 0/5 | — | 2,4,6,4,0 | 17.81 ± 1.98 | 12.97 ± 2.68 | IFHDAFE@11-17 |
| nat_p2_wt20_pca | MPVQLNVAPDIFHDAFEADQ | HALF ×3, A_ONLY ×2 | 0/5 | 3/5 | 88.09 ± 3.04 | 4,4,4,1,2 | 15.95 ± 2.56 | 11.38 ± 3.39 | IFHDAFE@11-17 |
| nat_p3_mat_wt25_mca | LVPNDSIFSDGFESGNTSAWSSTSP | noCa ×5 | 0/5 | 0/5 | — | 10,9,10,10,10 | 4.65 ± 0.05 | 2.19 ± 0.02 | IFSDGFE@7-13 |
| nat_p3_mat_wt25_pca | LVPNDSIFSDGFESGNTSAWSSTSP | FULL ×5 | 5/5 | 5/5 | 98.23 ± 0.11 | 10,10,10,10,10 | 4.39 ± 0.08 | 1.98 ± 0.04 | IFSDGFE@7-13 |
| nat_p3_wt25_mca | LVPNDSIFSDGFESGNTSAWSSTSP | noCa ×5 | 0/5 | 0/5 | — | 10,10,10,10,10 | 19.09 ± 1.07 | 17.34 ± 1.19 | IFSDGFE@7-13 |
| nat_p3_wt25_pca | LVPNDSIFSDGFESGNTSAWSSTSP | FULL ×5 | 5/5 | 5/5 | 96.73 ± 0.41 | 10,10,10,9,10 | 5.39 ± 0.09 | 2.65 ± 0.05 | IFSDGFE@7-13 |
| p1_if2aa_pca | AQGSGTILDDDNRAAIDGFE | NONCAN, A_ONLY, NONCAN, A_ONLY, NONCAN | 0/5 | 0/5 | 77.55 ± 5.89 | 0,5,6,10,4 | 16.92 ± 1.00 | 12.81 ± 1.83 | none (min window) |
| p1_rev_pca | EFGDIFIRNDDDLITGSGQA | A_ONLY, NONCAN ×4 | 0/5 | 0/5 | 67.05 ± 4.13 | 4,7,4,5,3 | 18.10 ± 0.87 | 15.11 ± 1.75 | none (min window) |
| p1_scr1_pca | DDGLGQNRFIDAITEDGISF | NONCAN, NONCAN, A_ONLY, NONCAN, NONCAN | 0/5 | 0/5 | 67.97 ± 4.96 | 6,7,4,4,3 | 19.83 ± 0.81 | 18.09 ± 0.43 | none (min window) |
| p1_scr2_pca | RDDSFDTNDIEQFGAGILGI | A_ONLY ×4, NONCAN | 0/5 | 0/5 | 60.37 ± 4.58 | 7,5,4,6,2 | 19.35 ± 0.72 | 17.66 ± 1.05 | none (min window) |
| p1_scr3_pca | DTDDFEFGINQSGDILGAIR | A_ONLY, NONCAN, A_ONLY ×3 | 0/5 | 0/5 | 58.55 ± 20.16 | 5,5,3,3,0 | 19.20 ± 0.73 | 17.74 ± 0.61 | none (min window) |
| p2_if2aa_pca | MPVQLNVAPDAAHDAFEADQ | A_ONLY, NONCAN ×4 | 0/5 | 0/5 | 85.66 ± 0.94 | 2,6,0,0,5 | 17.59 ± 0.57 | 14.44 ± 1.23 | none (min window) |
| p2_rev_pca | QDAEFADHFIDPAVNLQVPM | A_ONLY ×5 | 0/5 | 0/5 | 85.19 ± 4.36 | 4,2,3,3,4 | 13.69 ± 3.07 | 10.10 ± 3.54 | none (min window) |
| p2_rev_pca_2 | QDAEFADHFIDPAVNLQVPM | A_ONLY ×5 | 0/5 | 0/5 | 81.81 ± 1.04 | 2,3,1,1,3 | 15.78 ± 1.48 | 12.24 ± 1.72 | none (min window) |
| p2_scr1_pca | APLPFVFEIDNQVAHAMQDD | NONCAN, NONCAN, A_ONLY, NONCAN, NONCAN | 0/5 | 0/5 | 81.97 ± 1.85 | 4,3,3,4,5 | 16.17 ± 0.76 | 12.98 ± 1.10 | none (min window) |
| p2_scr2_pca | LQADPQIAPMVFADNVFHED | B_ONLY, A_ONLY, A_ONLY, NONCAN, NONCAN | 0/5 | 0/5 | 80.83 ± 8.03 | 1,5,3,4,3 | 16.84 ± 1.02 | 13.99 ± 1.36 | none (min window) |
| p2_scr3_pca | NIMQPFQDPFDDLAAHAVVE | NONCAN ×5 | 0/5 | 0/5 | 91.79 ± 0.46 | 4,4,1,3,5 | 12.49 ± 0.43 | 6.99 ± 0.71 | none (min window) |
| xm1_p3sock_p1tag_mca | AQGSGTILDDDNRIFIDGFE | noCa ×5 | 0/5 | 0/5 | — | 2,2,3,0,2 | 18.50 ± 0.33 | 17.97 ± 0.28 | IFIDGFE@14-20 |
| xm1_p3sock_p1tag_pca | AQGSGTILDDDNRIFIDGFE | A_ONLY ×5 | 0/5 | 0/5 | 89.01 ± 3.96 | 3,1,0,4,3 | 17.16 ± 1.68 | 17.29 ± 1.28 | IFIDGFE@14-20 |
| xm2_p1sock_p3tag_mca | LVPNDSIFSDGFESGNTSAWSSTSP | noCa ×5 | 0/5 | 0/5 | — | 8,21,10,25,29 | 19.45 ± 1.39 | 13.64 ± 2.06 | IFSDGFE@7-13 |
| xm2_p1sock_p3tag_pca | LVPNDSIFSDGFESGNTSAWSSTSP | FULL ×5 | 5/5 | 5/5 | 89.05 ± 0.93 | 7,10,6,7,7 | 14.43 ± 0.13 | 5.06 ± 0.21 | IFSDGFE@7-13 |
| xm3_p2sock_p3tag_mca | LVPNDSIFSDGFESGNTSAWSSTSP | noCa ×5 | 0/5 | 0/5 | — | 6,8,6,6,8 | 12.84 ± 0.55 | 3.63 ± 0.09 | IFSDGFE@7-13 |
| xm3_p2sock_p3tag_pca | LVPNDSIFSDGFESGNTSAWSSTSP | FULL ×5 | 5/5 | 5/5 | 96.02 ± 0.74 | 7,8,8,6,8 | 10.75 ± 0.19 | 2.81 ± 0.11 | IFSDGFE@7-13 |
| xs1_p1sock_p2tag_pca | MPVQLNVAPDIFHDAFEADQ | HALF ×5 | 0/5 | 5/5 | 84.04 ± 1.23 | 4,2,1,4,3 | 18.63 ± 0.29 | 13.87 ± 0.77 | IFHDAFE@11-17 |
| xs2_p2sock_p1tag_mca | AQGSGTILDDDNRIFIDGFE | noCa ×5 | 0/5 | 0/5 | — | 8,8,8,7,10 | 9.92 ± 0.69 | 2.64 ± 0.06 | IFIDGFE@14-20 |
| xs2_p2sock_p1tag_pca | AQGSGTILDDDNRIFIDGFE | FULL ×5 | 5/5 | 5/5 | 97.92 ± 0.19 | 9,8,9,7,8 | 8.88 ± 0.25 | 2.18 ± 0.08 | IFIDGFE@14-20 |

For tags without the motif, "ipAE core" is the lowest 7-residue window, chosen per sample. The window used in each sample is in `core_window_0to4` in the TSV. This minimum is optimistically biased, so compare it with motif cores only with that caveat. Even so, P2_SCR3's best window (6.99 ± 0.71) is well above the canonical cores of XS2_pCa (2.18) and NAT_P3_WT25_pCa (2.65).

## Interpretation (truth-seeking)

- Across all 5 samples, the Day-1 picture holds. The canonical Ca²⁺ bridge (position-5 carbonyl plus E) is reproduced in 5/5 samples whenever the tag has G at position 5 of `IFxDGFE`, including on foreign sockets (XS2, XM2, XM3). It is never formed by the Pair-2 `DAFE` tag, by mutants, or by scrambled or reversed tags.
- AF3 therefore supports a **motif-class** recognition rule for the Ca²⁺ clamp. It does **not** show partner specificity: the cognate and non-cognate sockets give the same bridge.
- The Trp–Trp steric-exclusion story is supported for XM3_pCa, where W20 is solvent-exposed in 5/5 samples, though 2/5 samples keep one incidental contact. For XM2_pCa, W20 is unplaced or uncertain in 5/5 samples, not ejected. The XM2_mCa models are largely clashed and should be excluded from structural interpretation.
- The pre-registered DRFE Day-2 test is still the decisive check on whether position-5 G is required.
