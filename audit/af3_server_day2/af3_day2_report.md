# AF3 Server Day-2 audit: sharp checks for Conjecture #170 (12 jobs × 5 samples)

Source: `folds_day2_2026_12_29.zip` (SHA-256 `debd7be2fed2e074e0d9a525dc21353ad8c4282cf862729336f4a4fdfef4de07`), 12 jobs × 5 samples = 60 models.
Script: [`scripts/audit_af3_day2.py`](../../scripts/audit_af3_day2.py). It imports [`scripts/audit_af3_day1_5samples_pae.py`](../../scripts/audit_af3_day1_5samples_pae.py) unchanged.
Tables: [`af3_day2_per_job.tsv`](af3_day2_per_job.tsv) (12 Day-2 jobs + 22 Day-1 reference jobs recomputed with the same code), [`af3_day2_per_sample.tsv`](af3_day2_per_sample.tsv) (170 samples), [`af3_day2_input_verification.tsv`](af3_day2_input_verification.tsv).
Figure: [`af3_day2_summary.png`](af3_day2_summary.png).

> AlphaFold Server outputs and values derived from them are subject to the **AlphaFold Server Output Terms of Use (non-commercial use only)**, <https://alphafoldserver.com/output-terms>. Cite Abramson et al., *Nature* 2024, doi:10.1038/s41586-024-07487-w. As on Day 1, the raw mmCIF/JSON outputs are not committed (`*.cif` is git-ignored); only derived tables, the figure and this report are.

Every number below is computed from the mmCIF and JSON files. ipTM is the socket–tag `chain_pair_iptm[0][1]`, the metric used in the Day-1 score tables. ± is the sample standard deviation over the 5 samples. Each job used **one seed** (the Server chose it; seeds differ between jobs) and returned 5 samples, so the spread below is sample spread within one seed, not seed-to-seed spread.

## Bottom line

1. **DRFE (consensus *Wenzhouxiangella* tag, pos-5 = R) came out as Outcome B of the locked prediction.** It forms the full bidentate Ca²⁺ bridge (R15:O + E17:OE1/OE2) in **4/5** samples and a half-bridge (R15:O only, E17:OE2 at 3.21 Å, just outside the unchanged 3.2 Å cutoff) in 1/5. ipTM is 0.90 in all 5 samples, the core ipAE is 2.51 ± 0.05 Å, the core pLDDT is 95.8, and the Ca pLDDT is 96.2 ± 0.4. The pos-5 carbonyl R15:O is a Ca ligand in **5/5** samples (2.46–2.54 Å). So in AF3, G at pos 5 is **not** required for the canonical clamp, and the Day-1 weakness of Pair 2 is specific to the atypical `IFHDAFE` tag (pos-5 A).
2. **The canonical native Pair 1 (+Ca²⁺) does not form the bridge in AF3 (0/5 full, 0/5 half).** NAT_P1_WT20_pCa has ipTM 0.26 ± 0.01, core ipAE 17.83 ± 0.35 Å, tag pLDDT 32.2, and Ca pLDDT 61.1 ± 7.2. In 3/5 samples the tag coordinates Ca through the F19 backbone carbonyl, not through G18:O or E20. The same P1 tag on the P2 socket (Day-1 XS2_pCa) forms the full bridge in 5/5 with ipTM 0.91–0.92. AF3 therefore fails to dock the cognate Pair-1 complex even though it docks this tag canonically elsewhere.
3. **P3 W20A loses the whole interface in AF3, not just the tail.** Compared with Day-1 NAT_P3_WT25_pCa (same NTRIM socket), W20A gives 0/5 full bridges and 1/5 half-bridges. Core ipAE is 19.83 ± 1.44 Å versus 2.65 ± 0.05, tail ipAE is 19.04 ± 1.28 versus 3.64 ± 0.05, and ipTM is 0.28 ± 0.03 versus 0.87. In 4/5 samples the Ca²⁺ ion is not in the canonical socket site at all (it sits at A:D82/D133/D135).
4. **The Day-2 controls behave as negatives.** None of DE2KK ×3, P3 REV, P3 SCR1–3 or P3 IF2AA forms a full bridge. The best control, P3 IF2AA, keeps a parent-register half-bridge (E13 only) in 4/5 samples, with W20 still in the pocket in 4/5, but its ipTM is 0.52 ± 0.07 and its core ipAE is 11.55 ± 1.83 Å. Unlike Day-1 Pair 2, where SCR3 (ipTM 0.79) beat the native (0.57), no Day-2 control beats its native on Pair 3. On Pair 1 the native itself scores at the level of its Day-1 negatives.
5. **The extra job `C170_XS1_P1sock_P2tag_mCa` is the Day-1 leftover** from `protocol/alphafold_server/day1_batch02_plus_negatives.json` (also in `jobs_batch02_natives_cross.json`, `jobs_all.json` and `jobs_seeds_5.json`). Without Ca²⁺, the P2 `IFHDAFE` tag on the P1 socket is placed with low confidence (core ipAE 16.78 ± 1.79 Å, ipTM 0.28–0.47). Its H-bonds (4–7) come from the tag's N-terminal B3–B8, not from the motif register.

## 0. Input verification

All 12 `*_job_request.json` files match the submitted inputs exactly in both protein sequences and ion content ([`af3_day2_input_verification.tsv`](af3_day2_input_verification.tsv)). In every job, all 5 model mmCIFs carry the requested chain A and chain B sequences, and the Ca ion is present exactly when requested.

| job | in `day2_sharp_checks.json` | seed | tag | ion | input files matched |
|---|---|---|---|---|---|
| C170_NAT_P1_WT20_pCa | yes | 22382075 | AQGSGTILDDDNRIFIDGFE | CA×1 | day2 + Day-1 batch files |
| C170_P1_DE2KK_pCa | yes | 1765022961 | AQGSGTILDDDNRIFIKGFK | CA×1 | day2 + mutant batch files |
| C170_P2_DE2KK_pCa | yes | 994354428 | MPVQLNVAPDIFHKAFKADQ | CA×1 | day2 + mutant batch files |
| C170_P2_DRFE_WP190973958_pCa | yes | 860543474 | PVQLEVGSPPIFHDRFEADD | CA×1 | day2 only |
| C170_P3_DE2KK_pCa | yes | 602658931 | LVPNDSIFSKGFKSGNTSAWSSTSP | CA×1 | day2 + mutant batch files |
| C170_P3_IF2AA_pCa | yes | 1017592220 | LVPNDSAASDGFESGNTSAWSSTSP | CA×1 | day2 + mutant batch files |
| C170_P3_REV_pCa | yes | 1162157564 | PSTSSWASTNGSEFGDSFISDNPVL | CA×1 | day2 + mutant batch files |
| C170_P3_SCR1_pCa | yes | 1022093461 | ADPISTDSEVSFGSTNWPSLSNSFG | CA×1 | day2 + mutant batch files |
| C170_P3_SCR2_pCa | yes | 868806979 | LNPWTFSSGSAVSFGTIDENDSSPS | CA×1 | day2 + mutant batch files |
| C170_P3_SCR3_pCa | yes | 1908809559 | SGNITSSFSSPLAPNWSTSDGEFVD | CA×1 | day2 + mutant batch files |
| C170_P3_W20A_pCa | yes | 1744898437 | LVPNDSIFSDGFESGNTSAASSTSP | CA×1 | day2 + mutant batch files |
| C170_XS1_P1sock_P2tag_mCa | **no (extra)** | 1916645022 | MPVQLNVAPDIFHDAFEADQ | none | Day-1 batch files only |

The returned requests are dialect version 3 with `useStructureTemplate: true`. The prepared inputs are version 1. Day-1 requests show the same version 3, so this is the Server's own normalisation, not a change of input.

## Definitions (identical to Day 1)

- **Ca²⁺ ligands:** protein O/N/S atoms < 3.2 Å from the CA ion. **H-bonds:** inter-chain backbone N···O ≤ 3.3 Å, both directions.
- **Canonical site:** motif `IF.D.FE` in chain B. pos-7 is the terminal E and pos-5 is two residues before it. **FULL_BRIDGE** = socket ligands + pos-5 backbone O + pos-7 E:OE1/OE2. **HALF_BRIDGE** = socket ligands + exactly one of the two. **NON_CANONICAL** = socket ligands + other tag ligands. If the motif is absent, any tag ligand counts as NON_CANONICAL.
- **ipAE(S)** = 0.5·(mean PAE[A,S] + mean PAE[S,A]). The Day-1 core is the motif, or the lowest 7-residue window per sample when the motif is absent. Residue pLDDT is the mean over heavy atoms.
- **Clash check** as reported on Day 1: inter-chain heavy-atom pairs < 2.0 Å, the socket disulfide SG–SG distance, and AF3's `has_clash` flag (0.0 in all 60 Day-2 samples).
- **Sanity check:** the Day-1 script rerun on the Day-1 archive reproduces `af3_day1_5samples_pae.tsv` and `af3_day1_5samples_pae_per_sample.tsv` byte-for-byte. The Day-2 script recomputes 22 Day-1 reference jobs, and their classes, full/half counts, core and whole-chain ipAE, Ca pLDDT, H-bond counts, summary ipTM and tag pLDDT match the published Day-1 TSV exactly (0 mismatches).

**Register mapping for controls (thresholds unchanged):**
- **DE2KK** (D→K and E→K) and **IF2AA** (I→A and F→A) keep the parent tag's length and register. Their parent motif window is therefore used: P1 B14–20, P2 B11–17, P3 B7–13. pos-5 and pos-7 are the parent positions. A *parent-register* bridge class applies the same ligand rules at those positions and is reported next to the strict Day-1 class. For DE2KK, pos-7 is K, so the canonical E ligand cannot exist and a full bridge is impossible by construction. The Day-1 caveat already noted this parent-numbering issue for IF2AA.
- **SCR/REV** have no register. The Day-1 core (minimum window) is kept. For the 25-aa P3 tags, the positional windows B7–13 and B14–25 are also reported, matching the native P3 core and tail. For REV, the reversed parent core maps to B13–19 (`EFGDSFI`), and that window is reported too.
- **DRFE** matches `IF.D.FE` directly: motif `IFHDRFE` at B11–17, pos-5 = R15, pos-7 = E17.

## Summary table (Day-2 jobs, plus Day-1 references)

| job | ipTM socket–tag, samples 0–4 (mean ± sd) | H-bonds ≤ 3.3 Å, 0–4 | full bridge | half bridge | Ca classes 0–4 | CA pLDDT mean ± sd | core ipAE mean ± sd (core) |
|---|---|---|---|---|---|---|---|
| **DRFE** P2 sock + `IFHDRFE` | 0.90 ×5 (0.90 ± 0.00) | 5,5,5,5,5 | **4/5** | 1/5 | FULL, FULL, HALF, FULL, FULL | 96.2 ± 0.4 | 2.51 ± 0.05 (`IFHDRFE`@11–17) |
| NAT_P2_WT20_pCa `IFHDAFE` [D1] | 0.56, 0.57, 0.47, 0.31, 0.31 (0.44 ± 0.13) | 4,4,4,1,2 | 0/5 | 3/5 | HALF ×3, A_ONLY ×2 | 88.1 ± 3.0 | 11.38 ± 3.39 |
| XS1_pCa P1 sock + P2 `IFHDAFE` [D1] | 0.43, 0.41, 0.39, 0.34, 0.36 (0.39 ± 0.04) | 4,2,1,4,3 | 0/5 | 5/5 | HALF ×5 | 84.0 ± 1.2 | 13.87 ± 0.77 |
| XS1_mCa P1 sock + P2 `IFHDAFE` [D2 extra] | 0.47, 0.35, 0.35, 0.32, 0.28 (0.35 ± 0.07) | 4,5,5,7,4 | — | — | NO_CA ×5 | — | 16.78 ± 1.79 |
| XS2_pCa P2 sock + P1 `IFIDGFE` [D1] | 0.92, 0.91 ×4 (0.91 ± 0.00) | 9,8,9,7,8 | 5/5 | 0/5 | FULL ×5 | 97.9 ± 0.2 | 2.18 ± 0.08 |
| **NAT_P1_WT20_pCa** | 0.27, 0.27, 0.26, 0.25, 0.26 (0.26 ± 0.01) | 5,2,2,2,3 | **0/5** | 0/5 | NONCAN, A_ONLY, NONCAN, A_ONLY, NONCAN | 61.1 ± 7.2 | 17.83 ± 0.35 (`IFIDGFE`@14–20) |
| NAT_P1_WT20_mCa [D1] | 0.28, 0.30, 0.28, 0.26, 0.25 (0.27 ± 0.02) | 3,8,5,3,4 | — | — | NO_CA ×5 | — | 18.07 ± 1.73 |
| P1_DE2KK_pCa | 0.35, 0.33, 0.32, 0.28, 0.26 (0.31 ± 0.04) | 6,6,2,3,5 | 0/5 | 0/5 | NONCAN, A_ONLY ×4 | 69.3 ± 8.8 | 15.79 ± 1.14 (parent B14–20) |
| P2_DE2KK_pCa | 0.43, 0.41, 0.41, 0.34, 0.29 (0.38 ± 0.06) | 2,5,5,3,3 | 0/5 | 0/5 | NONCAN, A_ONLY ×3, NONCAN | 83.4 ± 1.6 | 16.37 ± 1.98 (parent B11–17) |
| NAT_P3_WT25_pCa [D1] | 0.87 ×5 (0.87 ± 0.00) | 10,10,10,9,10 | 5/5 | 0/5 | FULL ×5 | 96.7 ± 0.4 | 2.65 ± 0.05 (`IFSDGFE`@7–13) |
| **P3_W20A_pCa** | 0.33, 0.28, 0.28, 0.25, 0.25 (0.28 ± 0.03) | 0,3,1,3,1 | **0/5** | 1/5 | A_ONLY, HALF, A_ONLY ×3 | 74.3 ± 9.4 | 19.83 ± 1.44 (`IFSDGFE`@7–13) |
| P3_IF2AA_pCa | 0.58, 0.55, 0.55, 0.54, 0.40 (0.52 ± 0.07) | 6,5,6,5,11 | 0/5 | 4/5 (parent register; Day-1 rule: NONCAN ×5) | NONCAN ×5 | 84.7 ± 3.0 | 11.55 ± 1.83 (parent `AASDGFE`@7–13) |
| P3_DE2KK_pCa | 0.28, 0.24, 0.23, 0.22, 0.19 (0.23 ± 0.03) | 7,7,9,7,7 | 0/5 | 0/5 | A_ONLY ×5 | 57.8 ± 13.8 | 19.02 ± 0.89 (parent B7–13) |
| P3_REV_pCa | 0.38, 0.37, 0.32, 0.29, 0.30 (0.33 ± 0.04) | 3,3,5,0,1 | 0/5 | 0/5 | A_ONLY ×5 | 82.8 ± 1.5 | 17.40 ± 0.87 (min window); positional B7–13 19.60 ± 0.62 |
| P3_SCR1_pCa | 0.36, 0.34, 0.31, 0.29, 0.29 (0.32 ± 0.03) | 3,1,0,2,4 | 0/5 | 0/5 | A_ONLY ×5 | 90.4 ± 2.0 | 17.02 ± 1.10 (min window); positional B7–13 18.96 ± 1.08 |
| P3_SCR2_pCa | 0.28, 0.27, 0.24, 0.21, 0.18 (0.24 ± 0.04) | 4,7,4,6,3 | 0/5 | 0/5 | NONCAN ×2, A_ONLY ×2, NONCAN | 58.1 ± 3.7 | 19.30 ± 1.12 (min window); positional B7–13 20.01 ± 0.78 |
| P3_SCR3_pCa | 0.38, 0.32, 0.31, 0.32, 0.30 (0.33 ± 0.03) | 12,9,10,10,9 | 0/5 | 0/5 | A_ONLY ×4, NONCAN | 62.3 ± 4.1 | 15.93 ± 0.54 (min window); positional B7–13 18.71 ± 0.92 |

## 1. DRFE: which branch of the locked prediction came true

Locked wording (`audit/af3_server_day1/af3_day1_ca_trp_geometry.md`, section 3, locked 2026-12-28):

> **Outcome A (half-bridge, like `DAFE`):** If `C170_P2_DRFE_WP190973958_pCa` lacks the pos-5 backbone carbonyl `R:O` ligand and forms only a half-bridge (`E:OE2` only), then the canonical 6-oxygen Ca²⁺ clamp requires a small residue (`G`) at pos 5 — meaning **no *Wenzhouxiangella* consensus tag forms the canonical clamp**, directly undermining the strongest experimental anchor of #170.
> **Outcome B (full bridge, `R:O` + `E:OE2`):** If `DRFE` forms the full bidentate bridge (consistent with monomeric X-ray `3ZYP`/`8Q2A`, which use `D:O` rather than `G:O` at pos 5), then pos-5 `G` is not required, and Pair 2's Day-1 weakness was specific to the atypical `DAFE` tag (`WP_190975311.1`).

**Result: Outcome B.** The pos-5 carbonyl is present in 5/5 samples, and the full bridge is present in 4/5.

| sample | class | R15:O–Ca (Å) | E17:OE1 / OE2–Ca (Å) | CA pLDDT | socket ligands |
|---|---|---|---|---|---|
| 0 | FULL | 2.47 | 3.81 / 2.95 | 95.85 | G30:O, C33:O, D184:OD1/OD2 |
| 1 | FULL | 2.50 | 4.83 / 2.94 | 95.95 | same |
| 2 | HALF | 2.49 | 5.15 / **3.21** | 96.65 | same |
| 3 | FULL | 2.54 | 4.86 / 2.84 | 96.55 | same |
| 4 | FULL | 2.46 | 2.64 / 3.34 | 96.05 | same |

- **H-bonds and register:** the same 5 backbone H-bonds appear in all 5 samples: A2–B16, A186–B14, A188–B12, B11–A188, B14–A186. Mapped onto motif positions (`IFHDRFE` = B11–17), this is I11→A188, F12↔A188, D14↔A186, F16→A2. Day-1 XS2_pCa (P1 `IFIDGFE`, full bridge) uses the same register shifted by +3: B14→A188, B15↔A188, B17↔A186, B19→A2. Day-1 NAT_P2 `IFHDAFE` uses A2–B16, A188–B12, B12–A188 and A190–B10, a partly different register.
- **Backbone conformation at pos 5:** DRFE R15 ψ = 2.4° (mean) and F16 φ = 64.1°. The full-bridge references are similar: XS2_pCa G18 ψ = 15.3°, F19 φ = 66.7°, and NAT_P3_WT25_pCa G11 ψ = 10.3°, F12 φ = 60.1°. The `DAFE` half-bridge differs: NAT_P2 A15 ψ = −47.1°, F16 φ = −107.7°. So DRFE adopts the backbone conformation of the canonical bridge despite the Arg.
- **Where the R15 side chain sits:** it points away from the ion. The nearest side-chain N (NE/NH1/NH2) is 5.13–6.94 Å from Ca²⁺, and CB is 3.95–4.06 Å away. Its contacts (< 4.5 Å) are A:G30, G31, D185, L197 and T202, next to the Ca ligands G30 and C33. It is not a Ca ligand, and it does not block the carbonyl.
- **Confidence:** ipTM 0.90 ×5. Core ipAE 2.51 ± 0.05 Å (2.46–2.59). Core pLDDT 95.8 ± 0.2. Whole-tag ipAE 8.66 ± 0.24, because the N-terminal flank B1–10 (mean 12.31) and the C-terminal ADD B18–20 (mean 10.86) are less certain. Tag pLDDT is 77.8. Sample 1 has one inter-chain atom pair < 2.0 Å (minimum 1.88 Å), a mild clash. The disulfide is intact (2.05–2.08 Å).
- **Comparison on the same P2 socket:**

| tag on P2 socket | pos 5 | full / half | ipTM mean | core ipAE | H-bonds |
|---|---|---|---|---|---|
| DRFE `IFHDRFE` (Day 2) | R | 4/5 / 1/5 | 0.90 | 2.51 ± 0.05 | 5, same register ×5 |
| NAT_P2 `IFHDAFE` (Day 1) | A | 0/5 / 3/5 | 0.44 | 11.38 ± 3.39 | 4,4,4,1,2 |
| XS2 P1 `IFIDGFE` (Day 1) | G | 5/5 / 0/5 | 0.91 | 2.18 ± 0.08 | 7–9 |
| XM3 P3 `IFSDGFE` (Day 1) | G | 5/5 / 0/5 | 0.89 | 2.81 ± 0.11 | 6–8 |
| P2_DE2KK (Day 2) | A | 0/5 / 0/5 | 0.38 | 16.37 ± 1.98 (parent window) | 2–5 |
| P2_SCR3 (Day 1) | — | 0/5 / 0/5 (NONCAN ×5) | 0.75 | 6.99 ± 0.71 (min window) | 1–5 |

The genomic audit found **no G at pos 5 anywhere in the *Wenzhouxiangella* AB-CW3 proteome** (0 of 3,230 proteins match `.F.DGFE`). Pos-5 R is the consensus (23 of 27 relaxed C-terminal hits). Day 2 shows that AF3 accepts this consensus residue in the canonical clamp. One caveat stays: the only direct MS evidence for an intact C-terminal tag in PXD021036 is on the atypical pos-5 A protein `WP_190975311.1`. The R-class tags are detected, but at much lower abundance.

## 2. NAT_P1_WT20_pCa: does the canonical native Pair 1 form the full bridge?

**No.** There are 0/5 full and 0/5 half bridges.
- Classes: NON_CANONICAL in samples 0, 2 and 4, where the tag ligand is the **F19 backbone O** (2.13, 2.80 and 2.72 Å), plus E20:O in sample 2. Samples 1 and 3 are A_ONLY.
- G18:O is 6.79–15.74 Å from Ca²⁺, and E20:OE is ≥ 3.63 Å away.
- The socket keeps its Ca site (Q28:O, C31:O, D186) in 4/5 samples. In sample 3 the ion is elsewhere (P47, N45, D168).
- ipTM is 0.25–0.27. Core ipAE is 17.83 ± 0.35 Å and core pLDDT is 36.3. Tag pLDDT is 32.2.
- H-bonds are 5, 2, 2, 2, 3 and not in one register. Sample 3 has a clash: A2–B20 N···O at 1.41 Å.
- Adding Ca²⁺ does not change AF3's view of native Pair 1: Day-1 NAT_P1_WT20_mCa had ipTM 0.27 ± 0.02 and core ipAE 18.07 ± 1.73.
- The Day-1 Pair-1 negatives with Ca²⁺ scored ipTM 0.27–0.41 (SCR1–3, REV, IF2AA), so the native +Ca²⁺ Pair 1 is not separated from its negatives.
- Yet the same tag forms the full bridge on the P2 socket (XS2_pCa, 5/5, ipTM 0.91), and the P3 tag forms it on the P1 socket (XM2_pCa, 5/5, core ipAE 5.06). AF3's failure is therefore specific to the cognate Pair-1 combination, not to the P1 tag or the P1 socket alone.

## 3. P3 W20A versus Day-1 native P3 (same NTRIM socket, `C170_NAT_P3_WT25_pCa`)

| metric | NAT_P3_WT25_pCa [D1] | P3_W20A_pCa [D2] | P3_IF2AA_pCa [D2] |
|---|---|---|---|
| full / half bridge | 5/5 / 0 | 0/5 / 1/5 | 0/5 / 4/5 (parent register) |
| ipTM mean ± sd | 0.87 ± 0.00 | 0.28 ± 0.03 | 0.52 ± 0.07 |
| core ipAE B7–13 | 2.65 ± 0.05 | 19.83 ± 1.44 | 11.55 ± 1.83 |
| core pLDDT | 97.8 | 33.8 ± 2.8 | 66.6 ± 9.9 |
| tail ipAE B14–25 | 3.64 ± 0.05 | 19.04 ± 1.28 | 13.40 ± 1.48 |
| tail pLDDT | 96.1 | 38.2 | 61.6 |
| H-bonds ≤ 3.3 Å | 10,10,10,9,10 | 0,3,1,3,1 | 6,5,6,5,11 |
| B20 contacts to socket | 5 ×5 (V19, Q20, D21, M144, F163) | A20: 3,2,2,4,2 (V66, D68, Y76, T89, V86, F18, V19) | W20: 6 ×4 (native pocket + V142), 9 in sample 4 |
| B20 pLDDT | 98.7 | 38.2 | 67.2 |
| Ca site | canonical T2, F5, D161 in 5/5 | canonical in 1/5 (sample 1); A:D82/D133/D135 in 4/5 | canonical in 5/5 |

- In W20A the tag is not docked. Its few H-bonds are off the native register and differ between samples (for example A20–B19 and B21–A18 in sample 1; A91–B13 in sample 3). G11:O is 9.89–29.90 Å from Ca²⁺.
- The only bridge-like sample is sample 1, a half-bridge through E13:OE1/OE2 (2.68/2.49 Å) with G11:O at 9.89 Å.
- AF3 thus treats W20 as required for the whole Pair-3 interface, including the `IFSDGFE` core and the Ca bridge, not only for tail placement. This is a prediction. It is consistent with W20 being a Pair-3 signature: 126/126 Pair-3 motif proteins carry W after `FE`, versus 1/41 in Pair 1 and 2/27 in Pair 2. But it does not measure a binding energy.
- Note that Day-1 NAT_P3_WT25_mCa kept 10 H-bonds and W20 in the pocket in 5/5 while its ipAE rose to 17.34. AF3 confidence and AF3 geometry can diverge for Pair 3 depending on the condition.

## 4. Controls

**DE2KK (charge reversal of the motif D and E):**
- **P1 DE2KK:** 0/5 canonical bridges. ipTM 0.31 ± 0.04, parent-core ipAE 15.79 ± 1.14. Sample 0 has K20:O as a Ca ligand (2.18 Å), which is non-canonical. The native P1 +Ca²⁺ is itself undocked (ipTM 0.26), so this control cannot discriminate on Pair 1.
- **P2 DE2KK:** 0/5 canonical bridges. ipTM 0.38 ± 0.06, parent-core ipAE 16.37 ± 1.98. Non-canonical tag ligands are I11:O and F12:O. Only sample 2 uses the native P2 register (A2–B17, A188–B12, A190–B10, B12–A188, B14–A186). It is weaker than DRFE and than the Day-1 native P2 (half-bridge 3/5).
- **P3 DE2KK:** 0/5, A_ONLY in 5/5. ipTM 0.23 ± 0.03, core ipAE 19.02 ± 0.89, tail ipAE 20.47 ± 0.48. It has 7–9 H-bonds, but they are off-register or mixed, and 3/5 samples have clashes (minimum 1.45–1.84 Å). W20 still touches the native pocket residues in 5/5 (5–7 contacts), but its pLDDT is only 33.6. So W20 pocket contacts alone do not mean a docked tag.

**Five P3 negatives versus native P3:**
- **REV:** A_ONLY ×5, Ca at the alternative A:D82/D133/D135 site in 5/5. ipTM 0.33 ± 0.04. H-bonds 0–5, off the interface edge. Reversed-core (B13–19) ipAE 18.57.
- **SCR1:** A_ONLY ×5, alternative Ca site in 5/5. ipTM 0.32 ± 0.03. H-bonds 0–4.
- **SCR2:** NON_CANONICAL in 3/5 through D18/E19 side chains. ipTM 0.24 ± 0.04. Sample 4 has a severe clash (7 pairs < 2.0 Å, minimum 0.57 Å).
- **SCR3:** A_ONLY in 4/5. It has **9–12 H-bonds**, as many as the native, but ipTM is only 0.33 ± 0.03 and the core ipAE is high. The H-bonds are in a different register (A6–B7/B9, A10–B3, A20–B17, B17–A20, B19–A18), and 4/5 samples clash (minimum 0.94–1.76 Å). As on Day 1, raw H-bond counts without register and clash checks are misleading.
- **IF2AA:** the strongest P3 control. By parent register it is a half-bridge (E13:OE2 at 2.23–2.39 Å, G11:O at 7.95–8.11 Å) in 4/5. It keeps the tail H-bonds A20–B21, B21–A20 and B23–A18 and W20 in the pocket in 4/5. ipTM is 0.52 ± 0.07, core ipAE 11.55 ± 1.83, tail ipAE 13.40 ± 1.48. Sample 4 is different: 11 H-bonds, W20 out of the pocket, D10:OD2 as ligand. The Day-1 rule labels all 5 samples NON_CANONICAL because the motif regex fails. The parent-register view matches the Day-1 caveat for IF2AA mutants.
- **Verdict:** on Pair 3, the native (full bridge 5/5, ipTM 0.87, core ipAE 2.65) is clearly separated from all five negatives and from DE2KK and W20A. No control beats the native. The IF anchor contributes: IF2AA loses the pos-5 carbonyl and most of the core confidence, but keeps the E13 contact and W20 pocket placement in 4/5.

## 5. Extra job: XS1_mCa (P1 socket + P2 `IFHDAFE` tag, no Ca²⁺)

- **Origin:** `C170_XS1_P1sock_P2tag_mCa` is in the Day-1 batch `day1_batch02_plus_negatives.json` but was not among the 29 Day-1 results. Day 1 returned XS1_pCa only. It was most likely left over from the Day-1 quota and run with Day 2.
- **Result:** ipTM 0.47, 0.35, 0.35, 0.32, 0.28 (0.35 ± 0.07). Core ipAE 16.78 ± 1.79 Å (14.06–18.92). Core pLDDT 41.2. Tag pLDDT 40.2.
- **H-bonds:** 4, 5, 5, 7, 4. They involve the tag N-terminus: A190–B6, A192–B3, B3–A192, B5–A190, and B8–A188 in 3/5. This is not the motif register (motif B11–17). Day-1 XS1_pCa instead used B14–A188 in several samples, with a half-bridge in 5/5.
- **Comparison with XS1_pCa (Day 1):** ipTM 0.39 ± 0.04, core ipAE 13.87 ± 0.77, half-bridge 5/5. Removing Ca²⁺ lowers the core confidence modestly and moves the contacts to the tag's N-terminal part. Neither condition gives a confident complex.
- Samples 1–3 have mild clashes (1–2 pairs, minimum 1.84–1.98 Å). The disulfide is intact (1.92–2.06 Å).

## Interpretation (truth-seeking)

**What AF3 scored**
- DRFE: canonical full bridge in 4/5, pos-5 carbonyl engaged in 5/5, ipTM 0.90.
- Native P1 +Ca²⁺: no docking.
- P3 W20A: no docking.
- P3 controls: all below native.
- XS1_mCa: low confidence.

**What that implies**
- The Day-1 rule "full bridge only with pos-5 G" does not hold as a chemical requirement in AF3. Arg at pos 5 supports the same bridge and the same backbone conformation. The Day-1 pattern reflected the residues tested (G versus A), not a requirement for glycine. Pair 2's consensus tag is therefore compatible with the Ca²⁺-clamp model as AF3 renders it. The locked Outcome A, which would have meant that no *Wenzhouxiangella* consensus tag forms the clamp, did not occur.
- AF3 does not reproduce the cognate Pair-1 complex, although the Pair-1 tag is canonical (`IFIDGFE`) and docks canonically on the P2 socket. The Pair-1 socket also accepts the P3 tag (XM2). So AF3's Pair-1 failure is not evidence that Pair 1 lacks the clamp. It is a failure of this predictor on this combination, possibly because the socket conformation or the tag's N-terminal part is modelled differently.
- For Pair 3, AF3 makes the interface strongly dependent on W20. This fits the Trp-reciprocity idea, but a single point mutation abolishing the whole predicted complex, including Ca placement, is a large effect for one side chain. It needs an orthogonal check.

**Evidence independent of the predictor**
- There is no pos-5 G in the *Wenzhouxiangella* proteome, and R is the consensus.
- Genomic co-occurrence of sockets and tags, C-terminal motif enrichment, and Trp reciprocity.
- The intact mature tag in PXD021036, which is directly observed only for the atypical pos-5 A protein.

None of the AF3 results is experimental proof of binding or non-binding.

**Controls versus natives**
- On Day 2, controls do not beat natives on Pair 3.
- On Pair 1, the native +Ca²⁺ scores like its negatives, which again limits what AF3 ipTM can say about Pair 1 specificity.
- Day-1 Pair 2 had SCR3 and REV scoring above the native `IFHDAFE`. DRFE now scores 0.90 on the same socket, above Day-1 P2_SCR3 (0.75) and P2_REV (0.70 / 0.51). Within AF3, the consensus Pair-2 tag is the better-scoring native.

**Uncertainty**
- One seed per job, 5 samples. DRFE is uniform (ipTM 0.90 ×5). The Day-1 P2_REV rerun differed by 0.19 in ipTM between seeds, so seed spread of that order cannot be excluded for any Day-2 job.
- Sample 2 of DRFE misses the E ligand by 0.01 Å (3.21 versus < 3.2). The threshold was not moved.

**Protocol gates, as context only**
- Day 1 was NO-GO at Stop-Gate 2 on AF3. Day 2 does not by itself change a gate decision, because the protocol also asks for ≥ 5 seeds and agreement with Boltz-2 or Chai-1. Scientifically, Day 2 removes the pos-5 G objection for Pair 2 and adds two AF3 failures (native P1 +Ca²⁺, P3 W20A) that need orthogonal tests.

## Next tests that best separate the competing explanations

1. **Pos-5 swap series on one backbone, on the P2 socket, +Ca²⁺:** DRFE with R15G and R15A, and `IFHDAFE` with A15R (plus A15G), 5 seeds each if quota allows. This separates the effect of the pos-5 residue from the rest of the tag sequence (DRFE differs from `IFHDAFE` at pos 3 and in its flanks). If R15G stays full and A15R gains the full bridge, pos 5 acts through backbone geometry or side-chain size. If A15R stays half, the difference lies elsewhere in the tag.
2. **Native Pair 1 +Ca²⁺ with other engines and seeds:** Boltz-2 and Chai-1 with Ca²⁺, plus AF3 with ≥ 5 seeds, and the planned apo/holo MD of the P1 socket starting from the XS2-like canonical pose. This decides whether native Pair 1 fails only in AF3 or is genuinely hard to dock. Also run DRFE without Ca²⁺ to see whether its register depends on the ion.
3. **P3 W20A orthogonally:** W20A versus WT in the planned OpenMM MD (holo, 100 ns), and W20A in Boltz-2/Chai-1. If MD keeps the W20A core docked with the Ca bridge, AF3's all-or-nothing loss is a predictor effect. If MD also loses the core, W20 is a real anchor of the Pair-3 complex.
