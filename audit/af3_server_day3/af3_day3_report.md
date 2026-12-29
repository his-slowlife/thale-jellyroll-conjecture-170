# AlphaFold 3 Server, Day 3: position-5 swaps on the Pair-2 socket, and the Pair-1 diagnosis jobs (29 Dec 2026)

> AlphaFold Server outputs are governed by the **AlphaFold Server Output Terms of Use (non-commercial)** and are not covered by the repository's open license. Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).

## Bottom line

1. **Position 5 and the rest of the tag interact; neither one alone decides docking.** On the DRFE scaffold (`PVQLEVGSPP...ADD`), A, R and G at position 5 all dock: mean ipTM 0.89, 0.90 and 0.87, core ipAE 2.6-2.8 Å, and the motif sits within 0.2-0.7 Å of the Day-2 DRFE pose. On the DAFE scaffold (`MPVQLNVAPD...ADQ`), the same three residues give very different results: A 0.44 (Day 1, samples 0.31-0.57), G 0.73 and R 0.84. With R, the DAFE motif lands in the DRFE register (1.25-1.40 Å from the DRFE pose) but forms only a half bridge, because E17 does not reach Ca (4.1-5.4 Å). With G, the DAFE motif stays shifted (2.4-2.6 Å). So the pre-run rule "if both keep their parent's behaviour, the rest of the sequence is the cause" does not hold, and neither does "position 5 is the cause". Position 5 matters only in the weaker scaffold. R is the best residue in both scaffolds, and G is not better than A in the DRFE scaffold.
2. **Ca is not needed for DRFE to dock in AF3.** DRFE without Ca gives ipTM 0.87-0.88 and core ipAE 2.98 Å, in the same H-bond register as DRFE with Ca (0.90, 2.51 Å). DAFE without Ca stays weak (mean 0.41, core 12.97 Å), like DAFE with Ca (mean 0.44).
3. **None of the 9 Pair-1 jobs docks a tag on the P1 socket.** No sample forms a full or half bridge. The best new job, D211A + WT20, reaches mean ipTM 0.43 (best sample 0.50), but its core ipAE is 15.1 Å and the tag never touches Ca. For comparison, XM2 (P1 socket + P3 tag) has ipTM 0.78 and core ipAE 5.1 Å with a full bridge in 5/5. The matching negative, NTRIM + reversed WT20, has mean ipTM 0.31 (best 0.43), so NTRIM + WT20 (0.42) and D211A (0.43) sit only slightly above their negatives. The native P1 failure therefore still stands. What changes is the explanation: the apo P1 socket already holds Ca at a different site, about 22.8 Å from the site used in the docked XM2 complex, both with and without the N-terminal strand.

All jobs use one seed and five samples. These are AF3 predictions, not experimental evidence.

## Inputs and provenance

- Archive A (`incoming_dec29_a.zip`, 04:20 UTC+7): the 5 jobs of `protocol/alphafold_server/day3_pos5_swaps.json`. Every job request matches that file exactly, and all 5 models of each job match the request sequences and ion count (`af3_day3_input_verification.tsv`).
- Archive B (`incoming_dec29_b.zip`, 04:35 UTC+7): a second copy of `C170_P2_DAFE_A15R_pCa` plus 9 P1 jobs.
  - **Duplicate.** The two DAFE A15R folders have the same seed (2122404197). The job request, all 5 models, all 5 full-data and summary JSON files, the MSAs and the template CIFs are byte-identical. Only `templates/*_query_to_hit.json` (chains A and B) differ, and only in the order of the index entries: the (query, template) pairs are the same sets. The job is counted once (`af3_day3_duplicate_check.tsv`).
  - **Origin of the 9 jobs.** They were not prepared in this workstream, but their source is in the repository. All 9 job requests match `protocol/alphafold_server/day4_pair1_diagnosis.json` exactly. That file was added by commit `5e67164`, "Day-4 job set: why pair 1 does not assemble with its own socket (#4)", merged 29 Dec 2026 at 11:24 UTC+7 from branch `claude/af3-day4-pair1` (a Claude Code session). Three of the jobs (`P1_NTRIM_WT20`, `P1_W31A_WT20`, `P1_D211A_WT20`) were already in the Day-1 design files `jobs_batch03_mutants_pCa.json` / `jobs_all.json`. The stated intent, from the PR #4 description, is to separate four hypotheses: (i) the P1 socket plugs its own cleft with the N-terminal strand (apo with and without the strand; NTRIM with the native tag); (ii) the tag is too short (WT30 on the full socket and on NTRIM); (iii) the P1 cleft is simply non-functional (NTRIM + the strong DRFE tag); (iv) the roles of the socket Trp and the Ca site (W31A, D211A). `NTRIM_REV` is the negative control for any rescue. The intent is therefore documented, not inferred.
- Constructs were checked against the full proteins: the P1 socket `WP_146151713.1` (288 aa) starts at residue 26, NTRIM at residue 36 (the first 10 construct residues, `CSVAAWTGGA`, are removed), W31 and D211 are W6 and D186 in the construct. The tags `WT20` (660-679) and `WT30` (650-679) are the C-terminus of `WP_106889764.1`.

## Methods

`scripts/audit_af3_day3.py` imports `scripts/audit_af3_day2.py`, which imports the Day-1 5-sample audit, so definitions and thresholds are unchanged: Ca ligands are protein O/N/S atoms < 3.2 Å from Ca; backbone H-bonds are inter-chain N···O ≤ 3.3 Å; ipAE(S) = 0.5·(mean PAE[A,S] + mean PAE[S,A]); clashes are inter-chain heavy-atom pairs < 2.0 Å; bridge classes are as on Day 1. The motif window is mapped onto each tag's own register:

| tag | motif window | pos-5 | pos-7 |
|---|---|---|---|
| P2 DAFE/DRFE scaffolds (20 aa) | B11-17 | B15 | B17 |
| P1 WT20 `AQGSGTILDDDNRIFIDGFE` | B14-20 | B18 | B20 |
| P1 WT30 `TSPVNATISDAQGSGTILDDDNRIFIDGFE` | B24-30 | B28 | B30 |
| XS3 DRFE tag on P1 NTRIM | B11-17 | B15 | B17 |
| P1 NTRIM REV | no register; reversed parent core B1-7 | - | - |

D211A changes the socket, not the tag, so the tag register is unchanged. NTRIM socket numbering is shifted by +10 to the full-construct numbering in the `*_fullnum` columns. Apo sockets have no tag, so only Ca placement and confidence are reported. Extra geometry (motif RMSD to a docked reference after socket superposition, per-residue tag ipAE, socket segment deviations, DSSP) is in `af3_day3_p1_socket_geometry.tsv` and `af3_day3_p2_tag_per_residue.tsv`. Day-1 and Day-2 references were recomputed with the same code.

## 1. Position-5 swap matrix (P2 socket, +Ca)

Mean ipTM over 5 samples, with the 5 samples in brackets. "Best" is the top-ranked sample, the convention used in earlier summaries.

| scaffold | pos-5 = A | pos-5 = R | pos-5 = G |
|---|---|---|---|
| **DAFE** `MPVQLNVAPDIFHD**x**FEADQ` | 0.44 (.56 .57 .47 .31 .31), best 0.57, Day 1 | **0.84** (.85 .84 .84 .83 .83) | 0.73 (.75 .73 .73 .72 .71) |
| **DRFE** `PVQLEVGSPPIFHD**x**FEADD` | 0.89 (.89 ×5) | **0.90** (.90 ×5), Day 2 | 0.87 (.88 .87 .87 .87 .87) |

| job | bridge class (parent register) | core ipAE, Å (mean; samples) | motif CA RMSD to Day-2 DRFE pose, Å | pos-5 O···Ca, Å | pos-7 E···Ca, Å | backbone H-bonds |
|---|---|---|---|---|---|---|
| DRFE R (Day 2) | FULL 4/5, HALF 1/5 | 2.51; 2.46-2.59 | reference | 2.46-2.54 | 2.64-3.21 | 5 ×5 |
| DRFE R15A | FULL 3/5, HALF 2/5 | 2.57; 2.50-2.65 | 0.19-0.61 | 2.43-2.51 | 2.20-6.62 | 5,5,6,5,5 |
| DRFE R15G | FULL 5/5 | 2.78; 2.68-2.91 | 0.26-0.70 | 2.32-2.43 | 2.24-2.46 | 7,7,5,5,5 |
| DRFE R, no Ca | NO_CA | 2.98; 2.85-3.11 | 0.43-0.72 | - | - | 7,5,5,5,5 |
| DAFE A15R | HALF 5/5 (pos-5 O only) | 3.30; 3.16-3.39 | 1.25-1.40 | 2.55-2.63 | 4.13-5.43 | 6,6,6,5,5 |
| DAFE A15G | HALF 5/5 (pos-7 E only) | 6.17; 5.48-7.14 | 2.37-2.61 | 7.14-8.00 | 2.11-2.83 | 3,3,3,4,5 |
| DAFE A (Day 1) | HALF 3/5, A_ONLY 2/5 | 11.38; 8.27-15.18 | 2.21-2.36 (s0-2), 12.06, 13.09 | 7.55-16.82 | 2.56-21.68 | 4,4,4,1,2 |

Reading against the pre-run rule:
- DAFE A15R **does** start docking: ipTM 0.57 → 0.85 (best), core ipAE 11.4 → 3.3 Å, and the motif moves into the DRFE register in 5/5 samples.
- DRFE R15A does **not** stop docking: 0.90 → 0.89, core 2.51 → 2.57 Å, same register.
- So the outcome is **mixed / epistatic**. Position 5 has a large effect in the DAFE scaffold (A < G < R) and almost none in the DRFE scaffold (all 0.87-0.90). The scaffold sets whether position 5 matters. Within the DAFE scaffold, R beats G, and G beats A, so the result does not support a preference for a small glycine as in 3ZYP.

What distinguishes the flanks (descriptive, not causal):
- Outside the motif the scaffolds differ at tag positions 1-10 (`MPVQLNVAPD` vs `PVQLEVGSPP`) and at position 20 (`Q` vs `D`). Position 10 is D in DAFE and P in DRFE, right before the motif.
- The DRFE scaffold gives lower N-flank ipAE (mean 12.3-13.6 Å) than the DAFE scaffold (16.4 Å for A15R and A15G, 19.3 Å for Day-1 DAFE). In every P2 job, though, tag residues 1-6 have per-residue ipAE of about 14-23 Å and are often displaced by 10-30 Å from the DRFE reference (`af3_day3_p2_tag_per_residue.tsv`). The N-terminal flank is therefore not a well-ordered part of the interface in any of these models.
- The earlier Day-3 note (Russian report, kept as `af3_day3_pos5_swaps_report_ru.md`) says DRFE gains two backbone H-bonds from tag residues 2 and 4 to socket residues 196 and 198. In the Day-2 DRFE models, the five H-bonds in every sample are A2-B16, A186-B14, A188-B12, B11-A188 and B14-A186. Bonds from B2/B4 to A196/A198 appear only in sample 0 of DRFE without Ca and sample 0 of DRFE R15G. They are not a consistent feature, so they do not explain the scaffold effect.
- The H-bond register of the docked motif is the same across scaffolds: DAFE A15R uses A2-B16, A186-B14, A188-B12 plus A190-B10. DAFE A15G keeps A190-B10 and A2-B16 but loses the A186-B14 pair in 3/5 samples.
- The Arg side chain does not touch Ca in any model (Arg N···Ca 5.1-6.9 Å). It contacts socket G30/G31/D185 in DAFE A15R and DRFE R.

## 2. DRFE without Ca

| job | ipTM samples | core ipAE, Å | backbone H-bonds | register |
|---|---|---|---|---|
| DRFE + Ca (Day 2) | .90 ×5 | 2.51 | 5 ×5 | docked |
| DRFE no Ca | .88 .88 .87 .87 .87 | 2.98 | 7,5,5,5,5 | same H-bond pairs as +Ca |
| DAFE + Ca (Day 1) | .56 .57 .47 .31 .31 | 11.38 | 4,4,4,1,2 | partial / shifted |
| DAFE no Ca (Day 1) | .57 .52 .46 .27 .25 | 12.97 | 2,4,6,4,0 | partial / shifted |

Removing Ca costs DRFE about 0.02-0.03 ipTM and 0.5 Å of core ipAE, which is within sample noise. DAFE is weak with or without Ca. In AF3, the Ca bridge follows a correct register rather than causing it, at least for the DRFE scaffold. This matches XS2 without Ca on Day 1 (P2 socket + P1 tag, ipTM 0.90). It differs from native P3, where removing Ca drops ipTM from 0.87 to 0.42.

## 3. The 9 Pair-1 jobs

| job | socket / tag | ipTM samples (mean) | core ipAE, Å | bridge class | Ca ligands (full numbering) | Ca pLDDT |
|---|---|---|---|---|---|---|
| P1 D211A + WT20 | full D186A / WT20 | .50 .48 .41 .38 .39 (0.43) | 15.11 | A_ONLY 5/5 | N45:O, P47:O, D168:O/OD1 | 93-95 |
| P1 NTRIM + WT20 | NTRIM / WT20 | .46 .46 .45 .37 .37 (0.42) | 16.57 | A_ONLY 5/5 | N45:O, P47:O, D168:O/OD1 | 87-92 |
| P1 NTRIM + REV | NTRIM / reversed | .43 .30 .30 .28 .22 (0.31) | 19.58 (parent window) | A_ONLY 5/5 | N45:O, P47:O, D168 | 76-85 |
| XS3 P1 NTRIM + DRFE tag | NTRIM / DRFE | .40 .30 .27 .26 .24 (0.29) | 17.96 | A_ONLY 5/5 | N45:O, P47:O, D168 | 84-87 |
| P1 W31A + WT20 | full W6A / WT20 | .32 .31 .30 .30 .25 (0.30) | 17.01 | A_ONLY 3, NON_CANON 1, B_ONLY 1 | Q28:O, C31:O, D186 (s0-3); none (s4) | 69-72; 35 |
| P1 NTRIM + WT30 | NTRIM / WT30 | .31 .25 .21 .18 .18 (0.23) | 21.15 | NON_CANON 1, A_ONLY 4 | mixed | 41-72 |
| NAT P1 + WT30 | full / WT30 | .28 .27 .25 .25 .24 (0.26) | 20.83 | A_ONLY 2, NON_CANON 3 | mixed, often off-site | 37-81 |
| apo P1 full + Ca | full / none | - | - | - | N45:O, P47:O, D168:O/OD1 (5/5) | 81-83 |
| apo P1 NTRIM + Ca | NTRIM / none | - | - | - | N45:O, P47:O, D168:O/OD1 (5/5) | 90-92 |
| *NAT P1 + WT20 +Ca (Day 2)* | full / WT20 | .27 .27 .26 .25 .26 (0.26) | 17.83 | NON_CANON 3, A_ONLY 2 | Q28:O, C31:O, D186 (4/5) | 55-73 |
| *XM2 P1 socket + P3 tag (Day 1)* | full / P3 tag | .80 .80 .78 .77 .77 (0.78) | 5.06 | FULL 5/5 | Q28:O, C31:O, D186 + tag G11:O, E13 | 88-90 |
| *XS1 P1 socket + P2 DAFE tag (Day 1)* | full / DAFE | .43 .41 .39 .34 .36 (0.39) | 13.87 | HALF 5/5 | Q28:O, C31:O, D186 + tag E17 | 82-85 |
| *P1 + reversed / scrambles (Day 1)* | full | best 0.31-0.42 | 18.5-19.8 | - | - | - |
| *P1 IF2AA (Day 1)* | full | .45 .45 .39 .39 .35 (0.41) | 13.34 | mixed | - | - |

Geometry relative to the docked XM2 complex (socket core fit on residues 40-139 and 150-200):
- **Native P1 + WT20 + Ca (Day 2):** the tag motif lies near the XM2 site (centroid shift 1.4-3.9 Å; motif CA RMSD 2.8-4.9 Å), but it is not in the XM2 register, has no bridge, and has core ipAE 17.8 Å and tag pLDDT about 32. AF3 puts the tag near the cleft without a confident, ordered interface.
- **D211A:** the tag motif is 18-21 Å from the XM2 site, on the other side of the socket, and Ca sits at the N45/P47/D168 site. The socket loop A19-A29 is displaced by 5-19 Å. The socket C1-C31 disulfide is short (SG-SG 1.63-1.84 Å).
- **NTRIM jobs:** the socket segment A11-A31, which follows the deleted strand, is displaced by up to 10-36 Å in most samples, and the tag is 10-24 Å from the XM2 site. Removing the N-terminal strand does not open the cleft for the native tag. It mostly disorders the neighbouring segment.
- **W31A:** the socket stays close to XM2 (core fit 0.3-0.5 Å) and Ca stays at Q28/C31/D186 in 4/5 samples, but the tag motif is 4-7 Å from the XM2 centroid and core ipAE is 17.0 Å.
- **WT30 (full socket):** the socket is intact, and the longer tag's N-terminal extension makes 0-11 H-bonds, but the motif is 8-20 Å from the XM2 site and core ipAE is 20.8 Å. Extra length does not help.
- **XS3 (DRFE tag on P1 NTRIM):** the DRFE tag, which scores 0.90 on the P2 socket, gives 0.29 on P1 NTRIM with core ipAE 18.0 Å. The strong tag does not rescue the P1 socket.
- **Apo sockets:** both apo models place Ca at N45:O, P47:O and D168:O/OD1, about 22.8 Å (full) and 22.0-23.3 Å (NTRIM) from the Ca position in XM2. Ca pLDDT is 81-83 (full) and 90-92 (NTRIM); socket pLDDT is about 85. In the apo full socket the N-terminal strand A1-A10 is in the XM2 position (0.8-1.2 Å), but its pLDDT is only 61-65. The D211A and NTRIM complexes with tag use this same alternative Ca site.

Does this change the reading of the native P1 failure? Not in the direction of a rescue: no construct or tag docks. It does add three points.
1. The failure is not explained by tag length (WT30), by the N-terminal strand acting as a plug (NTRIM), or by the tag sequence (DRFE tag).
2. In AF3 the apo P1 socket prefers a Ca site (N45/P47/D168) different from the one used when the P3 tag docks (Q28/C31/D186). D211A removes D186, a ligand of the docked site, and Ca moves to the alternative site. This is a plausible AF3-specific reason why the P1 socket does not present a docking-ready Ca site to its own tag, but it is a hypothesis.
3. The native P1 tag is placed near the cleft in Day-2 models but without confidence. So the problem looks like a failure to stabilise the interface, not a tag placed somewhere completely different.

### The "no free beta edge" explanation (Day-4 report on `main`, `audit/af3_server_day4/`)

While this audit was running, `50a6f65` (PR #5) added a Day-4 report on the same 9 jobs. It concludes that the P1 socket has no free beta edge, because in the apo model the edge 184-191 is paired with the internal strand 56-62 (184-62, 186-60, 189-58, 191-56, plus 185-33), whereas in P2 the internal strand pairs 184, 187 and 189 and leaves 186, 188 and 190 free for the tag.

The pairing itself is reproduced here (`af3_day3_edge_pairing.tsv`): apo P1 full and apo NTRIM show 184-62, 186-60, 189-58, 191-56 and 185-33 in 5/5 samples, and P2 shows 184-62, 187-60 and 189-58. But the conclusion does not hold as stated. **XM2, where the P3 tag docks on this same P1 socket (ipTM 0.78, full bridge 5/5), has exactly the same internal pairing in 5/5 samples**, and the tag still forms backbone H-bonds with A188, A190 and A192 (A188-B10, A190-B8, A192-B5, plus B7-A190 and B10-A188). So this pairing does not block a tag from docking on the P1 socket. The register difference between P1 and P2 is real, but "the edge is occupied" does not explain why the native P1 tag fails while the P3 tag succeeds on the same socket. The Day-4 report's other points agree with this audit: the DRFE tag does not rescue P1, and the NTRIM gain over native P1 is matched by the reversed control.

Matching negatives: NTRIM + reversed WT20 (mean 0.31, best 0.43) is the matched negative for the NTRIM jobs. Day-1 reversed and scrambled tags on the full socket (best 0.31-0.42) and Day-1 P1 IF2AA (best 0.45) bracket D211A (best 0.50) and NTRIM + WT20 (best 0.46). There is no reversed-tag control on the full socket with WT30 or on D211A.

## Caveats

- One seed per job, five samples. Day-1 DAFE itself ranged from ipTM 0.31 to 0.57, so differences below about 0.2 in ipTM between jobs are not reliable. The scaffold-dependent position-5 effect in DAFE (0.44 → 0.84) is larger than that spread; the differences within the DRFE scaffold (0.87-0.90) are not interpretable.
- Each scaffold differs from the other at several positions outside position 5, so the matrix shows that scaffold and position 5 interact, but it does not identify which flanking residue is responsible.
- ipTM rises for D211A and NTRIM + WT20 relative to native P1, but core ipAE, bridge class and tag placement show no docking. ipTM alone would overstate these jobs.
- All conclusions describe AF3 behaviour. They are not experimental proof of binding or non-binding.

## Most decisive next tests

1. **Flank chimeras on the P2 socket** to locate the scaffold effect: DAFE with position 10 D→P, DRFE with position 10 P→D, and swaps of the N-flank blocks (`MPVQLNVAPD` ↔ `PVQLEVGSPP`) and of the C-terminal residue (Q ↔ D), each with A and with R at position 5. If one flank change makes DAFE-A dock, that residue is the cause of the epistasis.
2. **Another co-folding engine (Boltz-2 or Chai-1) on native P1 + WT20, XM2 and apo P1 ± Ca**, to test whether the alternative apo Ca site (N45/P47/D168) and the undocked native tag are AF3-specific. XM2 is the internal positive control: any engine that cannot reproduce XM2 docking on the P1 socket cannot be used to judge native P1.
3. **Seed replicates (3-5 seeds) for DAFE A15G, DAFE A and D211A**, the jobs with the widest sample spread, plus the planned apo P1 MD ± Ca to see which Ca site the socket occupies without AF3.

## Files

- `scripts/audit_af3_day3.py`: audit script.
- `audit/af3_server_day3/af3_day3_per_job.tsv`, `af3_day3_per_sample.tsv`: Day-3 jobs plus recomputed Day-1/Day-2 references.
- `audit/af3_server_day3/af3_day3_apo_sockets.tsv`: apo P1 sockets.
- `audit/af3_server_day3/af3_day3_input_verification.tsv`, `af3_day3_duplicate_check.tsv`: input checks.
- `audit/af3_server_day3/af3_day3_p1_socket_geometry.tsv`, `af3_day3_p2_tag_per_residue.tsv`, `af3_day3_edge_pairing.tsv`: extra geometry and edge pairing.
- `audit/af3_server_day3/af3_day3_summary.png`: swap matrix and P1 comparison.
- `audit/af3_server_day3/af3_day3_pos5_swaps_report_ru.md`, `af3_day3_scores.tsv`: earlier Day-3 note from PR #3 (5 swap jobs only), kept unchanged.
