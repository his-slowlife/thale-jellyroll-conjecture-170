# AlphaFold 3 Server, Day 5: other native Pair-1 tags, DRFE and the XM2 tag cut after FE, on the full Pair-1 socket (29 Dec 2026)

> AlphaFold Server outputs are governed by the **AlphaFold Server Output Terms of Use (non-commercial)** and are not covered by the repository's open license. Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).

## Bottom line

1. **No Day-5 tag docks on the full P1 socket.** None of the 25 samples forms a full Ca bridge. Mean ipTM is 0.23-0.37 and mean core ipAE is 16.3-20.2 Å, the range of native P1 (0.26, 17.8 Å) and of the Day-1 reversed/scrambled negatives. The positive control XM2 (same socket, full P3 tag) has ipTM 0.78, core ipAE 5.1 Å and a full bridge in 5/5.
2. **The other native P1 tags do not rescue Pair 1.** The three returned native tags (`IFADGFE`, `LFADGFE`, `VFRDGFE`) have core ipAE 17.1-20.2 Å, and their motifs lie 6-14 Å (centroid) from the XM2 site. Under the pre-run rule this argues against "the original P1 tag was an unlucky choice", with the caveat that the sixth job (`WP_106892599.1`, `VFGDGFE`) is missing.
3. **DRFE on the full P1 socket fails as a confident complex, but not completely as a pose.** Samples 0 and 2 put the DRFE motif in the XM2 register (motif CA RMSD 2.07 and 1.82 Å; sample 2 has the XM2 H-bond pairs A188-B14 / A190-B12, which are A188-B10 / A190-B8 in XM2 numbering). Sample 0 makes a half bridge through E17 (2.36 Å). But core ipAE stays at 14.4 and 17.7 Å, tag pLDDT is 31-41, and pos-5 O is 8.4 and 3.4 Å from Ca. Sample 3 lays the motif in the cleft **antiparallel** (axis angle 163°, reversed-motif RMSD 3.3 Å). So DRFE can reach the site in some samples without AF3 committing to the interface. This is better than DRFE on the NTRIM socket (XS3, core 18.0 Å, motif 3-14 Å away, Ca at the alternative site in 5/5), but it is not docking.
4. **The XM2 tag cut after FE stops docking, but the test is confounded.** Core ipAE rises from 5.1 Å (full XM2) to 16.3 Å, ipTM falls from 0.78 to 0.37, and there is no full bridge (one half bridge, sample 0, motif RMSD 2.42 Å). The pre-run reading was that this points to the missing C-terminal tail. The tail does matter structurally: in full XM2, B14-B15 touch socket A1-A2 and W20 (B20) contacts 5-8 socket residues (A1, A18-A20, A26, A29-A31) in every sample (`af3_day5_xm2_tail_contacts.tsv`). But cutting the tail also removed the tag's MSA: the full P3 tag has 115 unpaired MSA sequences, 114 of which cover the tail, and the cut tag has only the query. Tag templates also changed (4 -> 2, different entries). The cut tag keeps 6 N-flank residues, the same as full XM2. So the loss cannot be assigned to the tail alone, to the MSA loss, or to peptide length.
5. **Two cheap explanations do not account for the P1 failure.** The socket MSA (178 sequences) and socket templates (3pg0, 6ype, 3qcw, 3qcw) are identical in XM2 and in all Day-5 jobs, and XM2 docks with them. The 201-aa construct (WP_146151713.1 residues 26-226) omits the C-terminal dockerin (227-288). In the AlphaFold DB monomer model of the full protein the dockerin packs against the socket, contacts Q28 (construct numbering, a Ca ligand of the docked site) at 2.85 Å and forms a disulfide with construct C200 (SG-SG 2.02 Å), but its nearest approach to the tag edge 188-192 is 12.5 Å. Because XM2 docks on the truncated construct, the missing dockerin cannot explain why the P3 tag docks and the native tags do not. It could still change the apo Ca site, which was not tested.

All jobs use one seed and five samples. These are AF3 predictions, not experimental evidence.

## Inputs

- Archive `folds_day5_2026_12_29.zip` (sha256 `eb71ece1...0037b2`): 5 jobs, each with 5 models, 5 full-data and 5 summary JSON files, the job request, MSAs and templates.
- Present: `C170_P1JR_DRFEtag_pCa`, `C170_P1JR_WP170113253_1_pCa`, `C170_P1JR_WP106890007_1_pCa`, `C170_P1JR_WP106891365_1_pCa`, `C170_XM2_P3tag_cutFE_pCa`.
- **Absent: `C170_P1JR_WP106892599_1_pCa`** (tag `VDTVDLLAPSTASVFGDGFE`).
- Every job request matches `protocol/alphafold_server/day5_p1_other_tags.json` exactly. All 25 models match their request sequences, and each has one Ca ion. The socket is identical to the XM2 socket in all 5 jobs (`af3_day5_input_verification.tsv`).
- The four native tags are the C-terminal 20 residues of their proteins in the *A. affigens* proteome (`WP_170113253.1` ...`IFADGFE`, `WP_106890007.1` ...`LFADGFE`, `WP_106891365.1` ...`VFRDGFE`, missing `WP_106892599.1` ...`VFGDGFE`). The cut tag `LVPNDSIFSDGFE` is the XM2 tag `LVPNDSIFSDGFESGNTSAWSSTSP` truncated after FE.

## Methods

`scripts/audit_af3_day5.py` imports `scripts/audit_af3_day3.py`, which imports the Day-2 and Day-1 audits, so thresholds are unchanged: Ca ligands are protein O/N/S atoms < 3.2 Å from Ca; backbone H-bonds are inter-chain N···O ≤ 3.3 Å; ipAE(S) = 0.5·(mean PAE[A,S] + mean PAE[S,A]); clashes are inter-chain heavy-atom pairs < 2.0 Å.

**Strict motif pattern.** The Day-1 search `IF.D.FE` finds DRFE (B11), `IFADGFE` (B14) and the cut P3 tag (B7), and it also works when the motif ends at the C-terminus. It does **not** match `LFADGFE` or `VFRDGFE`. For those two tags the Day-1 core falls back to the lowest 7-residue window (for example `RLYALFA@10-16`, `PDAVFRD@11-17`), and the Day-1 class can never be FULL or HALF because the motif index is undefined. The **parent-register class** uses the same ligand cutoff and class rules at each tag's own register, and it equals the Day-1 class wherever the strict motif is found. Parent-register values are reported throughout. Core ipAE is the parent-register motif window.

Register mapped to XM2 (motif B7-13): P1 tags B14-20 (pos-5 B18, pos-7 B20); DRFE B11-17 (pos-5 B15, pos-7 B17); cut P3 tag B7-13.

Geometry versus XM2 sample 0: socket CA superposition over all socket residues, as in the Day-3 P1 geometry table; then motif CA RMSD onto XM2 B7-13, centroid shift, RMSD to the reversed XM2 motif, and the angle between the motif pos1->pos7 axes. Register labels: "XM2-like" if motif RMSD ≤ 3.0 Å; "antiparallel" if reversed RMSD ≤ 4.5 Å and angle ≥ 120°; "in cleft" if centroid shift ≤ 4 Å; otherwise "elsewhere".

Ca site: "docked" if Ca ligands include Q28, C31 or D186; "alternative" if they include N45, P47 or D168; otherwise the ligand residues are listed ("other").

## Results

ipTM and core ipAE are samples 0-4. Core ipAE is the parent-register motif window.

| job | tag | ipTM (mean) | core ipAE, Å (mean) | bridge class, parent register | Ca site | motif RMSD vs XM2, Å | register vs XM2 |
|---|---|---|---|---|---|---|---|
| **P1 + DRFE** | `PVQLEVGSPPIFHDRFEADD` | .31 .27 .26 .27 .25 (0.27) | 14.43 21.41 17.69 16.44 20.28 (18.05) | HALF 1/5 (s0, E17), A_ONLY 2, NON_CANON 2 | docked s0, s2; D44/T46 s1, s3, s4 | 2.07, 17.80, 1.82, 12.29, 11.78 | XM2-like, elsewhere, XM2-like, antiparallel, elsewhere |
| **P1 + WP_170113253.1** | `AETGLGDVRVSSRIFADGFE` | .28 .27 .26 .26 .25 (0.26) | 19.47 18.96 19.70 21.68 21.36 (20.23) | A_ONLY 4, NON_CANON 1 (D17) | docked s0-s2; T46 s3, s4 | 10.38, 8.81, 9.59, 13.54, 15.00 | elsewhere 5/5 |
| **P1 + WP_106890007.1** | `DVFVDIDSHRLYALFADGFE` | .33 .35 .34 .33 .32 (0.33) | 16.90 17.39 16.40 16.65 18.19 (17.11) | NON_CANON 3 (D17), A_ONLY 2 | docked s0-s3; alternative s4 | 9.38, 11.11, 8.03, 10.68, 7.43 | elsewhere 5/5 |
| **P1 + WP_106891365.1** | `HTPRVPAVPLPDAVFRDGFE` | .26 .22 .22 .22 .22 (0.23) | 19.39 19.30 19.66 19.56 19.34 (19.45) | A_ONLY 1, NON_CANON 4 (D17) | docked 5/5 | 14.93, 7.78, 8.10, 7.28, 7.63 | elsewhere 5/5 |
| **P1 + WP_106892599.1** | `VDTVDLLAPSTASVFGDGFE` | not returned | | | | | |
| **XM2 cut after FE** | `LVPNDSIFSDGFE` | .41 .39 .36 .35 .35 (0.37) | 13.44 15.34 16.94 17.03 18.51 (16.25) | HALF 1/5 (s0, E13), NON_CANON 3, A_ONLY 1 | docked s0-s2, s4; alternative s3 | 2.42, 3.83, 7.70, 4.97, 12.56 | XM2-like, in cleft, elsewhere, in cleft, elsewhere |
| *XM2 full P3 tag (Day 1)* | 25 aa | .80 .80 .78 .77 .77 (0.78) | 4.84-5.31 (5.06) | FULL 5/5 | docked 5/5 | 0.00-0.24 | XM2-like 5/5 |
| *XM2 no Ca (Day 1)* | 25 aa | .61 .53 .45 .42 .41 (0.48) | (13.64) | NO_CA | - | 0.35-2.80 | XM2-like 5/5 |
| *native P1 WT20 + Ca (Day 2)* | `...RIFIDGFE` | .27 .27 .26 .25 .26 (0.26) | (17.83) | NON_CANON 3, A_ONLY 2 | docked 4/5; alternative 1/5 | 4.88, 3.69, 2.99, 2.82, 2.89 | near site, not bridged |
| *XS1 P1 socket + P2 DAFE tag (Day 1)* | `MPVQLNVAPDIFHDAFEADQ` | .43 .41 .39 .34 .36 (0.39) | (13.87) | HALF 5/5 (E17) | docked 5/5 | 2.25-2.99 | XM2-like 5/5 |
| *XS3 P1 NTRIM + DRFE (Day 3)* | DRFE | .40 .30 .27 .26 .24 (0.29) | (17.96) | A_ONLY 5/5 | alternative 5/5 | 6.94, 13.90, 9.43, 15.94, 7.92 | not XM2-like |
| *P1 REV / SCR1-3 (Day 1)* | controls | means 0.34 / 0.28 / 0.30 / 0.27 | parent window 17.5-19.8 | no bridge | mostly docked | - | - |

Backbone H-bonds, samples 0-4 (`af3_day5_per_sample.tsv`):
- DRFE s0: A190-B12 (the XM2 A190-B8 pair). s2: A188-B14, A190-B12 (XM2 register). s3: A190-B15, B11-A2 (antiparallel pose).
- Cut tag s0: A190-B8, B10-A188 (XM2 motif pairs), without A192-B5 or B7-A190. The other samples lack this register.
- Native tags: H-bonds are shifted or scattered (for example WP_170113253.1 A190-B11, A192-B8, B13-A188; WP_106891365.1 B15-A188, B12-A190). WP_106890007.1 sample 0 forms a long ladder from B2-B14 to A201-A188, but the socket itself deviates from XM2 (socket CA RMSD 6.27 Å), and the motif is 8.9 Å from the XM2 centroid.

Ca coordination by the motif, samples 0-4:
- DRFE pos-5 O···Ca 8.40, 26.73, 3.44, 3.77, 20.62 Å; E17···Ca 2.36, 25.03, 3.93, 9.85, 22.36 Å.
- Cut tag pos-5 (G11) O···Ca 7.92, 8.27, 9.16, 20.48, 9.84 Å; E13···Ca 2.29, 6.03, 10.59, 24.38, 16.98 Å.
- In the three native tags the terminal E never comes within 3.2 Å of Ca. Where the tag touches Ca, it is the motif Asp at B17 (NON_CANONICAL).

The cut tag has only 13 residues, and ipTM depends on peptide length, so ipTM 0.37 should not be compared directly with 20-25 aa tags. Core ipAE (16.3 Å vs 5.1 Å) and the loss of the bridge and register are the meaningful comparisons, and they agree.

## Reading against the pre-run rules

- *"If other native tags dock, the original P1 tag was an unlucky choice."* They do not dock (3 of 4 tested). The failure is not specific to `WP_106889764.1`.
- *"If they don't, an alternative engine with XM2 as positive control."* This is the branch the results fall into.
- *"If the truncated XM2 tag also stops docking, failure of FE-terminal tags points to the missing C-terminal tail rather than their sequence."* The truncated tag does stop docking, and the tail contacts the socket in XM2. But the truncation also collapsed the tag MSA from 115 sequences to 1, so this result is consistent with the tail hypothesis without isolating it.
- Reversed-tag controls were planned only for tags that dock. None docked, so no control JSON was prepared.

## Cheap checks for alternative explanations

**Construct length.** The construct is WP_146151713.1 residues 26-226: the 25-residue signal peptide and the annotated C-terminal type I dockerin repeats (227-288) are excluded. In the AlphaFold DB model AF-A0A2P1PMF9-F1 (v6) of the full chain, the dockerin has mean pLDDT 71.8 (core 79.8) and makes 57 heavy-atom contacts < 4.5 Å with the rest of the chain (`af3_day5_p1_fulllength_dockerin_contacts.tsv`). It touches construct Q28 (2.85-3.58 Å) and R26, and dockerin C284 forms a disulfide with construct C200 (2.02 Å), which is unpaired in the construct. Its nearest CA distance to the tag-binding edge is 12.5 Å (A188) to 16.6 Å (A192). The missing dockerin is therefore next to the Ca-site loop, not to the tag edge. It cannot by itself explain why XM2 docks on this construct and the native tags do not.

**MSA and templates.** Socket unpaired MSA: 178 sequences for every P1-socket job, including XM2, and the socket MSA files of Day 5 DRFE and Day 1 XM2 are byte-identical. Socket templates are the same four entries. P2 socket jobs have 191 sequences and different templates. Tag MSAs: full P3 tag 115; cut P3 tag 1; DRFE 1; native P1 WT20 1; the new native tags 2 each; native P1 WT30 2011, which still did not dock (Day 3). DRFE docks on the P2 socket with a tag MSA of 1, so a shallow tag MSA does not by itself prevent docking. Socket MSA depth does not separate docking from non-docking on the P1 socket.

## Caveats

- One seed, five samples, AF3 only. Differences of about 0.1 in ipTM or 2-3 Å in core ipAE between non-docking jobs are not interpretable.
- The sixth job is missing. Its tag `VFGDGFE` resembles `VFRDGFE` (WP_106891365.1, the weakest Day-5 job), but that is not a result.
- The DRFE samples in the XM2 register show that AF3 can place this tag correctly on the full P1 socket without giving the interface confidence. Absence of docking in AF3 is not evidence of non-binding.
- The cut-tag result mixes tail removal, MSA loss and length.

## Next steps

1. **Most decisive: another co-folding engine (Boltz-2 or Chai-1) on the full P1 socket + Ca**, with XM2 (full P3 tag) as the positive control, run together with native P1 WT20, DRFE, the three returned native tags, and the cut P3 tag. If the engine reproduces XM2 but not the native tags, the P1 failure is not AF3-specific. If it docks native tags, AF3 is the problem. If it cannot reproduce XM2, it cannot judge P1. Adding the cut tag tests whether the tail dependence is engine-independent.
2. Run the missing `C170_P1JR_WP106892599_1_pCa`. It completes the set, but with three native tags already negative it is unlikely to change the conclusion.
3. Separate tail from MSA: run the full 25-aa XM2 tag on the P1 socket with the tail residues replaced (for example tail -> Gly/Ser) or run the cut tag with a non-native extension of the same length, and compare with the cut tag. This is optional and only informative if AF3 remains the engine.

## Parallel reports

No Day-5 report from another tool was present on `main` or on the remote branches at the time of writing (checked before committing).

## Files

- `scripts/audit_af3_day5.py`: audit script.
- `audit/af3_server_day5/af3_day5_per_job.tsv`, `af3_day5_per_sample.tsv`: Day-5 jobs plus recomputed references.
- `audit/af3_server_day5/af3_day5_input_verification.tsv`: input checks, including the absent job.
- `audit/af3_server_day5/af3_day5_msa_templates.tsv`: MSA depths and template IDs.
- `audit/af3_server_day5/af3_day5_xm2_tail_contacts.tsv`: socket contacts of the XM2 tail B14-B25.
- `audit/af3_server_day5/af3_day5_p1_fulllength_dockerin_contacts.tsv`, `af3_day5_p1_fulllength_summary.json`: dockerin contacts in the AlphaFold DB full-length model.
