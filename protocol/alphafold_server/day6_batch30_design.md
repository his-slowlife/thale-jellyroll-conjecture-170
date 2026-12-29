# Day-6 AlphaFold Server batch: 30 jobs (design, written before the run)

> AlphaFold Server outputs are governed by the AlphaFold Server Output Terms of Use (non-commercial). Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).

Files:
- `protocol/alphafold_server/day6_batch30.json`: 30 jobs, same format as `day5_p1_other_tags.json` (top-level array, one object per job, `dialect: alphafoldserver`, `version: 1`). Jobs are ordered most valuable first.
- `protocol/alphafold_server/day6_batch30_jobs.tsv`: one row per job with source accessions, tag sequence, Ca count, seeds, and the explicit motif window (tag numbering, 1-based) with pos-5 and pos-7 indices.
- `scripts/build_day6_batch30.py`: generator and validator. `python scripts/build_day6_batch30.py --check` re-validates the committed files.

Seeds: `modelSeeds: []` (Server picks one random seed, 5 samples) for jobs 1-26. The four seed replicates (27-30) carry one explicit seed each, `["170601"]` ... `["170604"]`, all different from each other and from the seeds of the earlier runs of the same content. No job uses a multi-seed array.

## What is already known (basis for the design)

- Pair 1: the native P1 socket (WP_146151713.1 26-226) + native tag does not dock with or without Ca (ipTM 0.26-0.28). Three other native P1 tags and DRFE also fail on it (Day 5). The same socket docks the P3 tag (XM2, ipTM 0.78, full bridge 5/5), and the P1 tag docks on the P2 socket (XS2, 0.92).
- The XM2 tag cut after FE (`LVPNDSIFSDGFE`) does not dock on P1 (core ipAE 16.3 Å), but cutting also collapsed the tag MSA from 115 sequences to 1, so tail, MSA and length are confounded.
- The P1 construct lacks the C-terminal dockerin (WP 227-288). In the AlphaFold DB model the dockerin packs on the socket, touches Q28 (a Ca ligand of the docked site) and forms the disulfide C225-C284; construct C200 (= WP C225) is unpaired in 26-226.
- Pair 2: position 5 and the rest of the tag interact. On the DRFE scaffold (`PVQLEVGSPP...ADD`) A, R and G at pos-5 all dock (0.87-0.90). On the DAFE scaffold (`MPVQLNVAPD...ADQ`) A gives 0.44, G 0.73, R 0.84. The scaffolds differ in positions 1-10 (`MPVQLNVAPD` vs `PVQLEVGSPP`) and position 20 (Q vs D).
- Pair 3: native ipTM 0.87; W20A collapsed the complex (0.33, no inter-chain H-bonds, Ca moved to an alternative site).

## Readout metrics (same definitions as the Day-1 to Day-5 audits)

- **Motif window**: the C-terminal-most match of the relaxed pattern `[ILMV]F.[DE].[FY]E` in the tag (the strict `IF.D.FE` misses `LFMDRFE`, `VFSDRFE`, `LFTDGFE`). Windows are listed per job in the TSV. Reversed tags have no window; for `C170_D6_P1FULL_WT20REV_3Ca` use the reversed parent window B1-7 as in Day 1.
- **Core ipAE**: ipAE over the motif window, ipAE(S) = 0.5 (mean PAE[socket,S] + mean PAE[S,socket]). Primary readout, because ipTM depends on tag length.
- **Bridge class at the tag's own register**: Ca ligands are protein O/N/S < 3.2 Å. FULL = pos-5 backbone O and pos-7 Glu both < 3.2 Å; HALF = one of them; A_ONLY / B_ONLY / NON_CANON / NONE otherwise.
- **Register**: motif CA RMSD to the docked reference after socket superposition (XM2 sample 0 for P1 socket jobs; Day-2 DRFE for P2 socket jobs; native P3 for P3 jobs), plus backbone H-bond pairs (N···O ≤ 3.3 Å).
- **Ca placement**: which residues coordinate each Ca ion. P1 docked site: Q28, C31, D186 (construct numbering). P1 alternative apo site: N45, P47, D168. Dockerin loops: WP 227-238 and WP 259-270.
- **Tag MSA depth** from the returned `msas/*unpaired_msa_chains_b.a3m` (number of sequences and per-position coverage). This is required for Block B and Block E, where MSA depth is a candidate explanation.
- ipTM is reported but is secondary.
- "Docks" below means: mean core ipAE ≤ 6 Å, motif RMSD to the docked reference ≤ 3 Å, and a FULL or HALF bridge in ≥ 3/5 samples. "Fails" means core ipAE ≥ 13 Å and no FULL bridge, i.e. the range of the Day-1 reversed/scrambled negatives. Anything between is "partial" and is reported as such.
- One seed and five samples per job. Differences below about 0.2 ipTM or 2-3 Å core ipAE between non-docking jobs are not interpretable.

## Block overview

| Block | Jobs | Question it decides |
|---|---:|---|
| A. Full mature P1 socket with dockerin | 7 | Does the missing dockerin (and the unpaired C200) explain why native P1 tags fail while XM2 docks? |
| B. XM2 tail vs length vs N-flank vs MSA on P1 | 6 | Why does the XM2 tag dock on P1 while FE-terminal tags do not? |
| C. P2 flank epistasis | 6 | Which flank difference (positions 1-9, position 10, C-terminal residue) makes pos-5 = A weak in the DAFE scaffold? |
| D. P2 native tag diversity | 3 | Is DRFE docking general for native P2 consensus tags, including L/V at motif position 1 and a tag with W in the tail? |
| E. P3 W20 | 3 | Is the W20A collapse specific to alanine / an AF3 artefact, and does a second native P3 tag dock? |
| F. DRFE on the full P1 socket | 1 | Does the dockerin change the partial DRFE pose seen on P1 26-226? |
| G. Seed replicates | 4 | Are the borderline DAFE / DAFE-A15G results and the W20A collapse stable across seeds? |

## Block A: full mature P1 socket WP_146151713.1 26-288 (7 jobs)

Socket: WP_146151713.1 residues 26-288, 263 aa = the 201-aa construct plus `DANGSGTVTPGDRTAITNELAGTVITAAAAAPDCNFDGSVTPGDRTCVTNLLAAFETCVNTP`. It keeps the dockerin and allows the predicted C225-C284 disulfide.

**Ion count.** The dockerin has two tandem repeats, each with a 12-residue Ca-loop-like segment: WP 227-238 `DANGSGTVTPGD` and WP 259-270 `DCNFDGSVTPGD` (D/N at loop positions 1 and 3, D at 12). Type I dockerins bind one Ca per loop, so the full chain has up to three Ca sites: the socket site plus two dockerin loops. The primary arm therefore uses **3 Ca**. With only 1 Ca the ion could go to a dockerin loop and leave the socket site empty, which would confound a negative result; the **1-Ca arm** is included for XM2 and WT20 to detect exactly that. Caveat: the dockerin annotation is an NCBI HMM hit ("dockerin type I domain-containing protein"); Ca binding by these loops is inferred from the sequence, not measured.

| # | Job | Socket | Tag | Ca | Role |
|---|---|---|---|---|---|
| 1 | `C170_D6_P1FULL_XM2_3Ca` | 26-288 | `LVPNDSIFSDGFESGNTSAWSSTSP` (MDA8020158.1) | 3 | positive control |
| 2 | `C170_D6_P1FULL_WT20_3Ca` | 26-288 | `AQGSGTILDDDNRIFIDGFE` (WP_106889764.1) | 3 | native P1 |
| 3 | `C170_D6_P1FULL_XM2_1Ca` | 26-288 | XM2 tag | 1 | positive control, ion-count arm |
| 4 | `C170_D6_P1FULL_WT20_1Ca` | 26-288 | native P1 WT20 | 1 | native P1, ion-count arm |
| 5 | `C170_D6_P1FULL_APO_3Ca` | 26-288 | none | 3 | apo Ca placement (compare Day-3 apo 26-226, Ca at N45/P47/D168) |
| 6 | `C170_D6_P1FULL_WT20REV_3Ca` | 26-288 | `EFGDIFIRNDDDLITGSGQA` | 3 | matched reversed negative |
| 26 | `C170_D6_P1FULL_APO_1Ca` | 26-288 | none | 1 | which site receives a single ion |

Pre-stated interpretation:
- **XM2 docks on the full socket (3 Ca) and WT20 does not, with the reversed tag at the negative level.** The dockerin does not explain the P1 failure. The Day-5 conclusion stands, and the next step is another engine (Boltz-2 / Chai-1) with XM2 as positive control.
- **WT20 docks on the full socket (core ipAE ≤ 6 Å, bridge, register like XM2) and the reversed tag does not.** The truncated construct caused the native P1 failure. Pair 1 is then re-opened, and earlier P1 negatives should be repeated on 26-288.
- **WT20 rises only to the level of the reversed control, or docks only in some samples.** Report as partial; not a rescue.
- **XM2 fails on the full socket with 3 Ca.** The dockerin blocks the site or changes the socket. Then WT20 on the full socket cannot be interpreted, and Block A answers only whether the dockerin is compatible with docking.
- **1-Ca arm differs from 3-Ca arm.** If XM2 docks with 3 Ca but not with 1 Ca, check where the single ion sits; if it is in a dockerin loop, the 1-Ca result is an ion-placement artefact. If WT20 docks with 1 Ca but not with 3 Ca, extra ions disturb the interface.
- **Apo jobs**: report where each Ca sits and whether C225-C284 is formed (SG-SG < 2.5 Å). If the apo socket site (Q28/C31/D186) is occupied when the dockerin is present, while the truncated apo socket put Ca at N45/P47/D168, the alternative apo site was a truncation effect.

## Block B: XM2 tail vs length vs N-flank vs MSA, P1 socket 26-226 (6 jobs)

References: full XM2 (25 aa, tag MSA 115, docks) and XM2 cut after FE (13 aa, tag MSA 1, fails). All Block B tags are run on the same P1 socket with 1 Ca.

| # | Job | Tag | Length | What changes vs references |
|---|---|---|---:|---|
| 7 | `C170_D6_P1JR_XM2_NEXTtoFE25_pCa` | `VSQADSNPGCLDLVPNDSIFSDGFE` | 25 | native upstream residues of MDA8020158.1, ends at FE, no tail; same length as full XM2 |
| 8 | `C170_D6_P1JR_XM2_tailGS_pCa` | `LVPNDSIFSDGFEGSGSGSGSGSGS` | 25 | tail B14-25 replaced by (GS)6; same length and same B1-13 as full XM2 |
| 9 | `C170_D6_P1JR_P1WT20_P3tail_pCa` | `AQGSGTILDDDNRIFIDGFESGNTSAWSSTSP` | 32 | native P1 tag + P3 tail `SGNTSAWSSTSP` |
| 10 | `C170_D6_P1JR_XM2_tailrev_pCa` | `LVPNDSIFSDGFEPSTSSWASTNGS` | 25 | tail reversed: same composition, W kept but moved |
| 11 | `C170_D6_P1JR_XM2_toW20_pCa` | `LVPNDSIFSDGFESGNTSAW` | 20 | partial tail B14-20, ends at W20 (W20 contacts the socket in XM2) |
| 12 | `C170_D6_P1JR_XM2cutFE_NGS25_pCa` | `GSGSGSGSGSGSLVPNDSIFSDGFE` | 25 | non-native N-extension, ends at FE; length control for job 7 |

Pre-stated interpretation (always read together with the returned tag MSA depth):
- **Job 8 (GS tail) docks.** The native tail sequence is not required; length or the presence of any C-terminal extension is enough. Then the Day-5 cut-tag failure is a length/extension effect, not a tail-sequence effect.
- **Job 8 fails and job 10 (reversed tail) fails, while full XM2 docks.** The native tail sequence matters, or the MSA that the native tail recruits matters. These two cannot be separated by sequence alone; compare tag MSA depths.
- **Job 10 docks but job 8 fails.** Tail composition (for example the W or the S/T content), not residue order, is sufficient.
- **Job 11 docks.** The proximal tail through W20 is sufficient; the last five residues are dispensable.
- **Job 7 (native N-extension, ends at FE) docks, and job 12 (GS N-extension) does not.** Upstream native context, not length alone, rescues an FE-terminal tag.
- **Jobs 7 and 12 both dock.** Length 25 is sufficient and the tail is not needed.
- **Jobs 7 and 12 both fail, and job 8 docks.** A C-terminal extension is needed, and an N-terminal extension of the same length does not substitute.
- **Job 9 (native P1 tag + P3 tail) docks.** The P3 tail (or its MSA) can rescue the native P1 tag on its own socket; the P1 tag sequence is then not the reason for the P1 failure. If job 9 fails, the tail is not sufficient for the native P1 tag.
- Confounds: tag MSA depth changes with sequence and cannot be fixed on the Server; peptide length changes ipTM; the GS sequences are designed, not native; job 7 contains a Cys (parent residue) that is not expected to form a disulfide with the tag. If the MSA depth of a designed tag is 1 like the cut tag, a failure of that tag is still compatible with the MSA explanation.

## Block C: P2 flank epistasis, pos-5 = A (6 jobs)

All on the P2 socket (WP_190974567.1 33-234) with 1 Ca, motif window B11-17. Pos-5 is A in every job, because the scaffold effect is large only with A. References already run: DAFE A (`MPVQLNVAPDIFHDAFEADQ`, 0.44, core 11.4 Å) and DRFE R15A (`PVQLEVGSPPIFHDAFEADD`, 0.89, core 2.6 Å).

The two scaffolds differ in three segments: positions 1-9 (`MPVQLNVAP` vs `PVQLEVGSP`), position 10 (D vs P) and position 20 (Q vs D). The six jobs are the single-segment swaps in both directions, so each segment is tested for sufficiency (in DAFE) and necessity (in DRFE A). Note that "DAFE with the DRFE N-block 1-10" is the same sequence as "DRFE A with D20Q" (job 15), so it is included once.

| # | Job | Tag | Change |
|---|---|---|---|
| 13 | `C170_D6_P2_DAFE_D10P_pCa` | `MPVQLNVAPPIFHDAFEADQ` | DAFE, position 10 D→P |
| 14 | `C170_D6_P2_DAFE_Q20D_pCa` | `MPVQLNVAPDIFHDAFEADD` | DAFE, C-terminus Q→D |
| 15 | `C170_D6_P2_DRFEA_D20Q_pCa` | `PVQLEVGSPPIFHDAFEADQ` | DRFE A, C-terminus D→Q |
| 16 | `C170_D6_P2_DRFEA_P10D_pCa` | `PVQLEVGSPDIFHDAFEADD` | DRFE A, position 10 P→D |
| 17 | `C170_D6_P2_DAFE_N9swap_pCa` | `PVQLEVGSPDIFHDAFEADQ` | DAFE, positions 1-9 from DRFE, D10 kept |
| 18 | `C170_D6_P2_DRFEA_N9swap_pCa` | `MPVQLNVAPPIFHDAFEADD` | DRFE A, positions 1-9 from DAFE, P10 kept |

Pre-stated interpretation:
- **A segment is causal if swapping it into DAFE makes DAFE dock and swapping it out of DRFE A makes DRFE A fail.** Example: job 13 docks and job 16 fails → position 10 is the determinant.
- **Only the sufficiency direction works** (DAFE swap docks, DRFE A swap still docks): the segment helps but is redundant in the DRFE scaffold.
- **Only the necessity direction works** (DRFE A swap fails, DAFE swap still fails): the segment is needed but not sufficient; other segments cooperate.
- **No single swap changes the outcome**: the scaffold effect needs a combination of segments, or lies in a segment boundary not separated here.
- Jobs 15 and 17 together separate positions 1-9 from position 10 inside the N-block.
- Caveat: the N-terminal flank (tag residues 1-6) is poorly ordered in all P2 models (per-residue ipAE about 14-23 Å), so a positions 1-9 effect would act without a well-ordered contact, for example through AF3 priors.

## Block D: P2 native tag diversity (3 jobs)

P2 socket, 1 Ca, C-terminal 20 residues of native *Wenzhouxiangella* proteins. Chosen from the MS-detected pos-5 = R tags with the highest PSM counts in PXD021036.

| # | Job | Tag | Motif (window) | Why |
|---|---|---|---|---|
| 19 | `C170_D6_P2_WP_190976567_pCa` | `WEFFIDFTIFSDRFESGNAW` | `IFSDRFE` (B9-15) | 91 PSM, highest among R tags; has W in the tail (`SGNAW`), unusual for P2 |
| 20 | `C170_D6_P2_WP_190974593_pCa` | `TAGAYSIRSTDTLFMDRFEF` | `LFMDRFE` (B13-19) | 87 PSM; L at motif position 1 |
| 21 | `C170_D6_P2_WP_190976833_pCa` | `FALAEIIDVVFSDRFELEGP` | `VFSDRFE` (B10-16) | 28 PSM; V at motif position 1 |

Pre-stated interpretation:
- **All three dock like DRFE** (core ipAE ≤ 6 Å, bridge, DRFE register): DRFE docking is general for native P2 consensus tags, and the low PSM counts of R tags are then more likely a detection issue (trypsin cuts at the pos-5 R) than weak binding.
- **None docks**: DRFE docking depends on its own flanks; Block C then becomes the key to which flank.
- **Mixed**: compare flanks with Block C; the W-containing tail of job 19 links to Block B.
- L/V at motif position 1 docking would confirm that the relaxed pattern, not `IF`, is the right definition.

## Block E: P3 W20 (3 jobs)

P3 socket MDA8020971.1 31-201, 1 Ca, motif window B7-13. References: native P3 0.87 (full bridge 5/5); W20A 0.33 (no inter-chain H-bonds).

| # | Job | Tag | Change |
|---|---|---|---|
| 22 | `C170_D6_P3_W20F_pCa` | `LVPNDSIFSDGFESGNTSAFSSTSP` | W20F (aromatic, smaller) |
| 23 | `C170_D6_P3_W20L_pCa` | `LVPNDSIFSDGFESGNTSALSSTSP` | W20L (aliphatic) |
| 24 | `C170_D6_P3_MDA8020153_WT25_pCa` | `TGTGPALFTDGFESGNTASWSATVD` | second native P3 tag (MDA8020153.1), planned in Day 1 but not returned |

Observation from the returned MSAs, relevant here: the native P3 tag MSA has 115 sequences with W20 covered in 113; the W20A tag MSA has 20 sequences, and coverage drops after position 20 (A20 covered by 10, P25 by 0). So the W20A collapse is itself partly confounded with MSA loss. Tag MSA depth must be reported for jobs 22-24.

Pre-stated interpretation:
- **W20F and W20L dock like native**: the collapse is specific to alanine (or to the MSA change caused by W20A), and W20 is not strictly required as Trp. The "reciprocal Trp" reading of W20A is weakened.
- **W20F docks, W20L fails**: an aromatic residue is required.
- **Both fail like W20A**: W20 itself is required, consistent with a real Trp contact; an AF3 artefact is less likely but not excluded.
- **Job 24 docks**: P3 docking is not specific to one native tag. If it fails, P3 docking depends on the tag context.
- Compare with the W20A seed replicate (job 29).

## Block F: DRFE on the full P1 socket (1 job)

| # | Job | Socket | Tag | Ca |
|---|---|---|---|---|
| 25 | `C170_D6_P1FULL_DRFE_3Ca` | 26-288 | `PVQLEVGSPPIFHDRFEADD` | 3 |

On P1 26-226, DRFE reached the XM2 register in 2/5 samples but without confidence (core ipAE 14.4 and 17.7 Å). Interpretation: if DRFE docks on the full socket, the dockerin stabilises the P1 interface and Block A must be read as construct-dependent. If it stays partial or fails, the dockerin does not rescue DRFE. Read together with Block A.

## Block G: seed replicates (4 jobs)

| # | Job | Content identical to | Seed |
|---|---|---|---|
| 27 | `C170_D6_P2_DAFE_A15G_seed170601` | `C170_P2_DAFE_A15G_pCa` (Day 3, 0.73, shifted half bridge) | 170601 |
| 28 | `C170_D6_P2_DAFE_A15G_seed170602` | same | 170602 |
| 29 | `C170_D6_P3_W20A_seed170603` | `C170_P3_W20A_pCa` (Day 2, 0.33) | 170603 |
| 30 | `C170_D6_P2_NAT_DAFE_seed170604` | `C170_NAT_P2_WT20_pCa` (Day 1, 0.31-0.57 across samples) | 170604 |

These are intentional repeats with new seeds; they are the only jobs whose content matches an earlier returned job. Interpretation: pool the samples across seeds. If DAFE A15G and DAFE stay in their earlier ranges, the Day-3 ordering A < G < R in the DAFE scaffold is seed-stable. If W20A docks in the new seed, the collapse was seed-dependent and Block E must be read with that in mind. The DAFE replicate also gives the baseline seed spread for Block C.

## Duplicate check

The validator compares (protein chains, ions) of every job with all 75 returned `*_job_request.json` files from Days 1-5 (including the duplicated Day-3 DAFE A15R folder). Only the four declared seed replicates match earlier jobs. It also checks 30 jobs, unique names, AF Server dialect, at most one seed per job, standard amino acids, and that every chain equals the sequence rebuilt from the verified sources. The planned but unreturned `C170_P3_MDA8020153_WT25_pCa` has the same content as job 24; it was never returned, so job 24 is its first run. The missing Day-5 job `C170_P1JR_WP106892599_1_pCa` is not included: three other native P1 tags already failed, and more P1 tag scanning in AF3 was not recommended.

## Not included

- Another clade: no verified socket-tag pair from another clade is prepared as constructs in the repo.
- Reversed-tag controls for Block D: only needed if one of those tags docks; they can be run later.
