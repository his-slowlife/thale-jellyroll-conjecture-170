# Step 3 Verified Constructs & Control Matrix

Generated programmatically by `scripts/step3_select_constructs.py` from verified Step 1 and Step 2 data files.
Every sequence, residue range, Trp status, and experimental Ca2+ coordination shell below is derived directly from downloaded source records (see `protocol/constructs.json` for source SHA-256 hashes).

## Structural & Sequence Verification Notes

1. **Pair 1 (*Ahniella affigens*, `WP_146151713.1`, 288 aa):** RefSeq includes a 10-aa N-terminal extension relative to UniProt `A0A2P1PMF9` (278 aa, alternative GTG->M start at RefSeq pos 11). UniProt SignalP (`1..15` in `A0A2P1PMF9`) maps to `1..25` in `WP_146151713.1`, leaving mature N-terminus `C26SVAAWTGGA...` with 0 disordered residues upstream of the conserved `C26-C56` disulfide-anchored Trp31 cap. C-terminal Type I dockerin tandem repeats (`227..288`) are excluded so the jelly-roll socket core (`26..226`, 201 aa) is isolated cleanly.
2. **Pair 2 (*Wenzhouxiangella* sp. AB-CW3, `WP_190974567.1`, 303 aa / `abcw3|03504`, 307 aa):** The `PXD021036` search FASTA (`abcw3|03504`, 1,110 PSM) has a 4-aa N-terminal start extension (`MKMN`) relative to RefSeq `WP_190974567.1`. Putative signal peptide cleavage (`1..28`, `...LSLQAH|`) leaves a 4-aa native leader (`ALPT`, `29..32`) before the conserved `C33-C64` disulfide / Trp38 motif; C-terminal dockerin repeats (`235..303`) are excluded. Its native partner `WP_190975311.1` (`abcw3|04772`, 1,086 aa, 1,413 PSM) has an **experimentally verified intact C-terminal peptide** (`1051..1086`, 39 PSM at `q<=0.05` in `PXD021036`).
3. **Pair 3 (*Thermoanaerobaculia* / GTDB *Multivoradales*, `MDA8020971.1`, 201 aa):** Lacks the N-terminal `CxxxxWT` disulfide/Trp cap (Trp-minus at the pocket position; retains internal core Trp134) and has no C-terminal dockerin. Putative signal peptide cleavage (`1..20`, `...AAPAWS|`) leaves a 10-aa native leader (`VSLDVIGAAA`, `21..30`), providing a direct N-terminal competition test (`MAT` vs `NTRIM`). Native long tags on contig `JALCBJ010000087.1` (`MDA8020158.1`, `MDA8020153.1`) carry the conserved Trp 7 residues downstream of `FE`.
4. **Ca2+-binding site verification:** Experimental Ca2+ ligands (<3.0 A) are verified from `3ZYP` (`D5:O`, `E7:OE2` on strand 1; `S37:OG/O`, `N40:O` on loop; `D206:OD1/OD2` on C-terminal strand) and `8Q2A` (`D9:O`, `E11:OE2` on strand 1; `S52:O/OG`, `Q55:O` on loop; `D224:OD1/OD2` on C-terminal strand). C-terminal `DxD`/`Dxx` socket anchors (`WP_146151713.1` D211; `WP_190974567.1` D216/D217; `MDA8020971.1` D191/D192) are verified by sequence alignment to `A0A357KMR9` (`D215/D217`) and `3ZYP`/`8Q2A`. **Caveat:** Because sequence identity in the `S37/N40`-equivalent loop is ~20-25% with indels, exact indices of the loop Ca2+ ligands in each socket MUST be finalized by 3D structural superposition onto `3ZYP` and `8Q2A` before running loop-mutant MD.

## Construct Table

| ID | Group | Role | Accession | Range (1-based) | Len | Trp Status | Basis |
|---|---|---|---|---|---:|---|---|
| `CTRL_3ZYP_A` | positive_structural_control | whole_jellyroll_control | PDB:3ZYP_A | `2..218` | 217 | Whole domain (first strand ISDDFES...W10 intact) | Experimental X-ray structure (1.50 A, bound structural Ca2+) |
| `CTRL_8Q2A_A` | positive_structural_control | whole_jellyroll_control | PDB:8Q2A_A | `2..235` | 234 | Whole domain (first strand FVSDDFES...W21 intact) | Experimental X-ray structure (2.20 A, bound structural Ca2+) |
| `BENCH_A0A357KMR9_JR` | afdb_benchmark | apo_socket_benchmark | AFDB:A0A357KMR9 (UniParc UPI000E896395) | `24..234` | 211 | Socket Trp+ (W29 in full / W6 in construct; 5.5 A from edge-strand F219 in AFDB model) | In silico AFDB model (open strand-1 cleft verified by DSSP; C24-C52 disulfide 2.02 A) |
| `P1_SOCK_WP146151713_JR` | pair1_A_affigens | socket_mature_core | RefSeq:WP_146151713.1 (C7S18_RS01940; UniProt A0A2P1PMF9 +10aa N-ext) | `26..226` | 201 | Socket Trp+ (W31 in WP_146151713.1 / W6 in construct; conserved C26-C56 disulfide motif) | In silico: SignalP cleavage 1..25 (via A0A2P1PMF9 1..15); C-terminal Type I dockerin repeats 227..288 excluded |
| `P1_SOCK_WP146151713_NTRIM` | pair1_A_affigens | socket_nterm_deleted_control | RefSeq:WP_146151713.1 | `36..226` | 191 | Socket Trp-cap deleted (removes C26 and W31) | In silico N-terminal cap deletion (removes 26..35 CSVAAWTGGA) |
| `P1_SOCK_WP146151713_W31A` | pair1_A_affigens | socket_point_mutant | RefSeq:WP_146151713.1 | `26..226 (W31A)` | 201 | Socket Trp->Ala knockout | In silico point mutant (W31A in full / W6A in construct) |
| `P1_SOCK_WP146151713_D211A` | pair1_A_affigens | socket_ca_site_mutant | RefSeq:WP_146151713.1 | `26..226 (D211A)` | 201 | Socket Trp+ intact | In silico alignment-verified C-terminal Ca2+ candidate mutant (D211A in full / D186A in construct) |
| `P1_TAG_WP106889764_WT20` | pair1_A_affigens | native_short_tag | RefSeq:WP_106889764.1 (C7S18_RS00850; UniProt A0A2P1PLW5) | `660..679` | 20 | Short tag Trp- (IFIDGFE) | In silico: strict IF.DGFE motif with 0 trailing residues (modal class 62/76), UniProt SignalP 1..21, no TM, not PEP-CTERM |
| `P1_TAG_WP106889764_WT30` | pair1_A_affigens | native_short_tag_extended | RefSeq:WP_106889764.1 | `650..679` | 30 | Short tag Trp- | In silico extended 30-aa C-terminal fragment |
| `P1_TAG_WP106889764_IF2AA` | pair1_A_affigens | tag_point_mutant | RefSeq:WP_106889764.1 | `660..679 (I673A/F674A)` | 20 | Short tag Trp- | In silico hydrophobic anchor mutant (IF->AA) |
| `P1_TAG_WP106889764_D17A` | pair1_A_affigens | tag_point_mutant | RefSeq:WP_106889764.1 | `660..679 (D676A)` | 20 | Short tag Trp- | In silico motif acidic mutant (D->A) |
| `P1_TAG_WP106889764_E20A` | pair1_A_affigens | tag_point_mutant | RefSeq:WP_106889764.1 | `660..679 (E679A)` | 20 | Short tag Trp- | In silico Ca2+-ligand candidate mutant (E->A) |
| `P1_TAG_WP106889764_DE2KK` | pair1_A_affigens | tag_charge_reversal_mutant | RefSeq:WP_106889764.1 | `660..679 (D676K/E679K)` | 20 | Short tag Trp- | In silico charge-reversal negative control (DE->KK) |
| `P1_TAG_WP106889764_REV` | pair1_A_affigens | tag_reversed_control | RefSeq:WP_106889764.1 | `660..679 (reversed)` | 20 | Short tag Trp- (reversed) | In silico sequence-reversed negative control |
| `P1_TAG_WP106889764_SCR1` | pair1_A_affigens | tag_scrambled_control | RefSeq:WP_106889764.1 | `660..679 (scramble seed=17011)` | 20 | Short tag Trp- (scrambled) | In silico composition-matched scramble (seed=17011) |
| `P1_TAG_WP106889764_SCR2` | pair1_A_affigens | tag_scrambled_control | RefSeq:WP_106889764.1 | `660..679 (scramble seed=17012)` | 20 | Short tag Trp- (scrambled) | In silico composition-matched scramble (seed=17012) |
| `P1_TAG_WP106889764_SCR3` | pair1_A_affigens | tag_scrambled_control | RefSeq:WP_106889764.1 | `660..679 (scramble seed=17013)` | 20 | Short tag Trp- (scrambled) | In silico composition-matched scramble (seed=17013) |
| `P2_SOCK_WP190974567_JR_MAT` | pair2_Wenzhouxiangella | socket_mature_core | RefSeq:WP_190974567.1 (abcw3|03504, 1,110 PSM in PXD021036) | `29..234` | 206 | Socket Trp+ (W38 in WP_190974567.1 / W10 in construct; conserved C33-C64 disulfide motif) | Proteomics-detected protein (1,110 PSM, 57.98% cov); in silico putative SP 1..28 cleaved, dockerin repeats 235..303 excluded |
| `P2_SOCK_WP190974567_JR_NTRIM` | pair2_Wenzhouxiangella | socket_ntrimmed_core | RefSeq:WP_190974567.1 | `33..234` | 202 | Socket Trp+ (W38 in full / W6 in construct) | In silico N-trimmed jelly-roll core starting at conserved Cys33 |
| `P2_SOCK_WP190974567_W38A` | pair2_Wenzhouxiangella | socket_point_mutant | RefSeq:WP_190974567.1 | `33..234 (W38A)` | 202 | Socket Trp->Ala knockout | In silico point mutant (W38A in full / W6A in N-trimmed construct) |
| `P2_SOCK_WP190974567_D216A_D217A` | pair2_Wenzhouxiangella | socket_ca_site_mutant | RefSeq:WP_190974567.1 | `33..234 (D216A/D217A)` | 202 | Socket Trp+ intact | In silico alignment-verified C-terminal DD->AA Ca2+-site mutant |
| `P2_TAG_WP190975311_MS36` | pair2_Wenzhouxiangella | native_tag_ms_verified | RefSeq:WP_190975311.1 (abcw3|04772, 1,413 PSM) | `1051..1086` | 36 | Short tag Trp- (IFHDAFEADQ) | Experimental MS/MS (PXD021036): intact C-terminal tryptic peptide detected at 39 PSM (q<=0.05, max XCorr 8.36) in mature Sec-processed protein |
| `P2_TAG_WP190975311_WT20` | pair2_Wenzhouxiangella | native_short_tag | RefSeq:WP_190975311.1 | `1067..1086` | 20 | Short tag Trp- | Trimmed 20-aa window of MS-verified intact C-terminus (IFHDAFEADQ) |
| `P2_TAG_WP190975311_IF2AA` | pair2_Wenzhouxiangella | tag_point_mutant | RefSeq:WP_190975311.1 | `1067..1086 (I1077A/F1078A)` | 20 | Short tag Trp- | In silico hydrophobic anchor mutant (IF->AA) |
| `P2_TAG_WP190975311_D14A` | pair2_Wenzhouxiangella | tag_point_mutant | RefSeq:WP_190975311.1 | `1067..1086 (D1080A)` | 20 | Short tag Trp- | In silico motif acidic mutant (D->A) |
| `P2_TAG_WP190975311_E17A` | pair2_Wenzhouxiangella | tag_point_mutant | RefSeq:WP_190975311.1 | `1067..1086 (E1083A)` | 20 | Short tag Trp- | In silico Ca2+-ligand candidate mutant (E->A) |
| `P2_TAG_WP190975311_DE2KK` | pair2_Wenzhouxiangella | tag_charge_reversal_mutant | RefSeq:WP_190975311.1 | `1067..1086 (D1080K/E1083K)` | 20 | Short tag Trp- | In silico charge-reversal control (DE->KK) |
| `P2_TAG_WP190975311_REV` | pair2_Wenzhouxiangella | tag_reversed_control | RefSeq:WP_190975311.1 | `1067..1086 (reversed)` | 20 | Short tag Trp- (reversed) | In silico sequence-reversed control |
| `P2_TAG_WP190975311_SCR1` | pair2_Wenzhouxiangella | tag_scrambled_control | RefSeq:WP_190975311.1 | `1067..1086 (scramble seed=17021)` | 20 | Short tag Trp- (scrambled) | In silico composition-matched scramble (seed=17021) |
| `P2_TAG_WP190975311_SCR2` | pair2_Wenzhouxiangella | tag_scrambled_control | RefSeq:WP_190975311.1 | `1067..1086 (scramble seed=17022)` | 20 | Short tag Trp- (scrambled) | In silico composition-matched scramble (seed=17022) |
| `P2_TAG_WP190975311_SCR3` | pair2_Wenzhouxiangella | tag_scrambled_control | RefSeq:WP_190975311.1 | `1067..1086 (scramble seed=17023)` | 20 | Short tag Trp- (scrambled) | In silico composition-matched scramble (seed=17023) |
| `P3_SOCK_MDA8020971_MAT` | pair3_Multivoradales | socket_mature_core | GenBank:MDA8020971.1 (contig JALCBJ010000144.1) | `21..201` | 181 | Socket Trp- at N-terminal pocket (lacks CxxxxWT motif; retains internal core W134) | In silico: putative SP 1..20 (..AAPAWS|) cleaved; retains 10-aa native leader VSLDVIGAAA; no C-terminal dockerin |
| `P3_SOCK_MDA8020971_NTRIM` | pair3_Multivoradales | socket_ntrimmed_core | GenBank:MDA8020971.1 | `31..201` | 171 | Socket Trp- at N-terminal pocket | In silico N-trimmed jelly-roll core removing 10-aa VSLDVIGAAA leader |
| `P3_SOCK_MDA8020971_D191A_D192A` | pair3_Multivoradales | socket_ca_site_mutant | GenBank:MDA8020971.1 | `31..201 (D191A/D192A)` | 171 | Socket Trp- at N-terminal pocket | In silico alignment-verified C-terminal DD->AA Ca2+-site mutant |
| `P3_TAG_MDA8020158_WT25` | pair3_Multivoradales | native_long_trp_tag | GenBank:MDA8020158.1 (contig JALCBJ010000087.1, zinc-dependent metalloprotease) | `484..508` | 25 | Long tag Trp+ (W503 in full / W20 in 25-mer, +7 downstream of FE) | In silico long-tag C-terminus (IFSDGFESGNTSAWSSTSP + 6-aa N-flank) |
| `P3_TAG_MDA8020153_WT25` | pair3_Multivoradales | native_long_trp_tag_secondary | GenBank:MDA8020153.1 (contig JALCBJ010000087.1, PQQ-dependent sugar dehydrogenase) | `393..417` | 25 | Long tag Trp+ (W412 in full / W20 in 25-mer, +7 downstream of FE) | In silico secondary long-tag C-terminus on same contig (FTDGFESGNTASWSATVD) |
| `P3_TAG_MDA8020158_IF2AA` | pair3_Multivoradales | tag_point_mutant | GenBank:MDA8020158.1 | `484..508 (I490A/F491A)` | 25 | Long tag Trp+ intact | In silico hydrophobic anchor mutant (IF->AA) |
| `P3_TAG_MDA8020158_D10A` | pair3_Multivoradales | tag_point_mutant | GenBank:MDA8020158.1 | `484..508 (D493A)` | 25 | Long tag Trp+ intact | In silico motif acidic mutant (D->A) |
| `P3_TAG_MDA8020158_E13A` | pair3_Multivoradales | tag_point_mutant | GenBank:MDA8020158.1 | `484..508 (E496A)` | 25 | Long tag Trp+ intact | In silico Ca2+-ligand candidate mutant (E->A) |
| `P3_TAG_MDA8020158_DE2KK` | pair3_Multivoradales | tag_charge_reversal_mutant | GenBank:MDA8020158.1 | `484..508 (D493K/E496K)` | 25 | Long tag Trp+ intact | In silico charge-reversal control (DE->KK) |
| `P3_TAG_MDA8020158_W20A` | pair3_Multivoradales | tag_trp_mutant | GenBank:MDA8020158.1 | `484..508 (W503A)` | 25 | Long tag Trp->Ala knockout | In silico conserved long-tag Trp knockout (W503A / W20A) |
| `P3_TAG_MDA8020158_REV` | pair3_Multivoradales | tag_reversed_control | GenBank:MDA8020158.1 | `484..508 (reversed)` | 25 | Long tag Trp+ (reversed) | In silico sequence-reversed control |
| `P3_TAG_MDA8020158_SCR1` | pair3_Multivoradales | tag_scrambled_control | GenBank:MDA8020158.1 | `484..508 (scramble seed=17031)` | 25 | Long tag Trp+ (scrambled) | In silico composition-matched scramble (seed=17031) |
| `P3_TAG_MDA8020158_SCR2` | pair3_Multivoradales | tag_scrambled_control | GenBank:MDA8020158.1 | `484..508 (scramble seed=17032)` | 25 | Long tag Trp+ (scrambled) | In silico composition-matched scramble (seed=17032) |
| `P3_TAG_MDA8020158_SCR3` | pair3_Multivoradales | tag_scrambled_control | GenBank:MDA8020158.1 | `484..508 (scramble seed=17033)` | 25 | Long tag Trp+ (scrambled) | In silico composition-matched scramble (seed=17033) |

## Pre-Registered Interaction Matrix (Native & Cross-Species Controls)

| Pair ID | Class | Socket Construct | Tag Construct | Pre-Registered Expectation |
|---|---|---|---|---|
| `NAT_P1` | `native_short_TrpPlus` | `P1_SOCK_WP146151713_JR` | `P1_TAG_WP106889764_WT20` | BIND (short tag + Trp+ socket) |
| `NAT_P2` | `native_short_TrpPlus_MS` | `P2_SOCK_WP190974567_JR_NTRIM` | `P2_TAG_WP190975311_WT20` | BIND (MS-backed short tag + Trp+ socket) |
| `NAT_P2_MAT` | `native_nterm_competition` | `P2_SOCK_WP190974567_JR_MAT` | `P2_TAG_WP190975311_MS36` | BIND (full mature N-term + MS-detected 36-aa tag) |
| `NAT_P3` | `native_long_TrpMinus` | `P3_SOCK_MDA8020971_NTRIM` | `P3_TAG_MDA8020158_WT25` | BIND (long Trp+ tag + Trp- socket) |
| `NAT_P3_MAT` | `native_nterm_competition` | `P3_SOCK_MDA8020971_MAT` | `P3_TAG_MDA8020158_WT25` | Test 10-aa native N-term competition vs long Trp+ tag |
| `CROSS_MISMATCH_1` | `trp_incompatible_double_minus` | `P3_SOCK_MDA8020971_NTRIM` | `P1_TAG_WP106889764_WT20` | WEAK/NO BIND (neither socket nor tag supplies Trp) |
| `CROSS_MISMATCH_2` | `trp_incompatible_steric_clash` | `P1_SOCK_WP146151713_JR` | `P3_TAG_MDA8020158_WT25` | WEAK/NO BIND (Trp-Trp steric clash) |
| `CROSS_MISMATCH_3` | `trp_incompatible_steric_clash` | `P2_SOCK_WP190974567_JR_NTRIM` | `P3_TAG_MDA8020158_WT25` | WEAK/NO BIND (Trp-Trp steric clash) |
| `CROSS_SAMECLASS_1` | `same_class_cross_genus` | `P1_SOCK_WP146151713_JR` | `P2_TAG_WP190975311_WT20` | Cross-genus specificity probe (short tag <-> Trp+ socket) |
| `CROSS_SAMECLASS_2` | `same_class_cross_genus` | `P2_SOCK_WP190974567_JR_NTRIM` | `P1_TAG_WP106889764_WT20` | Cross-genus specificity probe (short tag <-> Trp+ socket) |
