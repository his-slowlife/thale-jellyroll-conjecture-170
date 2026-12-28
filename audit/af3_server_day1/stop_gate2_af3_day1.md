# Stop-Gate 2 — AlphaFold Server day 1 audit (2026-12-28)

**Source:** user-provided `summary_user.md` + `af3_day1_scores.tsv` (29 jobs; 1 seed × 5 samples; metric = ipTM socket–tag of best `ranking_score` sample).  
**Protocol:** `protocol/in_silico_md_protocol.md` §4.3. Thresholds were **not** changed after seeing results.  
**β-sheet H-bond counts / strand register:** not computed in this TSV (not available from the score table alone).

## Coverage gaps

| Item | Status |
|---|---|
| `C170_NAT_P1_WT20_pCa` | Missing (quota) |
| Pair 3 SCR / REV / IF2AA / DE2KK | Not in day-1 set |
| DE2KK (any pair) | Not run |
| ≥5 seeds | Only 1 seed per job |

## Pre-registered checks (numbers from TSV)

### Pair 2 (MS-backed) — decisive for specificity

| Metric | Threshold | Observed | Pass? |
|---|---|---|---|
| Native WT ipTM | ≥ 0.70 | **0.57** (`NAT_P2_WT20_pCa`) | **No** |
| Mean interface PAE | ≤ 6.0 Å | 2.94 Å | Yes (alone insufficient) |
| ΔipTM vs best SCR/REV | ≥ +0.15 | **−0.22** (0.57 vs SCR3 **0.79**) | **No** |
| IF→AA drop | ≥ 0.15 | **0.20** (0.57 → 0.37) | Yes |
| DE→KK drop | ≥ 0.15 | not run | — |

Replicate noise: `P2_REV_pCa` **0.70** vs `P2_REV_pCa_2` **0.51** (spread **0.19** > 0.15 specificity margin).

### Trp complementarity / cross pairs

| Comparison | Threshold | Observed | Pass? |
|---|---|---|---|
| Native Pair 3 NTRIM vs best Trp-mismatch | ΔipTM ≥ +0.10 | **−0.02** (0.87 vs XM3 **0.89**) | **No** |
| Best overall complex | — | **XS2** (P2 socket + P1 tag) **ipTM 0.92** | Cross beats MS native |

### Pair 1 / Pair 3 notes

- Pair 1: only `NAT_P1_WT20_mCa` **ipTM 0.28**; pCa native missing. P1 SCR/REV max **0.42** (pCa) — native not above negatives even allowing Ca mismatch.
- Pair 3 NTRIM **0.87** / MAT **0.91** pass absolute ipTM ≥ 0.70, but fail specificity vs XM3 / XS2 pattern.
- Ca²⁺: large effect on Pair 3 NTRIM (mCa 0.48 → pCa 0.87); **no** Ca effect on Pair 2 WT20 (0.57 / 0.57).

## Decision (AF3 only)

**NO-GO for Stop-Gate 2 on AlphaFold 3** under pre-registered criteria: co-folding does not prefer the MS-backed native tag over scramble/reverse/cross tags; absolute native Pair 2 ipTM is below 0.70; noise on one reverse replicate exceeds the specificity margin.

Protocol GO requires the criteria to hold in **AF3 and** at least one of Boltz-2 / Chai-1. AF3 failure alone blocks a Stop-Gate 2 GO regardless of other engines.

## What this does **not** overturn

Genomic co-occurrence, C-terminal motif enrichment, Trp reciprocity, and intact mature-tag proteomics (`PXD021036`) remain as observational facts. This run argues against **predicted sequence-specific β-complementation as scored by AF3 ipTM**, not against those observations.
