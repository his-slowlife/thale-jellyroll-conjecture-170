# AF3 Day-1 mmCIF Structural Audit: Ca²⁺ Coordination & Trp–Trp Geometry

**Source:** Best `ranking_score` model (`model_0.cif` / best sample) for all 29 jobs inside `folds_2026_12_28_10_42.zip` (computed 2026-12-28, exact coordinates, no fabricated values).

## 1. Trp–Trp Geometry (`NAT_P3` vs `XM3` vs `XM2` vs `XM1`)

| Job | Socket Trp (A:6) | Tag Trp (B:20) | Min ring dist (Å) | Disulfide (Å) | Interpretation |
|---|---|---|---|---|---|
| `NAT_P3_WT25_pCa` | — (Trp−) | `contacts_A=5, B=4`, **pLDDT 98.6** | — | — | Tag W20 tightly buried in pocket; tail S21–S24 adds 5 β-H-bonds (10 total) |
| `NAT_P3_MAT_WT25_pCa` | — (Trp−) | `contacts_A=5, B=4`, **pLDDT 98.9** | — | — | Identical buried W20 despite 10-aa N-term leader (10 H-bonds) |
| `XM3` (P2 Trp+ / P3 Trp+) | `contacts_A=7, B=3`, **pLDDT 97.9** | `contacts_A=0, B=0`, **pLDDT 46.1** | **16.63** | `C1–C33 = 2.03` | Socket W6 stays locked; tag W20 **ejected into solvent**. Core `IFSDGFE` docks as a short tag (7 H-bonds) |
| `XM2` (P1 Trp+ / P3 Trp+) | `contacts_A=8, B=3`, **pLDDT 94.7** | `contacts_A=6, B=2`, **pLDDT 42.1** | **14.71** | `C1–C31 = 2.02` | Socket W6 stays locked; tag W20 placement is **uncertain/disordered** (pLDDT 42.1 despite surface contacts, 14.71 Å from W6); 7 H-bonds come from `IFSDGFE` core |
| `XM1` (P3 Trp− / P1 Trp−) | — | — | — | — | **Total failure:** 3 off-register H-bonds (`G149, E128, R126`), `CA` A-only, ipTM 0.48 |

**Key finding:** In `XM3`, tag `W20` is genuinely ejected into solvent (`0` contacts, pLDDT 46.1); in `XM2`, tag `W20` is better described as **uncertain/unplaced** (pLDDT 42.1, 14.71 Å from socket `W6`, with non-specific contacts). In both cases socket `W6` remains locked in its pocket while the canonical `IFSDGFE` core docks as a short tag. Meanwhile, the double Trp-minus mismatch `XM1` fails completely.

## 2. Ca²⁺ Coordination Reproduces Experimental `3ZYP` / `8Q2A` (By Motif Class, Not Partner)

In X-ray `3ZYP`, Ca²⁺ is coordinated by strand-1 `D5:O` + `E7:OE2`, loop `S37:O/OG` + `N40:O`, and C-terminal `D206:OD1/OD2`.

The **full bidentate tag bridge** (pos-5 backbone carbonyl `O` + pos-7 `E:OE2`) appears in **exactly 5 day-1 models (4 unique complexes)**: `NAT_P3_WT25_pCa`, `NAT_P3_MAT_WT25_pCa`, `XS2`, `XM3`, and `XM2` — i.e., **every complex whose tag has canonical `IFxDGFE` with Gly at pos 5**, and **3 of the 4 unique complexes (`XS2`, `XM3`, `XM2`) are cross-species mismatches**:

| Job | Bridge? | CA pLDDT | Tag ligands (<3.2 Å) | Socket ligands (<3.2 Å) |
|---|---|---|---|---|
| `NAT_P3_WT25_pCa` | **FULL BRIDGE** | **96.0** | `B:G11:O` (2.45), `B:E13:OE2` (2.36) | `A:T2:O` (2.35), `A:F5:O` (2.35), `A:D161:OD1/OD2` (2.60/2.56) |
| `NAT_P3_MAT_WT25_pCa` | **FULL BRIDGE** | **98.2** | `B:G11:O` (2.40), `B:E13:OE2` (2.35) | `A:T12:O` (2.43), `A:F15:O` (2.34), `A:D171:OD1/OD2` (2.56/2.57) |
| `XS2` (P2 + P1 `IFIDGFE`, cross) | **FULL BRIDGE** | **98.1** | `B:G18:O` (2.45), `B:E20:OE2` (2.50) | `A:G30:O` (2.31), `A:C33:O` (2.30), `A:D184:OD1/OD2` (2.33/2.72) |
| `XM3` (P2 + P3 `IFSDGFE`, cross) | **FULL BRIDGE** | **96.4** | `B:G11:O` (2.40), `B:E13:OE2` (2.32) | `A:G30:O` (2.31), `A:C33:O` (2.30), `A:D184:OD1/OD2` (2.33/2.67) |
| `XM2` (P1 + P3 `IFSDGFE`, cross) | **FULL BRIDGE** | **89.8** | `B:G11:O` (2.61), `B:E13:OE2` (2.17) | `A:Q28:O`, `A:C31:O`, `A:D186:OD1/OD2` |
| `NAT_P2_WT20_pCa` (`IFHDAFEADQ`, pos 5 = `A`) | **HALF BRIDGE** | 90.5 | **`B:E17:OE1` (2.59) only** (`A15:O` missing) | `A:G30:O` (2.47), `A:C33:O` (2.32), `A:D184:OD1/OD2` (2.25/2.80) |
| `P2_SCR3_pCa` (ipTM 0.79) | non-canonical | 92.0 | `B:D8:OD1/OD2` (2.75/2.74) — wrong geometry; 4 off-register H-bonds (`G31-V18`, `T202-V18`, `S188-P5`) | `A:G30:O`, `A:C33:O`, `A:D184:OD1/OD2` |
| `P2_REV` (×2), `P2_IF2AA`, `P1_REV`, `P1_SCR2/3`, `XM1` | **A-only (none)** | 59.5–90.2 | **None** | Socket only |

## 3. Pre-Registered Sharp Prediction Before Day-2 Run (`C170_P2_DRFE_WP190973958_pCa`)

*Locked 2026-12-28 prior to running `day2_sharp_checks.json`.*

- **What Day 1 actually shows:** The mechanism ("Ca²⁺ clamp + β-strand complementation") looks structurally alive, **but discrimination sorts tags by motif class (`IFxDGFE`), not by cognate partner** — 3 of 4 unique full bridges are cross-species mismatches.
- **Sharp test (`DRFE`, pos 5 = `R`):** In *Wenzhouxiangella* sp. AB-CW3 (the species carrying the strongest MS evidence in Conjecture #170), 25/29 tags have `R` at pos 5 (`IFxDRFE`), not `G`.
  - **Outcome A (half-bridge, like `DAFE`):** If `C170_P2_DRFE_WP190973958_pCa` lacks the pos-5 backbone carbonyl `R:O` ligand and forms only a half-bridge (`E:OE2` only), then the canonical 6-oxygen Ca²⁺ clamp requires a small residue (`G`) at pos 5 — meaning **no *Wenzhouxiangella* consensus tag forms the canonical clamp**, directly undermining the strongest experimental anchor of #170.
  - **Outcome B (full bridge, `R:O` + `E:OE2`):** If `DRFE` forms the full bidentate bridge (consistent with monomeric X-ray `3ZYP`/`8Q2A`, which use `D:O` rather than `G:O` at pos 5), then pos-5 `G` is not required, and Pair 2's Day-1 weakness was specific to the atypical `DAFE` tag (`WP_190975311.1`).
