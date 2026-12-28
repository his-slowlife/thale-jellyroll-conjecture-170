# AF3 Day-1 mmCIF Structural Audit: Ca²⁺ Coordination & Trp–Trp Geometry

**Source:** Best `ranking_score` model (`model_0.cif` / best sample) for all 29 jobs inside `folds_2026_12_28_10_42.zip` (computed 2026-12-28, exact coordinates, no fabricated values).

## 1. Trp–Trp Paradox Resolved (Steric Exclusion Holds in AF3)

| Job | Socket Trp (A:6) | Tag Trp (B:20) | Min ring dist (Å) | Disulfide (Å) | Interpretation |
|---|---|---|---|---|---|
| `NAT_P3_WT25_pCa` | — (Trp−) | `contacts_A=5, B=4`, **pLDDT 98.6** | — | — | Tag W20 tightly buried in pocket; tail S21–S24 adds 5 β-H-bonds (10 total) |
| `NAT_P3_MAT_WT25_pCa` | — (Trp−) | `contacts_A=5, B=4`, **pLDDT 98.9** | — | — | Identical buried W20 despite 10-aa N-term leader (10 H-bonds) |
| `XM3` (P2 Trp+ / P3 Trp+) | `contacts_A=7, B=3`, **pLDDT 97.9** | `contacts_A=0, B=0`, **pLDDT 46.1** | **16.63** | `C1–C33 = 2.03` | Socket W6 stays locked; tag W20 **ejected into solvent**. Core `IFSDGFE` docks as a short tag (7 H-bonds) |
| `XM2` (P1 Trp+ / P3 Trp+) | `contacts_A=8, B=3`, **pLDDT 94.7** | `contacts_A=6, B=2`, **pLDDT 42.1** | **14.71** | `C1–C31 = 2.02` | Socket W6 stays locked; tag W20 **displaced/disordered** (7 H-bonds from `IFSDGFE` core) |
| `XM1` (P3 Trp− / P1 Trp−) | — | — | — | — | **Total failure:** 3 off-register H-bonds (`G149, E128, R126`), `CA` A-only, ipTM 0.48 |

**Key finding:** AF3 **does** enforce Trp steric exclusion. `XM2`/`XM3` do not pack two Trps into the pocket; they score high solely because a free 25-aa peptide can dock its canonical `IFSDGFE` core into the short-tag slot while dangling the C-terminal `SGNTSAWSSTSP` tail disordered into solvent (pLDDT 42–46). Meanwhile, the double Trp-minus mismatch `XM1` fails completely.

## 2. Ca²⁺ Coordination Reproduces Experimental `3ZYP` / `8Q2A`

In X-ray `3ZYP`, Ca²⁺ is coordinated by strand-1 `D5:O` + `E7:OE2`, loop `S37:O/OG` + `N40:O`, and C-terminal `D206:OD1/OD2`.

| Job | Bridge? | CA pLDDT | Tag ligands (<3.2 Å) | Socket ligands (<3.2 Å) |
|---|---|---|---|---|
| `NAT_P3_WT25_pCa` | **BRIDGE** | **96.0** | `B:G11:O` (2.45), `B:E13:OE2` (2.36) | `A:T2:O` (2.35), `A:F5:O` (2.35), `A:D161:OD1/OD2` (2.60/2.56) |
| `NAT_P3_MAT_WT25_pCa` | **BRIDGE** | **98.2** | `B:G11:O` (2.40), `B:E13:OE2` (2.35) | `A:T12:O` (2.43), `A:F15:O` (2.34), `A:D171:OD1/OD2` (2.56/2.57) |
| `XS2` (P2 + P1 `IFIDGFE`) | **BRIDGE** | **98.1** | `B:G18:O` (2.45), `B:E20:OE2` (2.50) | `A:G30:O` (2.31), `A:C33:O` (2.30), `A:D184:OD1/OD2` (2.33/2.72) |
| `XM3` (P2 + P3 `IFSDGFE`) | **BRIDGE** | **96.4** | `B:G11:O` (2.40), `B:E13:OE2` (2.32) | `A:G30:O` (2.31), `A:C33:O` (2.30), `A:D184:OD1/OD2` (2.33/2.67) |
| `NAT_P2_WT20_pCa` (`IFHDAFEADQ`) | BRIDGE (partial) | 90.5 | **`B:E17:OE1` (2.59) only** (pos-5 `A15:O` missing) | `A:G30:O` (2.47), `A:C33:O` (2.32), `A:D184:OD1/OD2` (2.25/2.80) |
| `P2_SCR3_pCa` (ipTM 0.79) | non-canonical | 92.0 | `B:D8:OD1/OD2` (2.75/2.74) — wrong geometry; 4 off-register H-bonds (`G31-V18`, `T202-V18`, `S188-P5`) | `A:G30:O`, `A:C33:O`, `A:D184:OD1/OD2` |
| `P2_REV` (×2), `P2_IF2AA`, `P1_REV`, `P1_SCR2/3`, `XM1` | **A-only** | 59.5–90.2 | **None** | Socket only |

## 3. Updated Scientific Interpretation

- **Conjecture #170's core structural mechanism is much more alive than raw day-1 ipTM suggested.** Canonical `IFxDGFE` tags reproduce the exact `3ZYP`/`8Q2A` bidentate Ca²⁺ clamp (`G:O` + `E:OE2` ↔ socket `D:OD1/OD2` + 2 loop `O`s) and form 9–10 clean β-sheet H-bonds; the socket `C–C` disulfide cap (`2.01–2.08 Å`) stays intact; Trp steric exclusion holds (`XM1` fails completely; `XM2/XM3` eject tag `W20` into solvent).
- **Why day-1 ipTM looked like a wipeout:** (1) Pair 2's MS-selected tag (`IFHDAFEADQ`) lacks the `G:O` Ca²⁺ ligand (`A` at pos 5); (2) `P2_SCR3` got an inflated ipTM (0.79) despite off-register H-bonds and non-canonical `D8` Ca²⁺ contact; (3) `XM2/XM3` docked the `IFSDGFE` core while dangling the Trp tail into solvent.
- **What Day 2 (`day2_sharp_checks.json`, 11 jobs) now decisively tests:** `NAT_P1_WT20_pCa` (canonical `IFIDGFE` on its own socket), `P2_DRFE_WP190973958` (consensus `R` at pos 5), and whether Pair 3's 10 H-bonds + `G11:O/E13:OE2` Ca²⁺ bridge collapse under `SCR1–3`, `REV`, `IF2AA`, `DE2KK`, and `W20A`.
