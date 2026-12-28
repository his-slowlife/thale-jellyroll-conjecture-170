# ТЗ: добавление второго эксперимента (Claude Conjecture #170) на сайт `https://thale.health/`

**Дата:** 28 декабря 2026 (Asia/Saigon, UTC+7)  
**Источник истины (GitHub):** [`his-slowlife/thale-jellyroll-conjecture-170`](https://github.com/his-slowlife/thale-jellyroll-conjecture-170) (commit `56d7725`, публичный репозиторий)  
**Язык живого сайта:** английский (спокойный, безхайповый научно-инженерный стиль, идентичный `https://thale.health/` и `https://thale.health/experiment/`).  
**Критическое ограничение:** **НЕ ломать существующий URL `https://thale.health/experiment/`** — эта ссылка уже разослана в 20+ писем руководителям лабораторий по Conjecture #281.

---

## 1. Архитектура URL и навигации

1. **Существующий эксперимент (#281):** остаётся доступен по `https://thale.health/experiment/` без изменений контента (можно добавить верхнюю навигационную плашку/переключатель между Study 01 и Study 02).
2. **Новый эксперимент (#170):** создать отдельную страницу **`https://thale.health/experiment-170/`** в том же шаблоне, типографике, сетке и визуальной грамматике, что и `/experiment/`.
3. **Главная страница (`https://thale.health/`):**
   - Сохранить первый эксперимент (#281, SRL / cardiac calcium handling) без потери глубины.
   - Добавить компактный блок **«Active studies» / «Two current studies»** (две равноправные карточки или переключатель в верхней части страницы и в навигации):
     - **Study 01 — Conjecture 281:** *One extra letter in a heart gene (`SRL rs58255304`)* · Status: `Protocol v2.2.1-pre-host; seeking host lab` → `/experiment/`
     - **Study 02 — Conjecture 170:** *A naturally split bacterial protein socket (`IFxDGFE` tags)* · Status: `In silico & AF3 Day-1 audit complete; Day-2 checks & 100 ns MD next` → `/experiment-170/`
   - В шапке сайта (`header`) добавить компактные ссылки: `Overview` (`/`), `Study 01: SRL (#281)` (`/experiment/`), `Study 02: Split Jelly-Roll (#170)` (`/experiment-170/`).

---

## 2. Ассеты (рисунки) из репозитория

Скопировать 3 готовых рисунка (300 DPI PNG) из репозитория `his-slowlife/thale-jellyroll-conjecture-170` в статику сайта (например, `/img/exp170/`), оптимизировать в WebP/PNG с возможностью открытия в полном размере по клику:

1. `figures/day1/fig1_ca_coordination_vs_3zyp.png` → **Fig. 1:** *Ca²⁺ coordination shell in AF3 complexes (`NAT_P3`, `XS2`, `NAT_P2`) aligned to X-ray `3ZYP` (Kabsch RMSD 0.18–0.28 Å).*
2. `figures/day1/fig2_trp_exclusion_natp3_vs_xm3.png` → **Fig. 2:** *Tryptophan steric exclusion: buried `W20` in `NAT_P3` (pLDDT 98.6) vs solvent-ejected `W20` in `XM3` (16.63 Å from socket `W6`, pLDDT 46.1) and per-residue tag pLDDT.*
3. `figures/day1/fig3_day1_summary_iptm_hbonds_ca.png` → **Fig. 3:** *Summary of all 29 Day-1 AF3 jobs (`ipTM` vs inter-chain backbone H-bonds at `N···O ≤ 3.3 Å`, colored by Ca²⁺ bridge class).*

---

## 3. Структура и готовый англоязычный контент страницы `/experiment-170/`

Использовать ту же визуальную иерархию, что на `/experiment/`: Hero → визуальная полоса последовательности → 4-колоночная сводка → тематические секции → 3 рисунка → предзафиксированные следующие тесты → Ready / Missing / Sources / Contact.

### 3.1. Hero + Sequence Strip

```markdown
# Can one incomplete bacterial protein dock dozens of partners with a 7-letter tag?

Across hundreds of bacterial genomes, a predicted "socket" protein lacks the first β-strand of a jelly-roll domain, while dozens of exported proteins in the same cell end in a short `IFxDGFE`-like tag that resembles that missing strand. Conjecture 170 (Anthropic, 17 December 2026) proposes that the tag physically completes the socket's fold. We audited the public proteomics, ran 29 AlphaFold 3 complex tests (145 models), and built an OpenMM molecular dynamics pipeline to test where the mechanism holds—and where it might break—before touching a wet lab.
```

**Визуальный элемент (аналог полосы экзона SRL на `/experiment/`):**  
Показать две выровненные короткие аминокислотные последовательности тагов с подсветкой канонического 7-аминокислотного ядра `IFxDGFE` и консервативного триптофана `W20`:
- Short tag (*A. affigens* `WP_106889764.1`, 20 aa): `AQGSGTILDDDNR` **`IFIDGFE`**
- Long Trp+ tag (*Multivoradales* `MDA8020158.1`, 25 aa): `LVPNDS` **`IFSDGFE`** `SGNTSA` **`W`** `SSTSP`
- Подпись под полосой: *Verified C-terminal tags from `GCF_003015185.1` (short, Trp−) and `GCA_028066595.1` (long, Trp+). Highlighted: the 7-residue `IFxDGFE` motif that supplies the missing β-strand and Ca²⁺ ligands (`G:O` + `E:OE2`), and the reciprocal `W20` residue carried by long tags when the socket lacks its own tryptophan.*

### 3.2. Four-Card Summary Strip

| Label | Copy |
|---|---|
| **The question** | Does the C-terminal `IFxDGFE` tag physically complement a split jelly-roll socket via a Ca²⁺-bridged β-sheet, or is it only a sorting signal (exosortase H)? |
| **The genomic signal** | In Anthropic's survey of 199,214 genomes, 478 of 546 socket genomes carry ≥3 tags (vs 250 of 198,668 without), with a median of 36 tags per genome (76% predicted exported). |
| **The test** | In silico stress-tests first (AF3 Day 1–2 controls + 100 ns apo-socket/holo MD in OpenMM), followed by minimal *E. coli* expression and pull-down / BLI (±Ca²⁺, WT vs point mutants). |
| **Where it stands** | Public MS audit, AF3 Day-1 (29 jobs / 145 models), and OpenMM MD smoke tests are complete. Day-2 sharp checks (11 jobs) and 100 ns GPU MD are next. No wet-lab binding data yet. |

### 3.3. Section 1 — The Mechanism and Its Two Main Vulnerabilities

```markdown
## A natural SpyTag/SpyCatcher—or a sorting signal?

A canonical jelly-roll domain (such as X-ray structures `3ZYP` and `8Q2A`) uses its first β-strand to close the β-sandwich and coordinate a structural Ca²⁺ ion alongside a C-terminal aspartate and two loop carbonyls. In 546 surveyed bacterial genomes, the socket protein is missing that first strand—and dozens of exported proteins carry a C-terminal `IFxDGFE`-like tail that looks like the missing piece. Even more strikingly, tryptophan placement is reciprocal: sockets lacking a conserved N-terminal Trp pair almost exclusively with long Trp-carrying tags (6,887 long vs 34 short), while Trp-containing sockets pair with short Trp-less tags (12,769 short vs 61 long).

Two concrete ways the hypothesis could fail:
1. **Sorting-signal confound:** Exosortase H is present in all tag-rich *Xanthomonadales* genomes and very few tag-poor ones, so the C-terminal motif could be a cleavage/export signal rather than a binding tag.
2. **Apo-socket collapse:** Coevolution-trained structure predictors can hallucinate an open cleft where a β-strand is deleted; in physical molecular dynamics, an empty socket without its first strand may simply collapse.
```

### 3.4. Section 2 — Independent Data & Proteomics Audit

```markdown
## First we audited the public sequences and proteomics

- **Intact C-terminal tag in live cells (`PXD021036`):** In public mass spectrometry of *Wenzhouxiangella* sp. AB-CW3 (`GCF_014725735.1`), both the socket (`WP_190974567.1`, 1,110 PSM) and a tagged protein (`WP_190975311.1`, 1,413 PSM) are strongly detected, including 39 PSM (`q ≤ 0.05`) covering the **intact, uncleaved C-terminal tail** (`IFHDAFEADQ`). This argues against obligate C-terminal cleavage of that tag, though this specific protein carries an atypical `A` at position 5 instead of the species consensus `R` (25/29 tags).
- **Constructs & reference lock:** We verified 45 constructs across three model pairs (*A. affigens* Pair 1, *Wenzhouxiangella* Pair 2, and Trp-minus *Multivoradales* Pair 3) directly from NCBI/GTDB assemblies and RCSB `3ZYP`/`8Q2A`.
- **Supplementary data request:** On 28 December 2026, Anthropic confirmed they cannot currently share unpublished supplementary tables or scoring matrices for Conjecture 170. Everything reported here is derived independently from public genomes, public proteomics, and our own runs.
```

### 3.5. Section 3 — AlphaFold 3 Day-1 Audit (29 Jobs, 145 Models) + 3 Figures

Вставить 3 рисунка (`fig1`, `fig2`, `fig3`) с подписями и следующий точный текст (включая обязательное некоммерческое уведомление AlphaFold Server):

```markdown
## What 145 AlphaFold 3 models actually show

Raw `ipTM` scores alone were misleading: a scrambled negative control (`P2_SCR3`) scored `ipTM 0.79`, while cross-species Trp+/Trp+ mismatches (`XM2`, `XM3`) scored `0.80–0.89`. Atomic-level auditing of all 5 samples per job (145 mmCIFs + PAE matrices) resolved those paradoxes and sharply separated what holds from what does not:

- **The Ca²⁺ clamp reproduces X-ray `3ZYP`/`8Q2A` in 5/5 samples—by motif class, not partner.** Every complex whose tag carries canonical `IFxDGFE` with Gly at position 5 (`NAT_P3_WT25`, `NAT_P3_MAT`, `XS2`, `XM3`, `XM2`) forms the exact bidentate tag bridge (`G:O` at 2.40–2.65 Å + `E:OE2` at 2.17–2.50 Å ↔ socket `D:OD1/OD2` + 2 loop carbonyls; Kabsch alignment RMSD to `3ZYP` **0.18–0.28 Å**, `CA pLDDT 89–98`) in **5/5 samples**. Every scramble, reversal, `IF→AA` mutant, and double Trp− mismatch (`XM1`) forms **0/5** canonical bridges (`P2_SCR3` achieves `ipTM 0.79` via off-register H-bonds and a non-canonical `B:D8` sidechain contact). However, **3 of the 4 unique full bridges (`XS2`, `XM3`, `XM2`) are cross-species mismatches**: AF3 sorts by motif class (`IFxDGFE`), not cognate partner specificity.
- **Tryptophan steric exclusion holds.** In native `NAT_P3` (Trp− socket + Trp+ tag), tag `W20` sits tightly buried in the pocket in **5/5 samples** (`pLDDT 98.6–98.9`, 10 β-H-bonds, core/tail symmetric `ipAE` **2.65 / 3.64 Å**). In `XM3` (Trp+ socket + Trp+ tag), socket `W6` stays locked (`pLDDT 97.9`, `C1–C33` disulfide `2.03 Å`) while tag `W20` is ejected into solvent (`pLDDT 46.3 ± 1.2`, 10.4–17.2 Å from `W6`, core/tail `ipAE` **2.81 / 15.33 Å**); in `XM2`, `W20` placement is uncertain (`pLDDT 39.6 ± 1.9`, core/tail `ipAE` **5.06 / 19.90 Å**). Meanwhile, the double Trp− mismatch `XM1` fails completely (`ipTM 0.48`, 3 off-register H-bonds, `CA` socket-only). Three of five `XM2` samples without Ca²⁺ contain severe steric clashes (`W6–W20` overlap `0.57–1.20 Å`) and are excluded from structural interpretation.
- **Pair 2 (`Wenzhouxiangella`) puzzle:** The MS-verified `IFHDAFEADQ` tag (pos-5 `A`) forms **0/5** full bridges (`A15:O` sits `7.64 Å` from Ca²⁺; half-bridge via `E17:OE1` only in 3/5 samples).

> **AlphaFold Server (AlphaFold 3), 28 Dec 2026 — in-silico predictions only (1 seed × 5 samples per job).**  
> AlphaFold Server outputs are governed by the **AlphaFold Server Output Terms of Use (non-commercial)** and are not covered by the repository's open license. Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).
```

### 3.6. Section 4 — Locked Next Tests (Before Running)

```markdown
## Two decisive computational tests locked before running

1. **AF3 Day-2 sharp checks (`day2_sharp_checks.json`, 11 jobs) — pre-registered prediction on `DRFE`:**  
   In *Wenzhouxiangella* sp. AB-CW3—the species carrying the strongest MS evidence for Conjecture 170—25 of 29 tags carry **Arg** at position 5 (`IFxDRFE`), not Gly. We locked a binary prediction before running `C170_P2_DRFE_WP190973958_pCa`:
   - If `DRFE` forms only a **half-bridge** (like `DAFE`), then *trans* complementation requires a small residue at position 5, meaning **no consensus *Wenzhouxiangella* tag forms the canonical Ca²⁺ clamp**.
   - If `DRFE` forms the **full bidentate bridge** (`R:O` + `E:OE2`, mirroring `D:O` in monomeric X-ray `3ZYP`/`8Q2A`), then position-5 Gly is not required and Pair 2's Day-1 weakness was specific to the atypical `DAFE` tag.  
   The same batch tests native `NAT_P1` (`IFIDGFE`) and a full negative-control panel on `Pair 3` (`SCR1–3`, `REV`, `IF2AA`, `DE2KK`, `W20A`).

2. **Explicit-solvent OpenMM molecular dynamics (`md/`, 100 ns × 6 systems):**  
   Addresses the primary biophysical risk—whether the empty `apo-socket` (±Ca²⁺) stays open or collapses once strand 1 is absent—alongside holo controls (`NAT_P3`, `XS2`). All six starting structures (`C1–C33` disulfide locked as `CYX`) passed CPU smoke tests in OpenMM 8.6.1 (`~7.7–8.0 ns/day` on 8 Xeon CPUs) and are packaged for one-command GPU execution. An early smoke-test observation to check in 100 ns production: in `p3_apo_pCa`, Ca²⁺ releases socket `A5:O` during minimization (`4.16 Å`), whereas `p3_holo_pCa` retains all 7 protein oxygens and 8–10 inter-chain H-bonds.
```

### 3.7. Section 5 — Ready / Missing / Sources / Contact

- **Ready:** Verified 45-construct sequence lock, `PXD021036` proteomics audit, AF3 Day-1 5-sample + PAE + atomic Ca²⁺/Trp audit (`145` models), 3 publication figures, locked Day-2 batch (`11` jobs), and smoke-tested OpenMM MD pipeline (`6` systems). All public at [`github.com/his-slowlife/thale-jellyroll-conjecture-170`](https://github.com/his-slowlife/thale-jellyroll-conjecture-170).
- **Missing:** AF3 Day-2 execution (queued for daily quota reset), 100 ns GPU production MD trajectories, and—if both pass—a structural biology / biochemistry partner for *E. coli* expression and pull-down / BLI / ITC (±Ca²⁺).
- **Sources (ссылки на файлы в `his-slowlife/thale-jellyroll-conjecture-170`):**
  - [Conjecture 170 source page (Anthropic)](https://conjectures.claude.com/genome-gazing/170)
  - [Repository & protocol](https://github.com/his-slowlife/thale-jellyroll-conjecture-170)
  - [Day-1 5-sample & PAE audit (`af3_day1_5samples_pae.md`)](https://github.com/his-slowlife/thale-jellyroll-conjecture-170/blob/main/audit/af3_server_day1/af3_day1_5samples_pae.md)
  - [Day-1 atomic Ca²⁺ & Trp audit + locked `DRFE` prediction (`af3_day1_ca_trp_geometry.md`)](https://github.com/his-slowlife/thale-jellyroll-conjecture-170/blob/main/audit/af3_server_day1/af3_day1_ca_trp_geometry.md)
  - [Day-2 sharp checks JSON (`day2_sharp_checks.json`)](https://github.com/his-slowlife/thale-jellyroll-conjecture-170/blob/main/protocol/alphafold_server/day2_sharp_checks.json)
  - [OpenMM MD pipeline (`md/README.md`)](https://github.com/his-slowlife/thale-jellyroll-conjecture-170/blob/main/md/README.md)
- **Contact:** `hello@sergeigoriachev.com?subject=Thale%20170` — *Sergei Goriachev, independent researcher*.

---

## 4. Чеклист приёмки (QA)

- [ ] `https://thale.health/experiment/` открывается без редиректов-потерь и без изменений URL.
- [ ] `https://thale.health/experiment-170/` открывается, мобильная и десктопная вёрстка совпадают по стилю с `/experiment/`.
- [ ] На главной `https://thale.health/` видны оба эксперимента (#281 и #170) с честными статусами (`no wet-lab data yet`).
- [ ] Все 3 рисунка (`fig1`, `fig2`, `fig3`) загружаются чётко, без обрезанных подписей, открываются в полном размере.
- [ ] Присутствует видимое уведомление **AlphaFold Server Output Terms of Use (non-commercial)** и ссылка на *Abramson et al., Nature 2024*.
- [ ] Все числа и ссылки совпадают с коммитом `56d7725` в `his-slowlife/thale-jellyroll-conjecture-170`; нигде не заявлено, что получены мокрые экспериментальные результаты или пройдена 100 нс МД.
