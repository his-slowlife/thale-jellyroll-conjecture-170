# Day-7 AlphaFold Server batch: 30 seed replicates (design, written before the run)

> AlphaFold Server outputs are governed by the AlphaFold Server Output Terms of Use (non-commercial). Cite *Abramson et al., Nature 2024* (doi:10.1038/s41586-024-07487-w).

Files:
- `protocol/alphafold_server/day7_seed_replicates.json`: 30 jobs.
- `scripts/build_day7_seed_replicates.py`: generator and validator. `python scripts/build_day7_seed_replicates.py REQUEST_DIR protocol/alphafold_server/day7_seed_replicates.json --check` re-validates the committed file. `REQUEST_DIR` is a directory of the returned `*_job_request.json` files from Days 1-6, one per job, named `<JOB_NAME>.json`. The returned archives are gitignored, so the check needs a local copy of them.

## Why this batch

The Day-6 audit ([`audit/af3_server_day6/af3_day6_report.md`](../../audit/af3_server_day6/af3_day6_report.md)) found that the native `DAFE` job returns ipTM 0.44 with the Day-1 seed and 0.89 with seed 170604 on **identical input**: a seed-to-seed spread of 0.45 ipTM and 8.8 Å core ipAE. Sample spread inside one seed does not predict it (the Day-1 samples spanned 0.31-0.57).

Every other comparison in this repository except `DAFE A15G` (3 seeds) and `W20A` (2 seeds) rests on **one seed per content**. That includes the headline positives: `DRFE` on the P2 socket, `XM2` on the P1 socket, the native P3 pair, and the Day-6 P1 rescue. Until their seed spread is known, none of the differences read as biology in Days 1-5 can be separated from the spread already measured for `DAFE`.

This batch therefore adds seeds and nothing else. **No new sequence is introduced.** Every protein chain and ion block is copied verbatim from the returned `*_job_request.json` of the source job, and the validator re-checks that byte for byte. Only `name` and `modelSeeds` differ. All 30 seeds are explicit, distinct from one another and from every seed used in Days 1-6.

## Jobs

| Source content | Label | Earlier seeds | New seeds | Earlier result | Why it is replicated |
|---|---|---:|---:|---|---|
| `C170_P2_DRFE_WP190973958_pCa` | `DRFE` | 1 | 6 | ipTM 0.90, FULL 4/5 | The headline P2 positive and the one result that refuted the pre-registered pos-5 prediction. Everything said about the `DRFE` scaffold rests on it. |
| `C170_P2_DAFE_A15R_pCa` | `DAFE_A15R` | 1 | 4 | ipTM 0.84 | The A < G < R ordering in the `DAFE` scaffold. `A` and `G` now have 2 and 3 seeds; `R` has one. |
| `C170_XM2_P1sock_P3tag_pCa` | `XM2` | 1 | 3 | ipTM 0.78, FULL 5/5 | Positive control for every P1 comparison across Days 4-6. |
| `C170_NAT_P3_WT25_pCa` | `NAT_P3` | 1 | 3 | ipTM 0.87, FULL 5/5 | The only native pair that passes Stop-Gate 2. Its Δ over the negatives is the strongest claim in the repo. |
| `C170_D6_P1JR_P1WT20_P3tail_pCa` | `P1_P3TAIL` | 1 | 3 | ipTM 0.76, FULL 5/5 | The single case where a native P1 tag is placed correctly on its own socket. |
| `C170_NAT_P2_WT20_pCa` | `NAT_DAFE` | 2 | 3 | 0.44 and 0.89 | Pins the distribution of the content that exposed the problem: 5 seeds in total. |
| `C170_P2_DRFE_R15A_pCa` | `DRFE_R15A` | 1 | 2 | ipTM 0.89 | The `DRFE` scaffold with Ala at pos 5; the other half of the epistasis argument. |
| `C170_D6_P2_WP_190976567_pCa` | `WP976567` | 1 | 2 | ipTM 0.88, FULL 4/5 | Block D native R-tag that docked. |
| `C170_D6_P2_WP_190976833_pCa` | `WP976833` | 1 | 2 | ipTM 0.89, FULL 5/5 | Block D native R-tag that docked. |
| `C170_D6_P3_W20L_pCa` | `W20L` | 1 | 2 | ipTM 0.44, native register 4/5, HALF 5/5 | The one borderline case in Block E; one seed cannot place it. |

Seeds are `170701`-`170730` in job order.

## Readout

Same definitions and thresholds as Days 1-6 (`scripts/audit_af3_day6.py` and the audits it imports): core ipAE over the motif window, bridge class at the tag's own register, motif CA RMSD to the docked reference, inter-chain backbone H-bonds, registered `contact_probs` score, inter-chain heavy-atom clashes < 2 Å. Samples are pooled per content across all available seeds.

The quantity this batch is for is the **between-seed spread of the mean**, reported per content as the range and the standard deviation of the per-seed mean ipTM and mean core ipAE, next to the within-seed sample spread.

## Pre-stated readings

- **Every replicated positive stays in its earlier range** (between-seed range of mean ipTM ≲ 0.1, no seed failing to dock). Then `DAFE` is an unstable outlier rather than the rule, the positives of Days 1-6 stand, and the Day-3/Day-6 conclusions can be kept with the caveat attached only to `DAFE`-background comparisons.
- **One or more positives show a `DAFE`-sized spread** (a seed in which the content does not dock). Then one seed × five samples is not an adequate measurement for this system at all, every single-seed difference in Days 1-5 becomes provisional, and AF3 Server should stop being used for comparisons of this kind. The repository's AF3 conclusions would then be reduced to what survives multi-seed evidence.
- **Mixed: P3 and `XM2` stable, P2 contents unstable.** Then instability is a property of the P2 socket's short tags, which is where the flank and pos-5 arguments live, and P2 needs a different engine before anything further is claimed about it.
- **`DAFE_A15R` spans the gap between `A15G` and the docked range.** Then A, G and R in the `DAFE` scaffold are one distribution, not an ordering, and the pos-5 epistasis reading is withdrawn rather than qualified.
- **`P1_P3TAIL` is unstable.** Then the one P1 rescue is not established, and the P1 failure stands without the tail explanation.
- **`W20L` docks in a new seed.** Then Block E cannot call W20 required: W20F's failure would need its own replicate before anything is concluded about the Trp.

## What this batch cannot do

It replicates seeds within one engine. It cannot show that AF3 is right, only whether it is self-consistent. A content that is stable across six seeds is still an AF3 prediction, and the cross-engine check (Boltz-2 or Chai-1 with fixed MSAs) and the apo-socket MD of Stop-Gate 1 remain the tests that would carry independent weight.
