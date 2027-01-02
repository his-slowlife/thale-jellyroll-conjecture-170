# AlphaFold Server, Day 7 — seed replicates of the headline positives

Batch: `protocol/alphafold_server/day7_seed_replicates.json`, 30 jobs, seeds 170701–170730,
submitted and returned 2 Jan 2027.
Design, written before the batch was run: `protocol/alphafold_server/day7_seed_replicates_design.md`.
Script: `scripts/audit_af3_day7.py`. Tables: `af3_day7_per_content.tsv`,
`af3_day7_per_seed.tsv`, `af3_day7_per_sample.tsv`, `af3_day7_input_verification.tsv`.

Day 6 found that `C170_NAT_P2_WT20_pCa` — native pair 2, the MS-backed tag — scores
ipTM 0.44 on the Day-1 seed and 0.89 on seed 170604 with byte-identical input. Every
comparison in Days 1–5 rests on a single seed, so that one observation put the whole
series in question. Day 7 replicates the ten headline results with 30 fresh seeds and no
new sequences: every chain was copied byte-for-byte from the returned job request of the
original job, and the validator checked this before submission. The returned requests
confirm it: 30 of 30 jobs have sequences identical to the submitted JSON and the seed that
was planned (`af3_day7_input_verification.tsv`).

All numbers below use `chain_pair_iptm[0][1]`, the socket–tag pair, not the top-level
`iptm`, which is diluted by the Ca ion token. The pipeline was checked against the Day-6
audit first: it reproduces `iptm_mean`, `ipae_core_mean`, `full_bridge` and
`motif_ca_rmsd_to_ref_mean` for all 28 Day-6 tag jobs to the printed precision.

## Result

| content | seeds | mean ipTM | min | max | between-seed range | within-seed range | verdicts |
|---|---|---|---|---|---|---|---|
| DRFE (headline P2 positive) | 7 | 0.900 | 0.898 | 0.902 | **0.004** | 0.010 | docks ×7 |
| NAT_P3 (native pair 3) | 4 | 0.870 | 0.870 | 0.870 | **0.000** | 0.000 | docks ×4 |
| DRFE_R15A | 3 | 0.889 | 0.886 | 0.892 | **0.006** | 0.010 | docks ×3 |
| WP976567 (native R-tag) | 3 | 0.873 | 0.866 | 0.878 | **0.012** | 0.010 | docks ×3 |
| XM2 (P1 socket + P3 tag) | 4 | 0.788 | 0.784 | 0.798 | **0.014** | 0.030 | docks ×4 |
| P1_P3TAIL (the one P1 rescue) | 4 | 0.748 | 0.726 | 0.756 | **0.030** | 0.040 | docks ×3, partial ×1 |
| DAFE_A15R | 5 | 0.874 | 0.838 | 0.894 | **0.056** | 0.020 | docks ×5 |
| WP976833 (native R-tag) | 3 | 0.796 | 0.724 | 0.890 | **0.166** | 0.040 | docks ×3 |
| W20L (Trp landmark → Leu) | 3 | 0.281 | 0.200 | 0.440 | **0.240** | 0.140 | fails ×3 |
| NAT_DAFE (native pair 2) | 5 | 0.700 | 0.400 | 0.892 | **0.492** | 0.260 | docks ×3, partial ×2 |

Seven of the ten contents are seed-stable by the pre-stated criterion (between-seed range
of the per-seed mean ≤ 0.10). Three are not.

## 1. AlphaFold Server is not generally seed-unstable here. The instability is confined to the marginal complexes

The pre-stated reading "one or more positives show a DAFE-sized spread, therefore one seed
× five samples is not adequate and every single-seed difference in Days 1–5 becomes
provisional" is the wrong summary of what came back. For the strong complexes the server is
close to deterministic: four independent seeds of native pair 3 give 0.870, 0.870, 0.870,
0.870, and seven seeds of the DRFE paralog span 0.898–0.902. Two of the three contents with a
large spread (W20L, native DAFE) are exactly the ones that were already sitting in the middle
of the range. So the Days 1–6 comparisons that turn on a gap between a confident positive and
a clear negative stand; the ones that turn on a difference inside the 0.4–0.8 band do not.

## 2. The instability is two discrete poses, not noise around a mean

Native DAFE across five seeds: 0.444, 0.890, 0.892, 0.400, 0.876. There is nothing in
between. The two low seeds keep the tag in the same cleft — the same ladder on socket
186/188/190 — but lose half of it: in their best samples 4 inter-chain
backbone H-bonds instead of 6–7, with the A186↔B14 pair gone, and in the rest only one or
two; motif CA RMSD 2.1–8.1 Å against 0.3–0.7 Å, and the Ca bridge never FULL, only HALF or a
non-canonical graze. The same shape appears in WP_190976833.1, which the Day-6 seed docked at 0.890
with the full six-bond ladder and which the two new seeds put at 0.780 and 0.750 with three
bonds and the register slid by one residue (A190↔B9 instead of A190↔B8). The seed does not
move the score, it picks which of two poses the model lands in, and only for tags where both
are reachable.

## 3. A tight five-sample spread says nothing about seed stability

The two seeds that later turned out to be unstable looked perfect from inside: native DAFE
seed 170604 gave 0.89 in all five samples (within-seed range 0.00), and the Day-6 seed of
WP_190976833.1 gave 0.89 in all five (range 0.00). The within-seed spread of five samples
predicts the between-seed spread not at all — compare the within-seed and between-seed
columns above. The converse does hold: a seed whose five samples disagree (native DAFE
0.29–0.51) is always one of the bad draws. So sampling more structures from one seed buys
nothing; only a second and third seed does.

## 4. The position-5 ordering, restated

The Day-3 claim was that in the DAFE scaffold position 5 orders the score A (0.57) <
G (0.75) < R (0.85), and Day 6 withdrew it because the A point moved to 0.89 on a new seed.
Day 7 can now say what is actually there, with the pos-5 variants replicated:

* **R (A15R):** 0.838, 0.894, 0.868, 0.878, 0.894 over five seeds — docks in 5/5, never a
  FULL bridge, always HALF.
* **G (A15G):** 0.754 and 0.714 over the two Day-6 seeds, HALF bridge in 10/10 samples and
  core ipAE 5.2–7.1 Å — at the edge of the docking rule, never a FULL bridge.
* **A (native):** bimodal, 0.40–0.44 or 0.88–0.89, and in the high draws the bridge is FULL.

So position 5 does not set the score of the docked pose; it sets how reliably the model finds
it. Arg pins one pose consistently, Gly pins a consistently weaker-scoring one, and the native
Ala flips. The ordering "A < G < R" is not recovered and should stay withdrawn; the A15G arm
rests on two seeds only and needs a third before anything is claimed from it.

## 5. The W20L borderline resolves against the tag, not for it

The design pre-stated that "W20L docks in a new seed, therefore Block E cannot call W20
required" would withdraw the Trp-landmark result. The opposite happened. W20L was called
partial on Day 6 at ipTM 0.44 and core ipAE 14.0 Å; the two new seeds give 0.204 and 0.200
with core ipAE 21.2 Å, and in one of them the tag binds a different site altogether (socket
residues 4–20 and 97, not the 163–167 ladder of the native pair). All three seeds fail by the
pre-stated rule. The requirement for W20 in pair 3 is strengthened, not weakened.

## 6. The single pair-1 rescue reproduces, at the threshold

Pair-1 socket + native pair-1 tag + pair-3 tail: 0.756 (Day 6), 0.754, 0.754, 0.726. Three of
the four seeds dock; the fourth crosses the pre-stated 6 Å core-ipAE line at 6.39 Å and is
scored partial. The effect is real and small, and it sits on the boundary of the rule rather
than comfortably inside it.

## 7. `has_clash` misses inter-chain clashes again

Seed 170719 of the pair-1 rescue returned two samples with 19 and 91 inter-chain heavy-atom
pairs closer than 2.0 Å, the closest at 0.55 Å, while AF3's own `has_clash` flag is 0.0 for
all five samples and ipTM stays at 0.71–0.75. This is the second independent instance after
the Day-6 `XM2_toW20` job (66–99 clashing pairs, `has_clash` = 0). Geometry has to be checked
from the mmCIF; the server's flag does not do it.

## What this changes in the protocol

* Any claim from AlphaFold Server needs at least three seeds. A positive counts only if it
  docks in every seed, with a FULL or HALF bridge in the majority of samples of each.
* Single-seed differences inside the 0.4–0.8 band are not evidence. That covers the Day-3
  position-5 ordering (withdrawn), the Day-6 W20L "partial" (now a failure) and any future
  comparison of two middling tags.
* Differences between a confident positive (≥ 0.87, FULL bridge, register RMSD < 0.7 Å) and a
  clear negative survive. Pair 3's Δ = +0.49 over its best negative, the DRFE result, the XM2
  control and the pair-1 native failure all rest on seeds that reproduce.
* Clash counts must come from the coordinates in every batch, not from `has_clash`.

## What this batch cannot do

This is self-consistency within one engine. It shows that the server returns the same answer
for the same input, not that the answer is right. The independent tests are unchanged and both
still unrun: Stop-Gate 1, the apo-socket MD ±Ca²⁺, which asks whether the open socket survives
outside AlphaFold at all; and a second co-folding engine (Boltz-2 or Chai-1) on the same
inputs with fixed MSAs, which Stop-Gate 2 requires for a GO.

---

Structure predictions in this audit were produced with the AlphaFold 3 Server
(non-commercial use only). Abramson et al., *Nature* 2024, doi:10.1038/s41586-024-07487-w.
