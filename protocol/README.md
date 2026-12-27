# Protocol — Claude Conjectures #170

This directory contains the verified construct library and the pre-registered in silico / molecular dynamics (MD) protocol for testing Conjecture #170 (*"A naturally split jelly-roll domain may enable one protein to bind dozens of exported bacterial proteins"*).

## Files

- [`in_silico_md_protocol.md`](in_silico_md_protocol.md) — Full pre-registered protocol with **Stop-Gate 1** (apo-socket MD ±Ca²⁺ and N-terminal self-plugging, incorporating UCSF structural-biology review), **Stop-Gate 2** (multi-model co-folding specificity benchmark across AlphaFold 3, Boltz-2 and Chai-1, with cross-predictor agreement), **Stop-Gate 3** (holo-complex MD, two-tier ΔΔG, and Ca²⁺ dependence), minimal wet-lab validation gate, and a factual tool/license documentation table.
- [`constructs_summary.md`](constructs_summary.md) — Human-readable verification notes and table of all 45 constructs and the 10-pair native/cross-species interaction matrix.
- [`constructs.fasta`](constructs.fasta) — Exact FASTA sequences for all 45 verified constructs (sockets, native tags, structural controls, point mutants, reversed tags, and deterministic scrambles).
- [`constructs.json`](constructs.json) — Machine-readable construct manifest with source file SHA-256 hashes, per-sequence SHA-256 hashes, PDB Ca²⁺ coordination shells, and disulfide verifications.

## Reproducibility

Regenerate all construct files from downloaded Step 1 and Step 2 data:

```bash
python3 scripts/step3_select_constructs.py --data-dir /workspace/conjecture170/data
```

## Project Status & Tool Choice

This is a **non-profit, open-science research project**. Non-commercial restrictions therefore do not limit tool choice, and the best available predictors are used: **AlphaFold 3** (local weights or AlphaFold Server, with explicit Ca²⁺ ion modeling) is a first-class primary co-folding engine in Stop-Gate 2 alongside **Boltz-2** and **Chai-1**. Stop-Gate 2 requires agreement of AlphaFold 3 with at least one of Boltz-2 or Chai-1.
