# Testing a naturally split jelly-roll socket: apo-first MD and a specificity benchmark for Claude Conjecture #170

Repository: https://github.com/his-slowlife/thale-jellyroll-conjecture-170
Conjecture: https://conjectures.claude.com/genome-gazing/170

## The hypothesis

Claude Conjecture #170 proposes that some bacteria, mostly *Xanthomonadales* and *Acidobacteriota*, encode a "socket": a jelly-roll domain predicted to lack its first beta-strand. The same genomes often encode dozens of exported proteins with a C-terminal `IFxDGFE`-type tag resembling the missing strand. If the tag completes the fold by beta-strand complementation, one socket could bind many partners, a possible natural SpyTag/SpyCatcher analogue. Binding is experimentally untested, and an initial test needs no crystallography.

## What we have already checked (Steps 1–2)

Source files are locked by SHA-256 manifests; all audits are scripted.

- **Reference operon.** The *Ahniella affigens* window `NZ_CP027860.1:538,902–542,286` holds three CDS; the socket is `WP_146151713.1`. Exosortase H (`WP_106891407.1`) is present.
- **Tag count.** The page reports 87 tagged genes, but its scoring matrix is unpublished. Regex criteria give 5 (strict) to 76–96 (relaxed/broad) proteins.
- **Structures.** `3ZYP` and `8Q2A` contain a structural Ca2+. By DSSP, AlphaFold DB `A0A357KMR9` has an open strand-1 slot, whereas `A0A7W8FZL3` retains its own first strand (pLDDT 93–97).
- **Long-tag contigs.** `JALCBJ010000087.1`/`144.1` carry long Trp tags and a candidate Trp-minus socket. NCBI assigns them to *Thermoanaerobaculia bacterium*; the page says *Multivoradales*.

**Proteomics (`PXD021036`, *Wenzhouxiangella* sp. AB-CW3).** The main alternative is that the tag is an exosortase H sorting or cleavage signal. Public search results weaken this:

- The most abundant tagged protein, `WP_190975311.1` (1,413 PSM), keeps its intact C-terminal tag `IFHDAFEADQ`: 39 PSM for the C-terminal peptide (q <= 0.05; Percolator q = 0; max XCorr 8.36). Its signal peptide is undetected, consistent with a mature protein.
- The socket `WP_190974567.1` is abundant (1,110 PSM).
- `WP_190974566.1` (247 PSM), the genome's only IPTL-CTERM protein, lies 32 bp from the socket in the same operon, so exosortase H may anchor this partner rather than cleave tags.

These whole-cell lysates, searched with full trypsin, show co-expression and tag retention in one protein, not binding, and do not exclude processing of the other 21 detected tagged proteins.

## Core biophysical question and compute plan (Step 3)

We prepared 45 verified constructs: three socket–tag pairs (*A. affigens*; *Wenzhouxiangella*; long-Trp tag with Trp-minus socket), controls `3ZYP`/`8Q2A`, and negative controls. Thresholds are pre-registered.

1. **Stop-Gate 1, apo-socket MD (first test).** Predictors may use coevolution to model an open cleft that is unstable in solvent. We simulate apo sockets with and without Ca2+, N-terminus retained or trimmed, 3–5 replicas of 300–500 ns, against `3ZYP`/`8Q2A`. Readouts: beta-sheet RMSD, cleft width and SASA, native hydrogen bonds, N-terminal self-plugging. Collapse in all sockets is a NO-GO.
2. **Stop-Gate 2, co-folding specificity.** AlphaFold 3, Boltz-2 and Chai-1, with and without Ca2+, across all pairs and controls: Trp-mismatched cross-pairs, reversed tags, three scrambles, `IF→AA`, `DE→KK` and `W→A` mutants. GO requires AlphaFold 3 plus one other predictor to show native ipTM >= 0.70, at least four inter-chain beta-sheet hydrogen bonds in the `3ZYP`/`8Q2A` register, ΔipTM >= +0.15 over the best scramble or reverse, and >= +0.10 over Trp-mismatched pairs. This targets the reported ESMFold2 result that cross-genus long tags fit 33/33 times.
3. **Stop-Gate 3 and minimal wet lab.** Holo-complex MD and FEP/TI or umbrella-sampling ΔΔG, including Ca2+ dependence. If all gates pass: *E. coli* His-socket and GST/MBP-tag fusions, pull-down with Ca2+ or EDTA, then BLI or ITC.

## Collaboration

We seek a structural biologist to review the apo-socket MD design, Ca2+ placement and gate criteria and, if the gates pass, to join a wet-lab test and a joint Anthropic Exploration Grant application. The repository contains all scripts, `protocol/constructs.fasta`, the protocol, manifests and checksums.
