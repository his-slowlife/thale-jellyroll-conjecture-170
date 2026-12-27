# In silico / MD protocol — Claude Conjecture 170 (placeholder)

Status: placeholder for Step 3. No MD or co-folding has been run yet; no thresholds below have been evaluated.

## Stop-gate structure (draft)

### Stop-Gate 0/1 — apo-socket MD stability (first gate, per structural-biology feedback)
Question: does an empty socket keep an open cleft for the missing first β-strand, or do the strands slide / collapse, or does the socket's own N-terminus plug the cleft?

- Systems: apo-socket models for 2–3 clean model sockets (e.g. the Trp-containing socket from *A. affigens* `WP_146151713.1` and the Trp-lacking socket candidate from the *Multivoradales* contig `JALCBJ010000144.1`, `MDA8020971.1`), each **with Ca²⁺ and without Ca²⁺**, with and without the native N-terminal segment where relevant.
- Observables (to be fixed before running): cleft width / strand–strand distances at the first-strand slot, β-sheet hydrogen-bond occupancy of the jelly-roll, backbone RMSD of the β-core, contacts between the N-terminal segment and the slot, Ca²⁺ coordination.
- Reference: intact jelly-roll domains (`8Q2A`, `3ZYP`) as positive controls for a stable sheet.
- Go: open cleft maintained in a pre-registered fraction of replicas/time. No-Go: cleft collapse or N-terminal self-plugging. Exact numeric thresholds will be fixed in the full protocol before any simulation is run.

Only if Stop-Gate 0/1 is passed are tag co-folding results interpreted.

### Later gates (outline)
1. Co-folding and β-sheet complementation with controls: native tag, Trp-incompatible cross pairs (short ↔ long), reversed/scrambled tags, point mutations in `IFxDGFE` and in Ca²⁺-binding residues.
2. Competition between the tag and the socket's own N-terminus.
3. Complex MD: stability of the hybrid jelly-roll sheet, β-sheet RMSD / hydrogen bonds, ΔΔG, role of Ca²⁺ by analogy with `3ZYP` / `8Q2A`.
4. Pre-registered Go / No-Go criteria before minimal wet validation (*E. coli* expression, pull-down / BLI / ITC).

Tool and model licences (including non-commercial restrictions of AlphaFold Server) will be recorded in the full protocol.
