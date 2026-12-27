# Data Request Draft — Claude Conjectures #170

Status: internal working document. Nothing in this file has been sent. The email in Section 2 is a **DRAFT — DO NOT SEND WITHOUT EXPLICIT APPROVAL**.

All numbers below are taken from our Step 1 and Step 2 audits (`audit/step1_audit_summary.md`, `audit/step2_pxd021036_summary.md`) and from the conjecture page (v3, released 2026-12-17). Page statements are marked [page]; our own computations are marked [calc].

## Section 1 — Missing data identified in Steps 1–2

### 1. Nine-position scoring matrix and the 87 tagged genes of *Ahniella affigens*
- **Missing:** the "nine-position matrix trained only on whole domains" [page] used to score motifs, and the exact list of 87 locus tags counted as tagged in *A. affigens* (`GCF_003015185.1`, chromosome `NZ_CP027860.1`).
- **Why it matters:** the matrix is not published on the page. In the RefSeq proteome (4,590 proteins) [calc], no regex we tested reproduced 87: strict `IF.DGFE` gives 5 proteins, the primary relaxed criterion `.F.[DN][GS]FE(.{0,1})$` gives 76, the broad criterion gives 96, and the relaxed motif within 25 residues of the C-terminus gives 89. In the 76-protein set, position 1 is more often L (33) or V (23) than I (12). Without the matrix and the gene list, the tagged set cannot be reproduced exactly, and downstream counts (export signals, exosortase co-occurrence) depend on which set is used.

### 2. Table of 576 tag-rich genomes and GTDB ↔ NCBI mapping
- **Missing:** the full table of 576 tag-rich genomes, including the 162 that lack a detected socket [page], with genome identifiers, tag counts, socket calls, and the mapping between GTDB taxonomy and NCBI assembly/contig accessions.
- **Why it matters:** NCBI records list `JALCBJ010000087.1` and `JALCBJ010000144.1` as *Thermoanaerobaculia bacterium* (assembly `GCA_028066595.1`) and `JBGPBV010000002.1` as *Vicinamibacteria bacterium* (assembly `GCA_041481445.1`), whereas the page labels them *Multivoradales* and *Fen-336*. We could not verify GTDB taxonomy directly (the GTDB API returned 404). A mapping table would confirm that our Pair 3 model system uses the intended contigs and would let us check the 162 socket-negative tag-rich genomes without redoing the genome-wide search.

### 3. Identity of the AlphaFold socket models
- **Missing:** the accessions of all four socket models evaluated on the page.
- **Why it matters:** the page states that "three of four socket models aligned with TtX122B only from a point between its residues 39 and 50 (the fourth did not align)", and that A0A357KMR9 is "the clearest of three models", with the chain's own low-confidence N-terminal residues lying in the strand's place "in the other two models". The inputs list "four sockets, among them A0A357KMR9 and A0A1G6YD17". The data block lists six AlphaFold DB accessions, described as "whole domains, sockets, and the cohesin-like partner": three whole domains (`A0A7C5G353`, `D9PLQ0`, `A0A0Q9L7W7`) and `A0A357KMR9`, `A0A1G6YD17`, `A0A7W8FZL3`. Our DSSP audit [calc] found: `A0A357KMR9` has an open strand-1 slot; `A0A1G6YD17` residues 21–22 (pLDDT 50–53) form beta-bridges with 198/197 near strand 191–200; `A0A7W8FZL3` has its own strand 24–33 (pLDDT 93–97) paired with C-terminal strand 140–146, so it is unlikely to be a socket missing strand 1 and may be the cohesin-like partner. Knowing which models were the four sockets, and which was the fourth, determines which AlphaFold DB models are valid apo-socket starting points for Stop-Gate 1.

### 4. ESMFold2 co-folding pairs and mutation panel
- **Missing:** the exact socket–tag pairs behind the ESMFold2 results (long tags 33/34 and short tags 14/17 in the correct register; reversed or shuffled controls 0/48 confident; long tags from other genera 33/33), the single-residue substitution panel, and the corresponding OpenDDE results.
- **Why it matters:** the page itself notes that long tags from other genera fit just as readily (33/33) and that most single-residue changes still fit. Re-running the same pairs in our Stop-Gate 2 benchmark (AlphaFold 3 + Boltz-2 + Chai-1, with scrambled, reversed, Trp-mismatched and point-mutant controls) would show directly whether the lack of specificity is predictor-specific, and would avoid duplicating the original co-folding work.

### 5. RNA-seq and proteomics analyses mentioned as inputs
- **Missing:** summary outputs, library accessions, or analysis notes for the RNA libraries from 41 species, and any internal analysis of proteomics dataset `PXD021036`.
- **Why it matters:** the page lists both as inputs and states that socket-gene RNA read depth was compared with tagged genes and that tagged proteins were sought in the proteomic data, but reports no results from either. Our Step 2 audit of the public `PXD021036` search results (`Wenzhouxiangella` sp. AB-CW3) found the intact C-terminal tag peptide of `WP_190975311.1` (39 PSM at q <= 0.05), the socket `WP_190974567.1` (1,110 PSM), and the socket's operon partner `WP_190974566.1` (247 PSM), the only IPTL-CTERM protein in that genome. Knowing what the original analysis found would show whether these observations agree and would avoid repeating it. The public search used full trypsin, so a semi-tryptic re-search of the raw files would also be needed to assess processing of the other detected tagged proteins.

## Section 2 — Email draft

> **DRAFT — DO NOT SEND WITHOUT EXPLICIT APPROVAL**

**To:** claude-conjectures@anthropic.com
**Subject:** Claude Conjectures #170 — request for supplementary data for an independent reproducibility check

Dear Claude Conjectures team,

I am independently checking Conjecture #170 ("A naturally split jelly-roll domain may enable one protein to bind dozens of exported bacterial proteins") as a non-profit, open-science project. Our audit scripts, manifests, SHA-256 checksums and summaries are public at https://github.com/his-slowlife/thale-jellyroll-conjecture-170.

To reproduce the reported results without duplicating work, could you share the following supplementary material, if available?

1. The nine-position scoring matrix trained on whole domains, and the list of 87 tagged locus tags in *Ahniella affigens* (`GCF_003015185.1`). With regular-expression criteria we obtain between 5 (strict `IF.DGFE`) and 76–96 (relaxed/broad) tagged proteins, but not exactly 87.
2. The table of 576 tag-rich genomes, including the 162 without a detected socket, and the mapping between GTDB taxonomy and NCBI assembly/contig accessions. NCBI lists `JALCBJ010000087.1`/`JALCBJ010000144.1` as *Thermoanaerobaculia bacterium* and `JBGPBV010000002.1` as *Vicinamibacteria bacterium*, while the page labels them *Multivoradales* and *Fen-336*.
3. The accessions of the four socket models evaluated. The data block lists `A0A357KMR9`, `A0A1G6YD17` and `A0A7W8FZL3` besides the three whole domains; in our DSSP analysis `A0A7W8FZL3` has a high-confidence first beta-strand (pLDDT 93–97), so it may be the cohesin-like partner. Which model was the fourth socket?
4. The exact ESMFold2 socket–tag pairs and single-residue substitution panel behind the 33/34, 14/17, 0/48 and 33/33 results, plus any OpenDDE outputs, so we can compare them with our multi-predictor specificity benchmark.
5. Summary outputs or accessions for the RNA libraries from 41 species, and any analysis of `PXD021036`. In the public `PXD021036` search results we found the intact C-terminal tag of the most abundant tagged protein, co-expression of the socket, and a single IPTL-CTERM operon partner next to the socket.

Thank you for considering this request.

Best regards,
Sergio Goriachev
