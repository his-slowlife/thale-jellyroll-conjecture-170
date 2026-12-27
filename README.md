# Thale × Claude Conjecture 170

**Independent verification and pre-host in silico / molecular-dynamics (MD) protocol for a naturally split jelly-roll socket and C-terminal `IFxDGFE`-type tags.**

Project tests [Claude Conjecture Genome Gazing 170](https://conjectures.claude.com/genome-gazing/170): *"A naturally split jelly-roll domain may enable one protein to bind dozens of exported bacterial proteins"* (page v3, status "conjecture", released 2026-12-17).

## Hypothesis

In some bacteria (mainly *Xanthomonadales* and *Acidobacteriota*) the conjecture page reports a "socket" protein with a predicted jelly-roll domain lacking its first β-strand, and, in the same genomes, dozens of exported proteins carrying a C-terminal `IFxDGFE`-type tag that resembles the missing strand. The hypothesis is that the tag physically completes the socket fold (β-strand complementation), letting one socket bind dozens of partners — potentially a natural analogue of SpyTag/SpyCatcher.

## Project goal

1. Test the key vulnerabilities of Conjecture #170 on open data before any spending.
2. Produce a clear, technically convincing structural-modelling and MD task for an external structural biologist, with a view to a joint Anthropic Exploration Grant application.

All results below are **in silico / database audits**. Nothing here is experimental evidence for or against physical binding.

## Core vulnerabilities

1. **Exosortase H confound (sorting vs binding).** Tag-rich *Xanthomonadales* genomes almost always carry exosortase H. The C-terminal tag could be an ordinary sorting/cleavage signal (like PEP-CTERM / MYXO-CTERM) rather than a socket ligand.
2. **Socket N-terminus problem.** In 112 of 163 genomes with short tags, the predicted socket region overlaps the median tag region, and in 2 of 4 AlphaFold models the socket's own N-terminal tail occupies the place of the missing β-strand.
3. **Weak specificity in baseline co-folding.** On the page, ESMFold2 placed long tags from other genera in the socket just as readily (33/33), and most single substitutions still fit. Co-folding alone is insufficient; strict negative controls and energetics/dynamics are required.
4. **Common origin.** The Trp-based complementarity (short vs long tags) could have been fixed phylogenetically without physical binding.

## Expert feedback: apo-socket stability is the first MD stop-gate

A structural biologist (Artur, UCSF) noted that, by analogy with split GFP, the case is not conceptually implausible, but jelly-roll carries a high risk that AlphaFold/ESMFold does not "understand" a deletion in the middle of the fold: coevolution can fill in an empty structure without lowering scores, while in real MD the strands may slide and the empty socket (apo-socket) may simply collapse. He also noted that #170 is among the cheapest conjectures to test experimentally (no structure solution needed), so competition is likely.

**Consequence for this project:** the stability of the apo-socket in MD — whether the open cleft is maintained, with and without Ca²⁺, or whether the strands collapse / the socket's own N-terminus plugs the cleft — is the **first stop-gate**, run before any interpretation of co-folding with tags. See [protocol/README.md](protocol/README.md).

## Step 1 audit summary

Full report: [audit/step1_audit_summary.md](audit/step1_audit_summary.md); machine-readable: [audit/step1_audit.json](audit/step1_audit.json).
Labels: **[page]** = stated on the #170 page; **[db]** = database record; **[calc]** = our own computation/heuristic.

### Downloads
- Manifest: 106 records, 102 OK, 4 UNAVAILABLE (UniProtKB FASTA for `A0A7C5G353`, `D9PLQ0`, `A0A0Q9L7W7`, `A0A357KMR9`; these UniProtKB entries are inactive/deleted; sequences recovered from UniParc UPI001775A76B, UPI0001DE4C92, UPI0006F5EEF3, UPI000E896395 and identical to the AlphaFold DB sequences).
- NCBI genome files: MD5 matches NCBI `uncompressed_checksums.txt` (feature_table MD5 is not listed there). `sha256sum -c` OK for all listed files.

### Confirmed
- **Socket operon, *Ahniella affigens* `NZ_CP027860.1:538,902–542,286` [db]:** exactly 3 CDS, all on the + strand, 17 bp gaps: `C7S18_RS01940` (`WP_146151713.1`, 288 aa, "dockerin type I domain-containing protein"), `C7S18_RS01945` (`WP_106889956.1`, 145 aa), `C7S18_RS01950` (`WP_106889957.1`, 681 aa). [calc] BLASTP: `WP_146151713.1` vs socket model `A0A1G6YD17`: 33.9% identity over 292 aa, E=2.2e-31 — the socket is the first gene of the window. UniProt SignalP signal peptides annotated for the operon proteins.
- **Exosortase H present [db]+[calc]:** `C7S18_RS09880`, `xrtH`, `WP_106891407.1`, 168 aa, ~2.02 Mb from the socket operon; the only hit in the proteome for `TIGR04177` (E=7.2e-59) and `PF09721` (E=1.3e-12). Also annotated: `C7S18_RS22075` (`WP_106893610.1`, exosortase H-associated membrane protein).
- **Tag C-termini [calc]:** in the primary relaxed set of 76 proteins, 62 have 0 residues after `FE` and 14 have 1; no TM helix / basic tail downstream; UniProt TM annotation 0/76. Of 46/76 with a UniProt record, 45 carry a UniProt SignalP signal annotation.
- **PDB [db]/[calc]:** `8Q2A` (2.2 Å, Ca), `3ZYP` (1.5 Å, Ca neighbours Asp5, Glu7, Ser37, Asn40, Asp206), `6SXT` (1.466 Å, no Ca), `2Y3N` (1.9 Å).
- **Contigs:** `JALCBJ010000087.1` has two long tags with Trp (`MDA8020153.1`, `MDA8020158.1`); `JALCBJ010000144.1` has candidate socket `MDA8020971.1` (201 aa; BLASTP vs `A0A357KMR9` E=9.3e-06); `JBGPBV010000002.1` (unannotated; Prodigal 92 ORFs) has `ORF_87` (612 aa; BLASTP vs `A0A357KMR9` E=1.2e-10).

### Discrepancies, gaps and red flags
- **87 tagged genes not reproduced [calc].** The page's "nine-position matrix trained only on whole domains" is not published. In the RefSeq proteome (4,590 proteins): strict `IF.DGFE` → 5; `.F.DGFE.?$` → 20; `.F.[DN]GFE.?$` → 46; primary relaxed `.F.[DN][GS]FE(.{0,1})$` → 76; broad → 96; motif end within 25 residues of the C-terminus → 89. No tested criterion gives exactly 87. In the primary set, motif position 1 is L 33, V 23, I 12, M 5, Q 2, E 1 — "IFxDGFE" is a label, not a strict consensus in this genome.
- **Sorting-confound signal in UniProt:** `WP_106893190.1` (`...SILFADSFE`) and `WP_106893518.1` (`...PLFVDSFES`), both in the primary tag set, are labelled "PEP-CTERM sorting domain-containing protein" (the `PF07589` PEP-CTERM HMM gives no hits at E<1e-3).
- **Contig taxonomy differs from NCBI:** `JALCBJ010000087.1` / `JALCBJ010000144.1` are *Thermoanaerobaculia bacterium* (`GCA_028066595.1`); `JBGPBV010000002.1` is *Vicinamibacteria bacterium* (`GCA_041481445.1`). The page's "Multivoradales" / "Fen-336" are presumably GTDB names; GTDB taxonomy not verified (GTDB API 404).
- **AlphaFold DB "socket" models [calc, DSSP]:** `A0A357KMR9` — consistent with a free first-strand slot; `A0A1G6YD17` — N-terminal residues 21–22 (pLDDT 50–53) form β-bridges with 198/197 in strand 191–200; `A0A7W8FZL3` — its own strand 24–33 (pLDDT 93–97) pairs with C-terminal strand 140–146, so it is unlikely to be a socket missing strand 1 (possibly the "cohesin-like partner" in the page's data block; not confirmed).
- **Undisclosed data on the page:** proteomics `PXD021036` and RNA-seq libraries from 41 species are mentioned as inputs, but no results from them are reported; 162/576 tag-rich genomes lack a detected socket.

## Repository layout

| Path | Content |
|---|---|
| `scripts/download_data.py` | Downloads the reference genome, contigs, PDB, AlphaFold DB, UniProt and InterPro records; writes `data/manifest.json` and `data/SHA256SUMS`. Standard library only. |
| `scripts/audit_step1.py` | Step 1 audit (operon, tag counts, exosortase H HMMs, contigs, PDB, AlphaFold models). |
| `data/manifest.json`, `data/SHA256SUMS` | Provenance and SHA-256 lock of every downloaded file (paths relative to the repository root). |
| `audit/` | Step 1 outputs: summary, JSON, operon window genes, tagged proteins, contig ORF tables. |
| `protocol/` | In silico / MD protocol with stop-gates (placeholder; Step 3). |

Raw downloaded data (`data/genome/`, `data/contigs/`, `data/pdb/`, `data/alphafold/`, `data/uniprot/`, `data/interpro/`, `source/`) and scratch outputs are intentionally not committed; they are reproduced by the scripts and verified against `data/SHA256SUMS`.

## Reproduction

```bash
git clone https://github.com/his-slowlife/thale-jellyroll-conjecture-170.git
cd thale-jellyroll-conjecture-170

# 1. Download reference data (standard library only)
python3 scripts/download_data.py
# Note: re-running rewrites data/manifest.json (download timestamps change);
# compare file hashes, not the manifest bytes:
sha256sum -c data/SHA256SUMS

# 2. Step 1 audit
python3 -m venv .venv
.venv/bin/pip install biopython numpy
# also requires BLAST+ (blastp, makeblastdb), HMMER (hmmsearch), Prodigal, DSSP (mkdssp)
.venv/bin/python scripts/audit_step1.py
```

Compared with the original Step 1 run, the scripts were changed only so that the repository root is derived from the script location (instead of a hard-coded path) and the download script writes the manifest and checksums to `data/`. Analysis logic and thresholds are unchanged. `audit/step1_audit_summary.md` is a written report of `audit/step1_audit.json`; it is not generated by the script.

## Scientific-rigour rules

- No invented numbers, sequences, accessions, binding energies or citations; uncomputed quantities are stated as not computed, and own estimates are labelled as calculated.
- Thresholds and controls are fixed before inspecting results.
- In silico predictions are kept separate from experimental facts.
- Licences of all tools and models are checked, including non-commercial restrictions of AlphaFold Server if used.

## Status

- Step 1 (data collection and audit): done.
- Step 2 (exosortase H confound in proteomics `PXD021036`): in progress.
- Step 3 (in silico / MD protocol with stop-gates, starting with apo-socket MD): planned — see [protocol/README.md](protocol/README.md).
- Step 4 (missing-data list and one-page teaser): planned.

## License

Original source code and analysis scripts: MIT. Original scientific text, protocols and documentation: CC BY 4.0. Third-party data and database records remain under their original terms. See [LICENSE](LICENSE).
