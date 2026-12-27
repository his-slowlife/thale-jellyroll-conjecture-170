# Claude Conjectures #170 — Split Jelly-Roll Socket / Tag Project

Independent verification, proteomics audit, and pre-registered in silico / molecular dynamics (MD) protocol for **Claude Conjectures #170**:
> *"A naturally split jelly-roll domain may enable one protein to bind dozens of exported bacterial proteins"*
> Source: https://conjectures.claude.com/genome-gazing/170

This is a **non-profit, open-science research project**. Non-commercial restrictions therefore do not limit tool choice: **AlphaFold 3** (local weights or AlphaFold Server, with explicit Ca²⁺ modeling) is a first-class primary co-folding engine alongside **Boltz-2** and **Chai-1**.

## Repository Structure

- `scripts/download_data.py` & `scripts/audit_step1.py` — Step 1 data download (with SHA-256 manifest) and genomic/structural audit of *Ahniella affigens* (`GCF_003015185.1`), *Thermoanaerobaculia*/GTDB *Multivoradales* (`GCA_028066595.1`), PDB references (`8Q2A`, `3ZYP`, `6SXT`, `2Y3N`), and AlphaFold DB models.
- `scripts/step2_download_pxd021036.py` & `scripts/step2_pxd021036.py` — Step 2 proteomics audit of `PXD021036` (*Wenzhouxiangella* sp. AB-CW3, `GCF_014725735.1`) testing the exosortase H sorting/cleavage confound.
- `scripts/step3_select_constructs.py` — Step 3 programmatic selection and verification of 45 model-pair and control constructs (sockets, native tags, whole-domain controls, mutants, reversed/scrambled decoys).
- `audit/` — Reproducible TSV/JSON/Markdown summaries for Steps 1 and 2.
- `data/` — Download manifests and SHA-256 checksums (raw genomes, `.pep.xml`, and structures are excluded from git via `.gitignore`).
- `protocol/` — Pre-registered in silico & MD protocol (`in_silico_md_protocol.md`) and verified construct library (`constructs.fasta`, `constructs.json`, `constructs_summary.md`).
- `docs/structural_biologist_teaser.md` — One-page technical teaser for an external structural biologist.
- `docs/data_request_draft.md` — Missing-data list from the Step 1–2 audits and an unsent email draft to the Claude Conjectures team.

## Progress Summary

### Step 1 — Public Data Audit (Complete)
- Verified the 3-gene *A. affigens* socket operon (`NZ_CP027860.1:538,902–542,286`; socket `WP_146151713.1`), presence of exosortase H (`C7S18_RS09880`, `xrtH`), and absence of PEP-CTERM-like transmembrane tails on the 76 relaxed-motif tagged proteins.
- Flagged key vulnerabilities: unshared 9-position scoring matrix (87 tagged genes not reproduced from regex alone), GTDB vs NCBI taxonomy discrepancy on MAG contigs, and DSSP verification showing `A0A357KMR9` is a clean open-slot socket whereas `A0A1G6YD17` self-plugs with its N-terminus and `A0A7W8FZL3` has a full high-pLDDT N-terminal strand.

### Step 2 — Proteomics Audit of `PXD021036` (Complete)
- In *Wenzhouxiangella* sp. AB-CW3, the most abundant tagged protein (`abcw3|04772` / `WP_190975311.1`, S8 peptidase, 1,413 PSM) retains its **intact C-terminal `IFHDAFEADQ` tag** in the mature Sec-processed protein (39 PSM at `q <= 0.05`, `max XCorr = 8.36`, 0 PSM in the N-terminal signal peptide).
- The socket (`abcw3|03504` / `WP_190974567.1`) is massively co-expressed (1,110 PSM, 57.98% coverage), peaking in the same peptone condition as `abcw3|04772`.
- **Exosortase H confound resolved mechanistically:** 32 bp from the socket sits `abcw3|03501` (`WP_190974566.1`, 247 PSM), the **only `IPTL-CTERM` protein in the entire genome**, matching the annotation of `xrtH` as `IPTLxxWG-CTERM-specific`. Thus `xrtH` likely anchors the socket's operon partner rather than cleaving tags off the 29 cargo proteins.

### Step 3 — Model Constructs & Pre-Registered MD Protocol (Complete)
- Generated **45 verified constructs** across 3 model pairs (Pair 1: *A. affigens* short tag + Trp+ socket; Pair 2: proteomics-backed *Wenzhouxiangella* short tag + Trp+ socket; Pair 3: *Thermoanaerobaculia*/GTDB *Multivoradales* long Trp+ tag + Trp− socket), plus `3ZYP`, `8Q2A`, and `A0A357KMR9` benchmarks.
- Published the pre-registered 3-gate protocol in [`protocol/in_silico_md_protocol.md`](protocol/in_silico_md_protocol.md):
  1. **Stop-Gate 1 (Mandatory First Gate):** Apo-socket MD (±Ca²⁺ and N-terminal self-plugging) to test whether the open jelly-roll cleft actually survives in solvent or is a coevolutionary hallucination.
  2. **Stop-Gate 2:** Multi-model co-folding specificity benchmark (AlphaFold 3 + Boltz-2 + Chai-1, ±Ca²⁺) with strict pre-registered margins over scrambled, reversed, point-mutant, and Trp-mismatched controls. GO requires the criteria to hold in AlphaFold 3 and at least one of Boltz-2 or Chai-1.
  3. **Stop-Gate 3:** Holo-complex MD, two-tier ΔΔG (MM/GBSA triage + alchemical FEP/TI or umbrella sampling PMF), Ca²⁺ dependence, and Go/No-Go criteria before minimal *E. coli* pull-down / BLI / ITC validation.

### Step 4 — Teaser & Data Request Draft (Complete)
- Updated the protocol for the project's non-profit open-science status and promoted AlphaFold 3 to a primary Stop-Gate 2 engine.
- [`docs/data_request_draft.md`](docs/data_request_draft.md) lists five missing data items (scoring matrix and 87 *A. affigens* locus tags; 576 tag-rich genome table and GTDB ↔ NCBI mapping; AlphaFold socket model identities; ESMFold2 pair and mutation lists; RNA-seq and `PXD021036` analysis outputs) and contains an email draft marked **DRAFT — DO NOT SEND WITHOUT EXPLICIT APPROVAL**. Nothing has been sent.
- [`docs/structural_biologist_teaser.md`](docs/structural_biologist_teaser.md) is a one-page English summary of the hypothesis, the Step 1–2 checks, and the three-gate compute plan.
