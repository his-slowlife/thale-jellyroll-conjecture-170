#!/usr/bin/env python3
"""
download_data.py -- Step 1 data acquisition for Claude Conjectures #170 audit.

Downloads reference datasets listed on https://conjectures.claude.com/genome-gazing/170
plus supporting annotation resources (UniProt records, InterPro/Pfam entries for
exosortase / PEP-CTERM families) into <repo>/data/.

Writes:
  <repo>/data/manifest.json   (one record per attempted file)
  <repo>/data/SHA256SUMS      (sha256sum-compatible list of OK files)

Standard library only (urllib). Re-running re-downloads everything and rewrites the manifest.
Usage: python3 scripts/download_data.py
"""
import gzip
import hashlib
import json
import os
import shutil
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
DATA = os.path.join(ROOT, "data")
UA = "Mozilla/5.0 (conjecture170-audit; research download script)"

NCBI_ASM = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/015/185/GCF_003015185.1_ASM301518v1/"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# (category, local relative path, url, decompress_gz?)
TARGETS = []

def add(cat, rel, url, gz=False):
    TARGETS.append((cat, rel, url, gz))

# --- conjecture page itself (provenance) ---
add("source_page", "../source/conjecture170.html", "https://conjectures.claude.com/genome-gazing/170")
add("source_page", "../source/data_c_170_v3_page.json", "https://conjectures.claude.com/data/c/170/v3/page.json")

# --- genome GCF_003015185.1 ---
for suffix, gz in [
    ("genomic.fna.gz", True), ("protein.faa.gz", True), ("genomic.gff.gz", True),
    ("genomic.gbff.gz", True), ("cds_from_genomic.fna.gz", True), ("feature_table.txt.gz", True),
    ("assembly_report.txt", False),
]:
    name = "GCF_003015185.1_ASM301518v1_" + suffix
    add("genome_GCF_003015185.1", "genome/" + (name[:-3] if gz else name), NCBI_ASM + name, gz)

# --- WGS contigs via E-utilities ---
for acc, grp in [("JALCBJ010000087.1", "contigs_Multivoradales"),
                 ("JALCBJ010000144.1", "contigs_Multivoradales"),
                 ("JBGPBV010000002.1", "contig_Fen-336")]:
    add(grp, f"contigs/{acc}.gb", f"{EFETCH}?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text")
    add(grp, f"contigs/{acc}.fasta", f"{EFETCH}?db=nuccore&id={acc}&rettype=fasta&retmode=text")

# --- PDB ---
for pdb in ["8Q2A", "3ZYP", "6SXT", "2Y3N"]:
    add("pdb", f"pdb/{pdb}.cif", f"https://files.rcsb.org/download/{pdb}.cif")
    add("pdb", f"pdb/{pdb}.pdb", f"https://files.rcsb.org/download/{pdb}.pdb")
    add("pdb", f"pdb/{pdb}_entry.json", f"https://data.rcsb.org/rest/v1/core/entry/{pdb}")

# --- AlphaFold DB + UniProt ---
AF_ACC = ["A0A7C5G353", "D9PLQ0", "A0A0Q9L7W7", "A0A357KMR9", "A0A1G6YD17", "A0A7W8FZL3"]
for acc in AF_ACC:
    add("alphafold_api", f"alphafold/{acc}_prediction_api.json", f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    add("uniprot", f"uniprot/{acc}.json", f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    add("uniprot", f"uniprot/{acc}.fasta", f"https://rest.uniprot.org/uniprotkb/{acc}.fasta")

# UniParc archives (UniProtKB entries A0A7C5G353, D9PLQ0, A0A0Q9L7W7, A0A357KMR9 are inactive/deleted;
# their UniParc IDs are taken from the UniProtKB JSON inactive records)
for up in ["UPI001775A76B", "UPI0001DE4C92", "UPI0006F5EEF3", "UPI000E896395"]:
    add("uniparc", f"uniprot/{up}.fasta", f"https://rest.uniprot.org/uniparc/{up}.fasta")

# PDB polymer / non-polymer entity metadata
for pdb in ["8Q2A", "3ZYP", "6SXT", "2Y3N"]:
    add("pdb", f"pdb/{pdb}_polymer_entity_1.json", f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1")
    add("pdb", f"pdb/{pdb}_nonpolymer_entities.json",
        f"https://data.rcsb.org/graphql?query=%7Bentry(entry_id%3A%22{pdb}%22)%7Bnonpolymer_entities%7Bpdbx_entity_nonpoly%7Bcomp_id%20name%7D%7D%7D%7D")
add("pdb", "pdb/2Y3N_polymer_entity_2.json", "https://data.rcsb.org/rest/v1/core/polymer_entity/2Y3N/2")

# --- supporting annotation resources ---
add("uniprot_proteome", "uniprot/Ahniella_affigens_UP000241074_all.tsv",
    "https://rest.uniprot.org/uniprotkb/stream?query=%28proteome%3AUP000241074%29&format=tsv&fields=accession,id,protein_name,gene_names,length,xref_refseq,ft_signal,ft_transmem,cc_subcellular_location,protein_existence,sequence")
add("uniprot_proteome", "uniprot/Ahniella_affigens_taxonomy_search.json",
    "https://rest.uniprot.org/proteomes/search?query=Ahniella%20affigens&format=json")
add("interpro", "interpro/PF09721.json", "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF09721/")
add("interpro", "interpro/PF07589.json", "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF07589/")
add("interpro", "interpro/TIGR04177.json", "https://www.ebi.ac.uk/interpro/api/entry/ncbifam/TIGR04177/")
add("interpro", "interpro/TIGR02595.json", "https://www.ebi.ac.uk/interpro/api/entry/ncbifam/TIGR02595/")
add("interpro", "interpro/TIGR04177.hmm", "https://www.ebi.ac.uk/interpro/api/entry/ncbifam/TIGR04177/?annotation=hmm")
add("uniprot", "uniprot/A0A2P1PRL1_xrtH_Ahniella.json", "https://rest.uniprot.org/uniprotkb/A0A2P1PRL1.json")
add("interpro", "interpro/PF07589.hmm", "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF07589/?annotation=hmm")
add("interpro", "interpro/PF09721.hmm", "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF09721/?annotation=hmm")


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url, dest, retries=3):
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as resp:
                status = resp.status
                data = resp.read()
            with open(dest, "wb") as fh:
                fh.write(data)
            return status, None
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code in (400, 403, 404):
                break
        except Exception as e:  # network errors
            last = f"{type(e).__name__}: {e}"
        time.sleep(2 * (attempt + 1))
    return None, last


def main():
    records = []
    for cat, rel, url, gz in TARGETS:
        dest = os.path.normpath(os.path.join(DATA, rel))
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        tmp = dest + (".gz" if gz else "")
        ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        status, err = fetch(url, tmp)
        rec = {"category": cat, "source_url": url, "local_path": os.path.relpath(dest, ROOT),
               "download_timestamp_utc": ts}
        if err:
            rec.update({"status": "FAILED", "error": err, "size_bytes": None, "sha256": None})
            if os.path.exists(tmp):
                os.remove(tmp)
        else:
            try:
                if gz:
                    with gzip.open(tmp, "rb") as fin, open(dest, "wb") as fout:
                        shutil.copyfileobj(fin, fout)
                    os.remove(tmp)
                    rec["decompressed_from_gz"] = True
                with open(dest, "rb") as fh:
                    magic = fh.read(2)
                if magic == b"\x1f\x8b":
                    data = gzip.open(dest, "rb").read()
                    with open(dest, "wb") as fh:
                        fh.write(data)
                    rec["decompressed_from_gz"] = True
                size = os.path.getsize(dest)
                # sanity: NCBI efetch returns an error page / empty for bad ids
                ok = size > 0
                note = None
                if dest.endswith((".gb", ".fasta")):
                    head = open(dest, "rb").read(200).decode("utf-8", "replace")
                    if not (head.startswith("LOCUS") or head.startswith(">")):
                        ok = False
                        note = "unexpected content start: " + head[:80]
                rec.update({"status": "OK" if ok else ("UNAVAILABLE" if size == 0 else "SUSPECT"), "http_status": status,
                            "size_bytes": size, "sha256": sha256_of(dest)})
                if note:
                    rec["note"] = note
                if size == 0:
                    rec["note"] = "empty response (HTTP 200, 0 bytes); UniProtKB entry is inactive/deleted - see UniParc"
            except Exception as e:
                rec.update({"status": "FAILED", "error": f"postprocess {type(e).__name__}: {e}",
                            "size_bytes": None, "sha256": None})
        records.append(rec)
        print(f"{rec['status']:8s} {rec['local_path']}  {rec.get('size_bytes')}", flush=True)
        time.sleep(0.4)  # be polite to NCBI E-utilities (<=3 req/s)

    # AlphaFold model files: URLs come from the API responses (exact versioned URLs)
    for acc in AF_ACC:
        api = os.path.join(DATA, "alphafold", f"{acc}_prediction_api.json")
        if not os.path.exists(api):
            records.append({"category": "alphafold_model", "source_url": None,
                            "local_path": f"data/alphafold/{acc}", "status": "FAILED",
                            "error": "API response missing", "size_bytes": None, "sha256": None,
                            "download_timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")})
            continue
        entries = json.load(open(api))
        for ent in entries:
            for key, ext in [("cifUrl", "cif"), ("pdbUrl", "pdb"), ("paeDocUrl", "pae.json"),
                             ("plddtDocUrl", "plddt.json")]:
                url = ent.get(key)
                mid = ent.get("modelEntityId", acc)
                rel = f"data/alphafold/{mid}.{ext}" if ext in ("cif", "pdb") else f"data/alphafold/{mid}.{ext}"
                dest = os.path.join(ROOT, rel)
                ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                rec = {"category": "alphafold_model", "source_url": url, "local_path": rel,
                       "download_timestamp_utc": ts, "uniprot": acc,
                       "model_version": ent.get("latestVersion"), "tool": ent.get("toolUsed")}
                if not url:
                    rec.update({"status": "UNAVAILABLE", "error": f"{key} absent in API response",
                                "size_bytes": None, "sha256": None})
                else:
                    status, err = fetch(url, dest)
                    if err:
                        rec.update({"status": "FAILED", "error": err, "size_bytes": None, "sha256": None})
                    else:
                        rec.update({"status": "OK", "http_status": status, "size_bytes": os.path.getsize(dest),
                                    "sha256": sha256_of(dest)})
                records.append(rec)
                print(f"{rec['status']:8s} {rec['local_path']}  {rec.get('size_bytes')}", flush=True)
                time.sleep(0.3)

    manifest = {
        "project": "Claude Conjectures #170 - Step 1 data acquisition",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "script": "scripts/download_data.py",
        "n_records": len(records),
        "n_ok": sum(r["status"] == "OK" for r in records),
        "n_failed_or_unavailable": sum(r["status"] != "OK" for r in records),
        "files": records,
    }
    with open(os.path.join(DATA, "manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=2)
    with open(os.path.join(DATA, "SHA256SUMS"), "w") as fh:
        for r in records:
            if r["status"] == "OK":
                fh.write(f"{r['sha256']}  {r['local_path']}\n")
    print(f"manifest: {manifest['n_ok']} OK / {manifest['n_records']} attempted")
    return 0 if manifest["n_failed_or_unavailable"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
