#!/usr/bin/env python3
"""Download PXD021036 processed files (FASTA, SDRF, 9 pep.xml) and Wenzhouxiangella sp. AB-CW3 RefSeq proteome."""
import hashlib
import json
import subprocess
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE = Path("/workspace/conjecture170")
PX_DIR = BASE / "data/proteomics/PXD021036"
GENOME_DIR = BASE / "data/genomes/GCF_014725735.1"
PX_DIR.mkdir(parents=True, exist_ok=True)
GENOME_DIR.mkdir(parents=True, exist_ok=True)

PRIDE_PROJ_URL = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD021036"
PRIDE_FILES_URL = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD021036/files?pageSize=200"
PX_JSON_URL = "https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD021036&outputMode=JSON"
REFSEQ_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/014/725/735/GCF_014725735.1_ASM1472573v1"

REFSEQ_FILES = [
    "GCF_014725735.1_ASM1472573v1_protein.faa.gz",
    "GCF_014725735.1_ASM1472573v1_genomic.gff.gz",
    "GCF_014725735.1_ASM1472573v1_feature_table.txt.gz",
    "GCF_014725735.1_ASM1472573v1_assembly_report.txt",
]

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def sha1_file(path: Path) -> str:
    h = hashlib.sha1()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def fetch_url(urls: list[str], dest: Path, expected_size: int | None = None, expected_sha1: str | None = None) -> dict:
    if dest.exists() and (expected_size is None or dest.stat().st_size == expected_size):
        s256 = sha256_file(dest)
        s1 = sha1_file(dest) if expected_sha1 else None
        if not expected_sha1 or s1 == expected_sha1:
            return {"path": str(dest.relative_to(BASE)), "url": urls[0], "size": dest.stat().st_size, "sha256": s256, "sha1": s1, "status": "cached"}
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err = None
    used_url = urls[0]
    for url in urls:
        for attempt in range(3):
            try:
                cmd = ["curl", "-fsSL", "--max-time", "240", "-o", str(tmp), url]
                p = subprocess.run(cmd, capture_output=True, text=True)
                if p.returncode == 0 and tmp.exists():
                    used_url = url
                    last_err = None
                    break
                last_err = f"curl exit {p.returncode} on {url}: {p.stderr.strip()[:200]}"
            except Exception as e:
                last_err = str(e)
            time.sleep(1 + attempt)
        if last_err is None:
            break
    if last_err is not None:
        raise RuntimeError(f"Failed to download {dest.name}: {last_err}")
    tmp.replace(dest)
    size = dest.stat().st_size
    s256 = sha256_file(dest)
    s1 = sha1_file(dest) if expected_sha1 else None
    if expected_size is not None and size != expected_size:
        raise RuntimeError(f"Size mismatch for {dest.name}: got {size}, expected {expected_size}")
    if expected_sha1 and s1 != expected_sha1:
        raise RuntimeError(f"SHA1 mismatch for {dest.name}: got {s1}, expected {expected_sha1}")
    return {"path": str(dest.relative_to(BASE)), "url": used_url, "size": size, "sha256": s256, "sha1": s1, "status": "downloaded"}

def main():
    # Clean up any leftover .part files
    for p in list(PX_DIR.glob("*.part")) + list(GENOME_DIR.glob("*.part")):
        p.unlink(missing_ok=True)
    # Remove download_urls.tsv from earlier scratch attempt if present
    (PX_DIR / "download_urls.tsv").unlink(missing_ok=True)

    meta_entries = []
    for name, url in [
        ("pride_project.json", PRIDE_PROJ_URL),
        ("pride_files.json", PRIDE_FILES_URL),
        ("proteomexchange.json", PX_JSON_URL),
    ]:
        meta_entries.append(fetch_url([url], PX_DIR / name))

    files_json = json.loads((PX_DIR / "pride_files.json").read_text())
    files_list = files_json if isinstance(files_json, list) else files_json.get("_embedded", {}).get("files", [])

    tasks = []
    for f in files_list:
        cat = (f.get("fileCategory") or {}).get("value", "")
        fname = f["fileName"]
        if cat in ("FASTA", "EXPERIMENTAL DESIGN") or (cat == "OTHER" and fname.endswith(".pep.xml")):
            ftp_url = next((l["value"] for l in f.get("publicFileLocations", []) if l["value"].startswith("ftp://")), None)
            if not ftp_url:
                raise RuntimeError(f"No FTP URL for {fname}")
            http_url = ftp_url.replace("ftp://", "http://", 1)
            https_url = ftp_url.replace("ftp://", "https://", 1)
            cksum = f.get("checksum") or None
            tasks.append(([http_url, https_url, ftp_url], PX_DIR / fname, f.get("fileSizeBytes"), cksum))

    for rf in REFSEQ_FILES:
        tasks.append(([f"{REFSEQ_BASE}/{rf}"], GENOME_DIR / rf, None, None))

    results = list(meta_entries)
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch_url, *t): t[1].name for t in tasks}
        for fut in as_completed(futs):
            res = fut.result()
            print(f"{res['status'].upper():10s} {res['path']} ({res['size']} bytes) sha256={res['sha256'][:12]}...")
            results.append(res)

    results.sort(key=lambda x: x["path"])
    manifest_path = PX_DIR / "step2_manifest.json"
    manifest_path.write_text(json.dumps({"dataset": "PXD021036", "genome": "GCF_014725735.1", "files": results}, indent=2) + "\n")

    sha_path = PX_DIR / "SHA256SUMS"
    sha_lines = [f"{r['sha256']}  {r['path']}" for r in results]
    sha_path.write_text("\n".join(sha_lines) + "\n")
    print(f"\nSaved {len(results)} entries to {manifest_path} and {sha_path}")

if __name__ == "__main__":
    main()
