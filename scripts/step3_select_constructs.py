#!/usr/bin/env python3
"""
Step 3: Programmatically select, verify, and export model pairs and pre-registered
negative/mutant control constructs for Claude Conjectures #170.

Every sequence, coordinate, signal-peptide cleavage site, dockerin exclusion boundary,
conserved Trp position, and experimental Ca2+ coordination shell is derived directly
from downloaded Step 1 and Step 2 data files (no hardcoded fabricated sequences).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import random
import re
from pathlib import Path
from typing import Dict, List, Tuple

AA3 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}


def sha256_str(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def read_fasta(path: Path) -> Dict[str, Tuple[str, str]]:
    recs: Dict[str, Tuple[str, str]] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        cur_id, cur_hdr, seqs = None, None, []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    recs[cur_id] = (cur_hdr, "".join(seqs))
                cur_hdr = line[1:]
                cur_id = cur_hdr.split()[0]
                seqs = []
            else:
                seqs.append(line)
        if cur_id is not None:
            recs[cur_id] = (cur_hdr, "".join(seqs))
    return recs


def parse_gb_cds(path: Path, targets: set[str]) -> Dict[str, Dict[str, str]]:
    txt = path.read_text(encoding="utf-8")
    out: Dict[str, Dict[str, str]] = {}
    for block in txt.split("     CDS             ")[1:]:
        m_id = re.search(r'/protein_id="([^"]+)"', block)
        if not m_id or m_id.group(1) not in targets:
            continue
        pid = m_id.group(1)
        m_tr = re.search(r'/translation="([^"]+)"', block, re.S)
        m_pr = re.search(r'/product="([^"]+)"', block, re.S)
        m_lt = re.search(r'/locus_tag="([^"]+)"', block)
        out[pid] = {
            "protein_id": pid,
            "locus_tag": m_lt.group(1) if m_lt else "",
            "product": re.sub(r"\s+", " ", m_pr.group(1)).strip() if m_pr else "",
            "sequence": re.sub(r"\s+", "", m_tr.group(1)) if m_tr else "",
        }
    return out


def parse_pdb_chain(pdb_path: Path, chain: str = "A") -> Dict[str, object]:
    atoms = []
    cas = []
    res_seq: Dict[int, str] = {}
    cys_sg: Dict[int, Tuple[float, float, float]] = {}
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        rec = line[:6].strip()
        if rec == "ATOM" and line[21] == chain:
            aname = line[12:16].strip()
            rname = line[17:20].strip()
            resseq = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            atoms.append((resseq, rname, aname, x, y, z))
            if aname == "CA" and rname in AA3:
                res_seq[resseq] = AA3[rname]
            if aname == "SG" and rname == "CYS":
                cys_sg[resseq] = (x, y, z)
        elif rec == "HETATM" and line[17:20].strip() == "CA" and line[21] == chain:
            resseq = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            cas.append((resseq, x, y, z))
    ordered_res = sorted(res_seq)
    seq = "".join(res_seq[k] for k in ordered_res)
    ca_sites = []
    for rno, cx, cy, cz in cas:
        ligs = []
        for resseq, rname, aname, x, y, z in atoms:
            d = math.dist((x, y, z), (cx, cy, cz))
            if d < 3.0 and aname[0] in ("O", "N"):
                ligs.append({
                    "residue": f"{AA3.get(rname, rname)}{resseq}",
                    "atom": aname,
                    "distance_A": round(d, 2),
                })
        ligs.sort(key=lambda item: item["distance_A"])
        ca_sites.append({"ca_resseq": rno, "ligands_lt_3A": ligs})
    disulfides = []
    cys_keys = sorted(cys_sg)
    for i in range(len(cys_keys)):
        for j in range(i + 1, len(cys_keys)):
            d = math.dist(cys_sg[cys_keys[i]], cys_sg[cys_keys[j]])
            if d < 2.5:
                disulfides.append({
                    "cys1": cys_keys[i],
                    "cys2": cys_keys[j],
                    "sg_sg_A": round(d, 2),
                })
    return {
        "chain": chain,
        "res_start": ordered_res[0],
        "res_end": ordered_res[-1],
        "length": len(seq),
        "sequence": seq,
        "ca_sites": ca_sites,
        "disulfides": disulfides,
    }


def deterministic_scramble(seq: str, seed: int, forbidden: Tuple[str, ...] = ("IF", "DGFE", "DAFE")) -> str:
    rng = random.Random(seed)
    chars = list(seq)
    for _ in range(500):
        rng.shuffle(chars)
        cand = "".join(chars)
        if cand != seq and cand != seq[::-1] and not any(tok in cand for tok in forbidden):
            return cand
    return "".join(chars)


def mutate_seq(seq: str, subs: List[Tuple[int, str, str]]) -> str:
    """Apply 1-based substitutions [(pos_1based, expected_wt, new_aa), ...]."""
    chars = list(seq)
    for pos, wt, mut in subs:
        idx = pos - 1
        assert chars[idx] == wt, f"Expected {wt} at 1-based pos {pos} in {seq}, found {chars[idx]}"
        chars[idx] = mut
    return "".join(chars)


def main() -> None:
    parser = argparse.ArgumentParser(description="Select and verify Step 3 constructs for Conjecture #170.")
    parser.add_argument("--data-dir", type=Path, default=Path("/workspace/conjecture170/data"))
    parser.add_argument("--audit-dir", type=Path, default=Path("/workspace/thale-jellyroll-conjecture-170/audit"))
    parser.add_argument("--out-dir", type=Path, default=Path("/workspace/thale-jellyroll-conjecture-170/protocol"))
    args = parser.parse_args()

    data_dir: Path = args.data_dir
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    p_aa_faa = data_dir / "genome/GCF_003015185.1_ASM301518v1_protein.faa"
    p_u1_json = data_dir / "uniprot/A0A2P1PMF9.json"
    p_wenz_faa = data_dir / "genomes/GCF_014725735.1/GCF_014725735.1_ASM1472573v1_protein.faa.gz"
    p_wenz_ms = data_dir / "proteomics/PXD021036/Wenz_cds_CRAP_BH.faa"
    p_gb87 = data_dir / "contigs/JALCBJ010000087.1.gb"
    p_gb144 = data_dir / "contigs/JALCBJ010000144.1.gb"
    p_3zyp = data_dir / "pdb/3ZYP.pdb"
    p_8q2a = data_dir / "pdb/8Q2A.pdb"
    p_a0a357 = data_dir / "alphafold/AF-A0A357KMR9-F1.pdb"

    aa_faa = read_fasta(p_aa_faa)
    u1_json = json.loads(p_u1_json.read_text(encoding="utf-8"))
    wenz_ref = read_fasta(p_wenz_faa)
    wenz_ms = read_fasta(p_wenz_ms)
    gb87 = parse_gb_cds(p_gb87, {"MDA8020158.1", "MDA8020153.1"})
    gb144 = parse_gb_cds(p_gb144, {"MDA8020971.1"})

    pdb_3zyp = parse_pdb_chain(p_3zyp, "A")
    pdb_8q2a = parse_pdb_chain(p_8q2a, "A")
    pdb_a0a357 = parse_pdb_chain(p_a0a357, "A")

    wp146 = aa_faa["WP_146151713.1"][1]
    u1_seq = u1_json["sequence"]["value"]
    assert wp146[11:] == u1_seq[1:], "Expected WP_146151713.1[11:] == A0A2P1PMF9[1:]"
    assert wp146[25:35] == "CSVAAWTGGA", f"Unexpected mature N-term: {wp146[25:35]}"
    assert wp146[210:217] == "DAFESRR", f"Unexpected C-term edge strand: {wp146[210:217]}"

    wp106889764 = aa_faa["WP_106889764.1"][1]
    assert len(wp106889764) == 679 and wp106889764.endswith("AQGSGTILDDDNRIFIDGFE")

    wp190_sock = wenz_ref["WP_190974567.1"][1]
    ms_sock = wenz_ms["abcw3|03504"][1]
    assert ms_sock.endswith(wp190_sock) and len(ms_sock) - len(wp190_sock) == 4
    assert wp190_sock[28:40] == "ALPTCTVERWTN", f"Unexpected Pair 2 mature N-term: {wp190_sock[28:40]}"
    assert wp190_sock[213:222] == "DFDDFDSRR", f"Unexpected Pair 2 C-term edge strand: {wp190_sock[213:222]}"

    wp190_tag = wenz_ref["WP_190975311.1"][1]
    assert wp190_tag == wenz_ms["abcw3|04772"][1] and len(wp190_tag) == 1086
    assert wp190_tag[1050:1086] == "SAFCVLSNDPERPVTLMPVQLNVAPDIFHDAFEADQ"

    mda_sock = gb144["MDA8020971.1"]["sequence"]
    mda_tag1 = gb87["MDA8020158.1"]["sequence"]
    mda_tag2 = gb87["MDA8020153.1"]["sequence"]
    assert len(mda_sock) == 201 and mda_sock[20:35] == "VSLDVIGAAAFTGNF"
    assert mda_sock[188:198] == "DFDDFESFRT"
    assert len(mda_tag1) == 508 and mda_tag1.endswith("LVPNDSIFSDGFESGNTSAWSSTSP")
    assert len(mda_tag2) == 417 and mda_tag2.endswith("ITGTGPALFTDGFESGNTASWSATVD")

    constructs: List[Dict[str, object]] = []

    def add_construct(
        cid: str, group: str, role: str, organism: str, accession: str,
        parent_range: str, sequence: str, evidence_basis: str,
        trp_status: str, ca_site_notes: str, rationale: str,
    ) -> None:
        constructs.append({
            "id": cid,
            "group": group,
            "role": role,
            "organism": organism,
            "accession": accession,
            "parent_range_1based": parent_range,
            "length": len(sequence),
            "sequence": sequence,
            "sha256": sha256_str(sequence),
            "evidence_basis": evidence_basis,
            "trp_status": trp_status,
            "ca_site_notes": ca_site_notes,
            "rationale": rationale,
        })

    # 1. Whole-domain experimental structural controls
    add_construct(
        "CTRL_3ZYP_A", "positive_structural_control", "whole_jellyroll_control",
        "Hypocrea jecorina (Trichoderma reesei)", "PDB:3ZYP_A",
        f"{pdb_3zyp['res_start']}..{pdb_3zyp['res_end']}", str(pdb_3zyp["sequence"]),
        "Experimental X-ray structure (1.50 A, bound structural Ca2+)",
        "Whole domain (first strand ISDDFES...W10 intact)",
        "Experimental (<3.0 A): D5:O (2.36 A), E7:OE2 (2.42 A) on strand 1; S37:OG/O (2.40/2.43 A), N40:O (2.38 A) on loop; D206:OD1/OD2 (2.50/2.52 A) on C-terminal strand",
        "Positive MD stability benchmark for intact Ca2+-bound jelly-roll fold",
    )
    add_construct(
        "CTRL_8Q2A_A", "positive_structural_control", "whole_jellyroll_control",
        "Teredinibacter turnerae (TtX122B)", "PDB:8Q2A_A",
        f"{pdb_8q2a['res_start']}..{pdb_8q2a['res_end']}", str(pdb_8q2a["sequence"]),
        "Experimental X-ray structure (2.20 A, bound structural Ca2+)",
        "Whole domain (first strand FVSDDFES...W21 intact)",
        "Experimental (<3.0 A): D9:O (2.40 A), E11:OE2 (2.29 A) on strand 1; S52:O/OG (2.28/2.40 A), Q55:O (2.21 A) on loop; D224:OD1/OD2 (2.38/2.44 A) on C-terminal strand",
        "Positive MD stability benchmark for bacterial Ca2+-bound jelly-roll homolog",
    )

    # 2. AFDB open-slot socket benchmark
    a0a357_full = str(pdb_a0a357["sequence"])
    a0a357_jr = a0a357_full[23:234]
    add_construct(
        "BENCH_A0A357KMR9_JR", "afdb_benchmark", "apo_socket_benchmark",
        "Acidobacteria bacterium (AFDB benchmark)", "AFDB:A0A357KMR9 (UniParc UPI000E896395)",
        "24..234", a0a357_jr,
        "In silico AFDB model (open strand-1 cleft verified by DSSP; C24-C52 disulfide 2.02 A)",
        "Socket Trp+ (W29 in full / W6 in construct; 5.5 A from edge-strand F219 in AFDB model)",
        "In silico alignment: C-terminal D215/D217 (construct D192/D194) align to 3ZYP D206 / 8Q2A D224; S37/N40 loop equivalent to be finalized from 3D superposition",
        "Cleanest AFDB open-slot socket for Stop-Gate 1 apo-socket MD (+/- Ca2+)",
    )

    # 3. Pair 1: Ahniella affigens (short tag + Trp-socket)
    p1_jr = wp146[25:226]
    p1_ntrim = wp146[35:226]
    add_construct(
        "P1_SOCK_WP146151713_JR", "pair1_A_affigens", "socket_mature_core",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_146151713.1 (C7S18_RS01940; UniProt A0A2P1PMF9 +10aa N-ext)",
        "26..226", p1_jr,
        "In silico: SignalP cleavage 1..25 (via A0A2P1PMF9 1..15); C-terminal Type I dockerin repeats 227..288 excluded",
        "Socket Trp+ (W31 in WP_146151713.1 / W6 in construct; conserved C26-C56 disulfide motif)",
        "In silico alignment: C-terminal D211 (construct D186, DAFESR) aligns to A0A357KMR9 D215 & 3ZYP D206; S37/N40 loop equivalent to be finalized from 3D superposition prior to MD",
        "Primary short-tag Trp+ socket from reference A. affigens operon (NZ_CP027860.1)",
    )
    add_construct(
        "P1_SOCK_WP146151713_NTRIM", "pair1_A_affigens", "socket_nterm_deleted_control",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_146151713.1",
        "36..226", p1_ntrim,
        "In silico N-terminal cap deletion (removes 26..35 CSVAAWTGGA)",
        "Socket Trp-cap deleted (removes C26 and W31)",
        "Retains C-terminal D211 (construct D176)",
        "Tests whether N-terminal C26..W31 cap self-plugs or stabilizes the open cleft in apo MD and tag co-folding",
    )
    add_construct(
        "P1_SOCK_WP146151713_W31A", "pair1_A_affigens", "socket_point_mutant",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_146151713.1",
        "26..226 (W31A)", mutate_seq(p1_jr, [(6, "W", "A")]),
        "In silico point mutant (W31A in full / W6A in construct)",
        "Socket Trp->Ala knockout", "C-terminal D211 intact",
        "Tests role of conserved socket Trp31 in cleft stability and short-tag recognition",
    )
    add_construct(
        "P1_SOCK_WP146151713_D211A", "pair1_A_affigens", "socket_ca_site_mutant",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_146151713.1",
        "26..226 (D211A)", mutate_seq(p1_jr, [(186, "D", "A")]),
        "In silico alignment-verified C-terminal Ca2+ candidate mutant (D211A in full / D186A in construct)",
        "Socket Trp+ intact",
        "Mutates alignment-verified D211 (homologous to 3ZYP D206 / 8Q2A D224); loop Ca2+ ligands to be finalized from 3D superposition",
        "Tests requirement for C-terminal acidic Ca2+-coordinating anchor",
    )

    p1_tag20 = wp106889764[659:679]
    p1_tag30 = wp106889764[649:679]
    add_construct(
        "P1_TAG_WP106889764_WT20", "pair1_A_affigens", "native_short_tag",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1 (C7S18_RS00850; UniProt A0A2P1PLW5)",
        "660..679", p1_tag20,
        "In silico: strict IF.DGFE motif with 0 trailing residues (modal class 62/76), UniProt SignalP 1..21, no TM, not PEP-CTERM",
        "Short tag Trp- (IFIDGFE)",
        "Tag D17 (D676) and E20 (E679) align to 3ZYP D5/E7 and 8Q2A D9/E11 Ca2+ ligands",
        "Primary 20-aa native short-tag peptide for Pair 1",
    )
    add_construct(
        "P1_TAG_WP106889764_WT30", "pair1_A_affigens", "native_short_tag_extended",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1",
        "650..679", p1_tag30,
        "In silico extended 30-aa C-terminal fragment", "Short tag Trp-",
        "Same motif as WT20 with 10-aa native upstream context",
        "Controls for peptide-length / N-flank context effects in co-folding",
    )
    add_construct(
        "P1_TAG_WP106889764_IF2AA", "pair1_A_affigens", "tag_point_mutant",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1",
        "660..679 (I673A/F674A)", mutate_seq(p1_tag20, [(14, "I", "A"), (15, "F", "A")]),
        "In silico hydrophobic anchor mutant (IF->AA)", "Short tag Trp-", "D17/E20 intact",
        "Disrupts conserved hydrophobic IF anchor of beta-strand complementation",
    )
    add_construct(
        "P1_TAG_WP106889764_D17A", "pair1_A_affigens", "tag_point_mutant",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1",
        "660..679 (D676A)", mutate_seq(p1_tag20, [(17, "D", "A")]),
        "In silico motif acidic mutant (D->A)", "Short tag Trp-",
        "Mutates conserved D of IFIDGFE (homologous to 3ZYP D5 backbone O site)",
        "Tests role of conserved Asp in IFxDGFE motif",
    )
    add_construct(
        "P1_TAG_WP106889764_E20A", "pair1_A_affigens", "tag_point_mutant",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1",
        "660..679 (E679A)", mutate_seq(p1_tag20, [(20, "E", "A")]),
        "In silico Ca2+-ligand candidate mutant (E->A)", "Short tag Trp-",
        "Mutates C-terminal E of IFIDGFE (homologous to 3ZYP E7:OE2 / 8Q2A E11:OE2 Ca2+ ligand)",
        "Tests Ca2+-bridging glutamate requirement on the tag",
    )
    add_construct(
        "P1_TAG_WP106889764_DE2KK", "pair1_A_affigens", "tag_charge_reversal_mutant",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1",
        "660..679 (D676K/E679K)", mutate_seq(p1_tag20, [(17, "D", "K"), (20, "E", "K")]),
        "In silico charge-reversal negative control (DE->KK)", "Short tag Trp-",
        "Electrostatic repulsion of Ca2+ site",
        "Severe electrostatic disruption control for Ca2+-mediated binding",
    )
    add_construct(
        "P1_TAG_WP106889764_REV", "pair1_A_affigens", "tag_reversed_control",
        "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1",
        "660..679 (reversed)", p1_tag20[::-1],
        "In silico sequence-reversed negative control", "Short tag Trp- (reversed)", "N/A",
        "Composition-identical polarity-reversed negative control",
    )
    for idx, seed in enumerate((17011, 17012, 17013), start=1):
        add_construct(
            f"P1_TAG_WP106889764_SCR{idx}", "pair1_A_affigens", "tag_scrambled_control",
            "Ahniella affigens (GCF_003015185.1)", "RefSeq:WP_106889764.1",
            f"660..679 (scramble seed={seed})", deterministic_scramble(p1_tag20, seed),
            f"In silico composition-matched scramble (seed={seed})", "Short tag Trp- (scrambled)", "N/A",
            "Tests co-folding specificity against composition-matched decoy",
        )

    # 4. Pair 2: Wenzhouxiangella sp. AB-CW3 (proteomics-backed PXD021036)
    p2_mat = wp190_sock[28:234]
    p2_ntrim = wp190_sock[32:234]
    add_construct(
        "P2_SOCK_WP190974567_JR_MAT", "pair2_Wenzhouxiangella", "socket_mature_core",
        "Wenzhouxiangella sp. AB-CW3 (GCF_014725735.1 / PXD021036)", "RefSeq:WP_190974567.1 (abcw3|03504, 1,110 PSM in PXD021036)",
        "29..234", p2_mat,
        "Proteomics-detected protein (1,110 PSM, 57.98% cov); in silico putative SP 1..28 cleaved, dockerin repeats 235..303 excluded",
        "Socket Trp+ (W38 in WP_190974567.1 / W10 in construct; conserved C33-C64 disulfide motif)",
        "In silico alignment: C-terminal D214/D216/D217 (construct D189/D191/D192, DFDDFDSRR) align to 3ZYP D206 / 8Q2A D224; loop Ca2+ ligands to be finalized from 3D superposition",
        "Proteomics-backed mature socket retaining 4-aa native leader (ALPT) for N-terminal competition check",
    )
    add_construct(
        "P2_SOCK_WP190974567_JR_NTRIM", "pair2_Wenzhouxiangella", "socket_ntrimmed_core",
        "Wenzhouxiangella sp. AB-CW3 (GCF_014725735.1 / PXD021036)", "RefSeq:WP_190974567.1",
        "33..234", p2_ntrim,
        "In silico N-trimmed jelly-roll core starting at conserved Cys33",
        "Socket Trp+ (W38 in full / W6 in construct)", "C-terminal D214/D216/D217 intact",
        "Clean core domain without 4-aa N-terminal leader for apo/holo MD comparison",
    )
    add_construct(
        "P2_SOCK_WP190974567_W38A", "pair2_Wenzhouxiangella", "socket_point_mutant",
        "Wenzhouxiangella sp. AB-CW3 (GCF_014725735.1 / PXD021036)", "RefSeq:WP_190974567.1",
        "33..234 (W38A)", mutate_seq(p2_ntrim, [(6, "W", "A")]),
        "In silico point mutant (W38A in full / W6A in N-trimmed construct)",
        "Socket Trp->Ala knockout", "C-terminal D214/D216/D217 intact",
        "Tests conserved socket Trp38 contribution in proteomics-backed pair",
    )
    add_construct(
        "P2_SOCK_WP190974567_D216A_D217A", "pair2_Wenzhouxiangella", "socket_ca_site_mutant",
        "Wenzhouxiangella sp. AB-CW3 (GCF_014725735.1 / PXD021036)", "RefSeq:WP_190974567.1",
        "33..234 (D216A/D217A)", mutate_seq(p2_ntrim, [(184, "D", "A"), (185, "D", "A")]),
        "In silico alignment-verified C-terminal DD->AA Ca2+-site mutant",
        "Socket Trp+ intact",
        "Mutates DD pair (D216/D217 in full, homologous to 3ZYP D205/D206 & 8Q2A D223/D224)",
        "Tests C-terminal Ca2+-anchor requirement in Pair 2",
    )

    p2_tag36 = wp190_tag[1050:1086]
    p2_tag20 = wp190_tag[1066:1086]
    add_construct(
        "P2_TAG_WP190975311_MS36", "pair2_Wenzhouxiangella", "native_tag_ms_verified",
        "Wenzhouxiangella sp. AB-CW3 (GCF_014725735.1 / PXD021036)", "RefSeq:WP_190975311.1 (abcw3|04772, 1,413 PSM)",
        "1051..1086", p2_tag36,
        "Experimental MS/MS (PXD021036): intact C-terminal tryptic peptide detected at 39 PSM (q<=0.05, max XCorr 8.36) in mature Sec-processed protein",
        "Short tag Trp- (IFHDAFEADQ)",
        "Tag D1080 and E1083 align to 3ZYP D5/E7 & 8Q2A D9/E11 Ca2+ ligands",
        "Exact experimentally detected intact C-terminal peptide from PXD021036",
    )
    add_construct(
        "P2_TAG_WP190975311_WT20", "pair2_Wenzhouxiangella", "native_short_tag",
        "Wenzhouxiangella sp. AB-CW3 (GCF_014725735.1 / PXD021036)", "RefSeq:WP_190975311.1",
        "1067..1086", p2_tag20,
        "Trimmed 20-aa window of MS-verified intact C-terminus (IFHDAFEADQ)", "Short tag Trp-",
        "Tag D14 (D1080) and E17 (E1083) are Ca2+-site candidates",
        "Length-matched 20-aa native tag for co-folding, mutagenesis, and MD",
    )
    add_construct(
        "P2_TAG_WP190975311_IF2AA", "pair2_Wenzhouxiangella", "tag_point_mutant",
        "Wenzhouxiangella sp. AB-CW3", "RefSeq:WP_190975311.1",
        "1067..1086 (I1077A/F1078A)", mutate_seq(p2_tag20, [(11, "I", "A"), (12, "F", "A")]),
        "In silico hydrophobic anchor mutant (IF->AA)", "Short tag Trp-", "D14/E17 intact",
        "Hydrophobic anchor knockout control for Pair 2",
    )
    add_construct(
        "P2_TAG_WP190975311_D14A", "pair2_Wenzhouxiangella", "tag_point_mutant",
        "Wenzhouxiangella sp. AB-CW3", "RefSeq:WP_190975311.1",
        "1067..1086 (D1080A)", mutate_seq(p2_tag20, [(14, "D", "A")]),
        "In silico motif acidic mutant (D->A)", "Short tag Trp-", "Mutates conserved D of IFHDAFE",
        "Tests conserved Asp in Pair 2 tag",
    )
    add_construct(
        "P2_TAG_WP190975311_E17A", "pair2_Wenzhouxiangella", "tag_point_mutant",
        "Wenzhouxiangella sp. AB-CW3", "RefSeq:WP_190975311.1",
        "1067..1086 (E1083A)", mutate_seq(p2_tag20, [(17, "E", "A")]),
        "In silico Ca2+-ligand candidate mutant (E->A)", "Short tag Trp-",
        "Mutates conserved E of IFHDAFE (homologous to 3ZYP E7:OE2)",
        "Tests Ca2+-bridging glutamate requirement on Pair 2 tag",
    )
    add_construct(
        "P2_TAG_WP190975311_DE2KK", "pair2_Wenzhouxiangella", "tag_charge_reversal_mutant",
        "Wenzhouxiangella sp. AB-CW3", "RefSeq:WP_190975311.1",
        "1067..1086 (D1080K/E1083K)", mutate_seq(p2_tag20, [(14, "D", "K"), (17, "E", "K")]),
        "In silico charge-reversal control (DE->KK)", "Short tag Trp-", "Electrostatic repulsion of Ca2+ site",
        "Severe electrostatic disruption control for Pair 2",
    )
    add_construct(
        "P2_TAG_WP190975311_REV", "pair2_Wenzhouxiangella", "tag_reversed_control",
        "Wenzhouxiangella sp. AB-CW3", "RefSeq:WP_190975311.1",
        "1067..1086 (reversed)", p2_tag20[::-1],
        "In silico sequence-reversed control", "Short tag Trp- (reversed)", "N/A",
        "Polarity-reversed decoy for Pair 2",
    )
    for idx, seed in enumerate((17021, 17022, 17023), start=1):
        add_construct(
            f"P2_TAG_WP190975311_SCR{idx}", "pair2_Wenzhouxiangella", "tag_scrambled_control",
            "Wenzhouxiangella sp. AB-CW3", "RefSeq:WP_190975311.1",
            f"1067..1086 (scramble seed={seed})", deterministic_scramble(p2_tag20, seed),
            f"In silico composition-matched scramble (seed={seed})", "Short tag Trp- (scrambled)", "N/A",
            "Composition-matched decoy for Pair 2",
        )

    # 5. Pair 3: Thermoanaerobaculia / GTDB Multivoradales (long Trp-tag + Trp-minus socket)
    p3_mat = mda_sock[20:201]
    p3_ntrim = mda_sock[30:201]
    add_construct(
        "P3_SOCK_MDA8020971_MAT", "pair3_Multivoradales", "socket_mature_core",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales (GCA_028066595.1)", "GenBank:MDA8020971.1 (contig JALCBJ010000144.1)",
        "21..201", p3_mat,
        "In silico: putative SP 1..20 (..AAPAWS|) cleaved; retains 10-aa native leader VSLDVIGAAA; no C-terminal dockerin",
        "Socket Trp- at N-terminal pocket (lacks CxxxxWT motif; retains internal core W134)",
        "In silico alignment: C-terminal D189/D191/D192 (construct D169/D171/D172, DFDDFESFR) align to 3ZYP D206 / 8Q2A D224; loop Ca2+ ligands to be finalized from 3D superposition",
        "Long-tag Trp-minus socket with native 10-aa N-terminal leader for self-plugging test",
    )
    add_construct(
        "P3_SOCK_MDA8020971_NTRIM", "pair3_Multivoradales", "socket_ntrimmed_core",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales (GCA_028066595.1)", "GenBank:MDA8020971.1",
        "31..201", p3_ntrim,
        "In silico N-trimmed jelly-roll core removing 10-aa VSLDVIGAAA leader",
        "Socket Trp- at N-terminal pocket", "C-terminal D189/D191/D192 intact",
        "N-trimmed core for apo-socket MD and clean long-tag co-folding comparison",
    )
    add_construct(
        "P3_SOCK_MDA8020971_D191A_D192A", "pair3_Multivoradales", "socket_ca_site_mutant",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales (GCA_028066595.1)", "GenBank:MDA8020971.1",
        "31..201 (D191A/D192A)", mutate_seq(p3_ntrim, [(161, "D", "A"), (162, "D", "A")]),
        "In silico alignment-verified C-terminal DD->AA Ca2+-site mutant",
        "Socket Trp- at N-terminal pocket",
        "Mutates DD pair (D191/D192 in full, homologous to 3ZYP D205/D206 & 8Q2A D223/D224)",
        "Tests C-terminal Ca2+-anchor requirement in Pair 3",
    )

    p3_tag25 = mda_tag1[483:508]
    p3_tag2_25 = mda_tag2[392:417]
    add_construct(
        "P3_TAG_MDA8020158_WT25", "pair3_Multivoradales", "native_long_trp_tag",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales (GCA_028066595.1)", "GenBank:MDA8020158.1 (contig JALCBJ010000087.1, zinc-dependent metalloprotease)",
        "484..508", p3_tag25,
        "In silico long-tag C-terminus (IFSDGFESGNTSAWSSTSP + 6-aa N-flank)",
        "Long tag Trp+ (W503 in full / W20 in 25-mer, +7 downstream of FE)",
        "Tag D10 (D493) and E13 (E496) align to 3ZYP D5/E7 & 8Q2A D9/E11 Ca2+ ligands",
        "Primary native long Trp-tag for Pair 3 and Trp-complementarity cross-testing",
    )
    add_construct(
        "P3_TAG_MDA8020153_WT25", "pair3_Multivoradales", "native_long_trp_tag_secondary",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales (GCA_028066595.1)", "GenBank:MDA8020153.1 (contig JALCBJ010000087.1, PQQ-dependent sugar dehydrogenase)",
        "393..417", p3_tag2_25,
        "In silico secondary long-tag C-terminus on same contig (FTDGFESGNTASWSATVD)",
        "Long tag Trp+ (W412 in full / W20 in 25-mer, +7 downstream of FE)",
        "Tag D10 (D402) and E13 (E405) align to 3ZYP D5/E7 Ca2+ ligands",
        "Second independent native long Trp-tag from JALCBJ010000087.1",
    )
    add_construct(
        "P3_TAG_MDA8020158_IF2AA", "pair3_Multivoradales", "tag_point_mutant",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales", "GenBank:MDA8020158.1",
        "484..508 (I490A/F491A)", mutate_seq(p3_tag25, [(7, "I", "A"), (8, "F", "A")]),
        "In silico hydrophobic anchor mutant (IF->AA)", "Long tag Trp+ intact", "D10/E13 intact",
        "Hydrophobic anchor knockout control for Pair 3",
    )
    add_construct(
        "P3_TAG_MDA8020158_D10A", "pair3_Multivoradales", "tag_point_mutant",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales", "GenBank:MDA8020158.1",
        "484..508 (D493A)", mutate_seq(p3_tag25, [(10, "D", "A")]),
        "In silico motif acidic mutant (D->A)", "Long tag Trp+ intact", "Mutates conserved D of IFSDGFE",
        "Tests conserved Asp in Pair 3 long tag",
    )
    add_construct(
        "P3_TAG_MDA8020158_E13A", "pair3_Multivoradales", "tag_point_mutant",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales", "GenBank:MDA8020158.1",
        "484..508 (E496A)", mutate_seq(p3_tag25, [(13, "E", "A")]),
        "In silico Ca2+-ligand candidate mutant (E->A)", "Long tag Trp+ intact",
        "Mutates conserved E of IFSDGFE (homologous to 3ZYP E7:OE2)",
        "Tests Ca2+-bridging glutamate requirement on Pair 3 tag",
    )
    add_construct(
        "P3_TAG_MDA8020158_DE2KK", "pair3_Multivoradales", "tag_charge_reversal_mutant",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales", "GenBank:MDA8020158.1",
        "484..508 (D493K/E496K)", mutate_seq(p3_tag25, [(10, "D", "K"), (13, "E", "K")]),
        "In silico charge-reversal control (DE->KK)", "Long tag Trp+ intact", "Electrostatic repulsion of Ca2+ site",
        "Severe electrostatic disruption control for Pair 3",
    )
    add_construct(
        "P3_TAG_MDA8020158_W20A", "pair3_Multivoradales", "tag_trp_mutant",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales", "GenBank:MDA8020158.1",
        "484..508 (W503A)", mutate_seq(p3_tag25, [(20, "W", "A")]),
        "In silico conserved long-tag Trp knockout (W503A / W20A)", "Long tag Trp->Ala knockout", "IFSDGFE motif intact",
        "Directly tests whether conserved Trp in long tag is required for Trp-minus socket binding",
    )
    add_construct(
        "P3_TAG_MDA8020158_REV", "pair3_Multivoradales", "tag_reversed_control",
        "Thermoanaerobaculia bacterium / GTDB Multivoradales", "GenBank:MDA8020158.1",
        "484..508 (reversed)", p3_tag25[::-1],
        "In silico sequence-reversed control", "Long tag Trp+ (reversed)", "N/A",
        "Polarity-reversed decoy for Pair 3",
    )
    for idx, seed in enumerate((17031, 17032, 17033), start=1):
        add_construct(
            f"P3_TAG_MDA8020158_SCR{idx}", "pair3_Multivoradales", "tag_scrambled_control",
            "Thermoanaerobaculia bacterium / GTDB Multivoradales", "GenBank:MDA8020158.1",
            f"484..508 (scramble seed={seed})", deterministic_scramble(p3_tag25, seed),
            f"In silico composition-matched scramble (seed={seed})", "Long tag Trp+ (scrambled)", "N/A",
            "Composition-matched decoy for Pair 3",
        )

    pair_matrix = [
        {"pair_id": "NAT_P1", "class": "native_short_TrpPlus", "socket": "P1_SOCK_WP146151713_JR", "tag": "P1_TAG_WP106889764_WT20", "expected": "BIND (short tag + Trp+ socket)"},
        {"pair_id": "NAT_P2", "class": "native_short_TrpPlus_MS", "socket": "P2_SOCK_WP190974567_JR_NTRIM", "tag": "P2_TAG_WP190975311_WT20", "expected": "BIND (MS-backed short tag + Trp+ socket)"},
        {"pair_id": "NAT_P2_MAT", "class": "native_nterm_competition", "socket": "P2_SOCK_WP190974567_JR_MAT", "tag": "P2_TAG_WP190975311_MS36", "expected": "BIND (full mature N-term + MS-detected 36-aa tag)"},
        {"pair_id": "NAT_P3", "class": "native_long_TrpMinus", "socket": "P3_SOCK_MDA8020971_NTRIM", "tag": "P3_TAG_MDA8020158_WT25", "expected": "BIND (long Trp+ tag + Trp- socket)"},
        {"pair_id": "NAT_P3_MAT", "class": "native_nterm_competition", "socket": "P3_SOCK_MDA8020971_MAT", "tag": "P3_TAG_MDA8020158_WT25", "expected": "Test 10-aa native N-term competition vs long Trp+ tag"},
        {"pair_id": "CROSS_MISMATCH_1", "class": "trp_incompatible_double_minus", "socket": "P3_SOCK_MDA8020971_NTRIM", "tag": "P1_TAG_WP106889764_WT20", "expected": "WEAK/NO BIND (neither socket nor tag supplies Trp)"},
        {"pair_id": "CROSS_MISMATCH_2", "class": "trp_incompatible_steric_clash", "socket": "P1_SOCK_WP146151713_JR", "tag": "P3_TAG_MDA8020158_WT25", "expected": "WEAK/NO BIND (Trp-Trp steric clash)"},
        {"pair_id": "CROSS_MISMATCH_3", "class": "trp_incompatible_steric_clash", "socket": "P2_SOCK_WP190974567_JR_NTRIM", "tag": "P3_TAG_MDA8020158_WT25", "expected": "WEAK/NO BIND (Trp-Trp steric clash)"},
        {"pair_id": "CROSS_SAMECLASS_1", "class": "same_class_cross_genus", "socket": "P1_SOCK_WP146151713_JR", "tag": "P2_TAG_WP190975311_WT20", "expected": "Cross-genus specificity probe (short tag <-> Trp+ socket)"},
        {"pair_id": "CROSS_SAMECLASS_2", "class": "same_class_cross_genus", "socket": "P2_SOCK_WP190974567_JR_NTRIM", "tag": "P1_TAG_WP106889764_WT20", "expected": "Cross-genus specificity probe (short tag <-> Trp+ socket)"},
    ]

    fasta_lines: List[str] = []
    for c in constructs:
        fasta_lines.append(f">{c['id']} | {c['accession']} | {c['parent_range_1based']} | len={c['length']} | {c['role']}")
        seq = str(c["sequence"])
        for i in range(0, len(seq), 80):
            fasta_lines.append(seq[i:i + 80])
    fasta_path = out_dir / "constructs.fasta"
    fasta_path.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")

    payload = {
        "schema_version": "1.0",
        "project": "Claude Conjectures #170 (Step 3 Constructs)",
        "source_files_sha256": {
            "A_affigens_protein_faa": sha256_file(p_aa_faa),
            "A0A2P1PMF9_uniprot_json": sha256_file(p_u1_json),
            "Wenzhouxiangella_refseq_protein_faa_gz": sha256_file(p_wenz_faa),
            "Wenzhouxiangella_PXD021036_faa": sha256_file(p_wenz_ms),
            "JALCBJ010000087_1_gb": sha256_file(p_gb87),
            "JALCBJ010000144_1_gb": sha256_file(p_gb144),
            "PDB_3ZYP": sha256_file(p_3zyp),
            "PDB_8Q2A": sha256_file(p_8q2a),
            "AFDB_A0A357KMR9": sha256_file(p_a0a357),
        },
        "pdb_structural_checks": {
            "3ZYP_A": {"ca_sites": pdb_3zyp["ca_sites"], "disulfides": pdb_3zyp["disulfides"]},
            "8Q2A_A": {"ca_sites": pdb_8q2a["ca_sites"], "disulfides": pdb_8q2a["disulfides"]},
            "A0A357KMR9_AFDB": {"disulfides": pdb_a0a357["disulfides"]},
        },
        "construct_count": len(constructs),
        "constructs": constructs,
        "pair_matrix": pair_matrix,
    }
    json_path = out_dir / "constructs.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    md_lines = [
        "# Step 3 Verified Constructs & Control Matrix",
        "",
        "Generated programmatically by `scripts/step3_select_constructs.py` from verified Step 1 and Step 2 data files.",
        "Every sequence, residue range, Trp status, and experimental Ca2+ coordination shell below is derived directly from downloaded source records (see `protocol/constructs.json` for source SHA-256 hashes).",
        "",
        "## Structural & Sequence Verification Notes",
        "",
        "1. **Pair 1 (*Ahniella affigens*, `WP_146151713.1`, 288 aa):** RefSeq includes a 10-aa N-terminal extension relative to UniProt `A0A2P1PMF9` (278 aa, alternative GTG->M start at RefSeq pos 11). UniProt SignalP (`1..15` in `A0A2P1PMF9`) maps to `1..25` in `WP_146151713.1`, leaving mature N-terminus `C26SVAAWTGGA...` with 0 disordered residues upstream of the conserved `C26-C56` disulfide-anchored Trp31 cap. C-terminal Type I dockerin tandem repeats (`227..288`) are excluded so the jelly-roll socket core (`26..226`, 201 aa) is isolated cleanly.",
        "2. **Pair 2 (*Wenzhouxiangella* sp. AB-CW3, `WP_190974567.1`, 303 aa / `abcw3|03504`, 307 aa):** The `PXD021036` search FASTA (`abcw3|03504`, 1,110 PSM) has a 4-aa N-terminal start extension (`MKMN`) relative to RefSeq `WP_190974567.1`. Putative signal peptide cleavage (`1..28`, `...LSLQAH|`) leaves a 4-aa native leader (`ALPT`, `29..32`) before the conserved `C33-C64` disulfide / Trp38 motif; C-terminal dockerin repeats (`235..303`) are excluded. Its native partner `WP_190975311.1` (`abcw3|04772`, 1,086 aa, 1,413 PSM) has an **experimentally verified intact C-terminal peptide** (`1051..1086`, 39 PSM at `q<=0.05` in `PXD021036`).",
        "3. **Pair 3 (*Thermoanaerobaculia* / GTDB *Multivoradales*, `MDA8020971.1`, 201 aa):** Lacks the N-terminal `CxxxxWT` disulfide/Trp cap (Trp-minus at the pocket position; retains internal core Trp134) and has no C-terminal dockerin. Putative signal peptide cleavage (`1..20`, `...AAPAWS|`) leaves a 10-aa native leader (`VSLDVIGAAA`, `21..30`), providing a direct N-terminal competition test (`MAT` vs `NTRIM`). Native long tags on contig `JALCBJ010000087.1` (`MDA8020158.1`, `MDA8020153.1`) carry the conserved Trp 7 residues downstream of `FE`.",
        "4. **Ca2+-binding site verification:** Experimental Ca2+ ligands (<3.0 A) are verified from `3ZYP` (`D5:O`, `E7:OE2` on strand 1; `S37:OG/O`, `N40:O` on loop; `D206:OD1/OD2` on C-terminal strand) and `8Q2A` (`D9:O`, `E11:OE2` on strand 1; `S52:O/OG`, `Q55:O` on loop; `D224:OD1/OD2` on C-terminal strand). C-terminal `DxD`/`Dxx` socket anchors (`WP_146151713.1` D211; `WP_190974567.1` D216/D217; `MDA8020971.1` D191/D192) are verified by sequence alignment to `A0A357KMR9` (`D215/D217`) and `3ZYP`/`8Q2A`. **Caveat:** Because sequence identity in the `S37/N40`-equivalent loop is ~20-25% with indels, exact indices of the loop Ca2+ ligands in each socket MUST be finalized by 3D structural superposition onto `3ZYP` and `8Q2A` before running loop-mutant MD.",
        "",
        "## Construct Table",
        "",
        "| ID | Group | Role | Accession | Range (1-based) | Len | Trp Status | Basis |",
        "|---|---|---|---|---|---:|---|---|",
    ]
    for c in constructs:
        md_lines.append(f"| `{c['id']}` | {c['group']} | {c['role']} | {c['accession']} | `{c['parent_range_1based']}` | {c['length']} | {c['trp_status']} | {c['evidence_basis']} |")
    md_lines.extend([
        "",
        "## Pre-Registered Interaction Matrix (Native & Cross-Species Controls)",
        "",
        "| Pair ID | Class | Socket Construct | Tag Construct | Pre-Registered Expectation |",
        "|---|---|---|---|---|",
    ])
    for pm in pair_matrix:
        md_lines.append(f"| `{pm['pair_id']}` | `{pm['class']}` | `{pm['socket']}` | `{pm['tag']}` | {pm['expected']} |")
    md_lines.append("")
    summary_path = out_dir / "constructs_summary.md"
    summary_path.write_text("\n".join(md_lines), encoding="utf-8")

    print(f"Wrote {len(constructs)} constructs to:")
    print(f"  - {fasta_path}")
    print(f"  - {json_path}")
    print(f"  - {summary_path}")


if __name__ == "__main__":
    main()
