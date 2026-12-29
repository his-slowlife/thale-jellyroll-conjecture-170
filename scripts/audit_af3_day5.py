#!/usr/bin/env python3
"""Day-5 AlphaFold Server audit for Conjecture #170: other native P1 tags, DRFE and the
XM2 P3 tag cut after FE, all on the full P1 socket + Ca.

Jobs designed in protocol/alphafold_server/day5_p1_other_tags.json (6). The archive
folds_day5_2026_12_29.zip contains 5 of them; C170_P1JR_WP106892599_1_pCa is absent.

Reuses scripts/audit_af3_day3.py -> audit_af3_day2.py -> audit_af3_day1_5samples_pae.py,
so definitions and thresholds are unchanged:
  * Ca ligands: protein O/N/S < 3.2 A from Ca; bridge classes as Day 1.
  * Backbone H-bonds: inter-chain N...O <= 3.3 A.
  * ipAE(S) = 0.5*(mean PAE[A,S] + mean PAE[S,A]); core = 7-residue motif window.
  * Clashes: inter-chain heavy-atom pairs < 2.0 A.
Register mapping to the XM2 reference (P3 tag motif B7-13):
  * P1 native tags (20 aa, motif ...FE at the C-terminus): B14-20, pos-5 B18, pos-7 B20.
  * DRFE tag (20 aa): B11-17, pos-5 B15, pos-7 B17.
  * XM2 P3 tag cut after FE (13 aa, motif ends at the C-terminus): B7-13, pos-5 B11, pos-7 B13.
The strict Day-1 motif search 'IF.D.FE' does not match LF/VF motifs (WP_106890007.1 LFADGFE,
WP_106891365.1 VFRDGFE), so for those tags the Day-1 rule falls back to the lowest 7-residue
window and its strict class cannot be FULL/HALF by construction. The parent-register class
(same ligand cutoff and class rules, positions from the tag's own register) is the class used.
It matches the strict class wherever the strict motif is found.

Geometry vs XM2 sample 0: socket CA superposition over all socket residues (as in the Day-3
P1 geometry table), then motif CA RMSD of the 7-residue motif onto XM2 B7-13, motif centroid
shift, and the angle between the motif pos1->pos7 CA vectors (about 180 deg = antiparallel).

Usage:
  python audit_af3_day5.py DAY5_DIR DAY3_DIR DAY2_DIR DAY1_DIR OUT_DIR [REPO_DIR] [P1_FULL_AFDB_CIF]
"""
import csv, glob, json, os, re, sys
import numpy as np
import gemmi

DAY5 = sys.argv[1] if len(sys.argv) > 1 else '/workspace/conjecture170/day5'
DAY3 = sys.argv[2] if len(sys.argv) > 2 else '/workspace/conjecture170/day3/jobs'
DAY2 = sys.argv[3] if len(sys.argv) > 3 else '/workspace/conjecture170/day2'
DAY1 = sys.argv[4] if len(sys.argv) > 4 else '/workspace/conjecture170/day1_folds'
REPO = sys.argv[6] if len(sys.argv) > 6 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = sys.argv[5] if len(sys.argv) > 5 else os.path.join(REPO, 'audit', 'af3_server_day5')
FULL_AF = sys.argv[7] if len(sys.argv) > 7 else '/workspace/conjecture170/day5_work/AF_P1_full.cif'

_argv = sys.argv
sys.argv = [sys.argv[0], '/nonexistent', '/nonexistent', '/nonexistent', REPO]
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import audit_af3_day3 as d3  # noqa: E402
sys.argv = _argv
d2 = d3.d2
d1 = d3.d1

P1_20 = dict(core=(14, 20), p5=18, p7=20)
DRFE = dict(core=(11, 17), p5=15, p7=17)
P3 = dict(core=(7, 13), p5=11, p7=13)
JOBS = {
    'c170_p1jr_drfetag_pca': dict(fam='P2', variant='DRFE', **DRFE, sock_off=0, group='day5',
                                 role='Day 5: full P1 socket + DRFE tag (P2 paralog WP_190973958.1) +Ca'),
    'c170_p1jr_wp170113253_1_pca': dict(fam='P1', variant='IFADGFE', **P1_20, sock_off=0, group='day5',
                                       role='Day 5: full P1 socket + native P1 tag WP_170113253.1 (IFADGFE) +Ca'),
    'c170_p1jr_wp106890007_1_pca': dict(fam='P1', variant='LFADGFE', **P1_20, sock_off=0, group='day5',
                                       role='Day 5: full P1 socket + native P1 tag WP_106890007.1 (LFADGFE) +Ca'),
    'c170_p1jr_wp106891365_1_pca': dict(fam='P1', variant='VFRDGFE', **P1_20, sock_off=0, group='day5',
                                       role='Day 5: full P1 socket + native P1 tag WP_106891365.1 (VFRDGFE) +Ca'),
    'c170_xm2_p3tag_cutfe_pca': dict(fam='P3', variant='XM2_cutFE', **P3, sock_off=0, group='day5',
                                    role='Day 5: full P1 socket + XM2 P3 tag cut after FE (LVPNDSIFSDGFE) +Ca'),
}
MISSING = 'C170_P1JR_WP106892599_1_pCa'
REFS = [
    (DAY1, 'c170_xm2_p1sock_p3tag_pca', 'P3', 'XM2', P3, 'Day-1 reference: P1 socket + full P3 tag (XM2) +Ca, positive control'),
    (DAY1, 'c170_xm2_p1sock_p3tag_mca', 'P3', 'XM2_mCa', P3, 'Day-1 reference: XM2 no Ca'),
    (DAY2, 'c170_nat_p1_wt20_pca', 'P1', 'WT', P1_20, 'Day-2 reference: native P1 (WP_106889764.1 WT20) +Ca'),
    (DAY1, 'c170_nat_p1_wt20_mca', 'P1', 'WT_mCa', P1_20, 'Day-1 reference: native P1 no Ca'),
    (DAY1, 'c170_xs1_p1sock_p2tag_pca', 'P2', 'XS1', DRFE, 'Day-1 reference: P1 socket + P2 DAFE tag +Ca'),
    (DAY2, 'c170_xs1_p1sock_p2tag_mca', 'P2', 'XS1_mCa', DRFE, 'Day-2 reference: XS1 no Ca'),
    (DAY3, 'c170_xs3_p1ntrim_drfetag_pca', 'P2', 'XS3', DRFE, 'Day-3 reference: P1 NTRIM socket + DRFE tag +Ca'),
    (DAY3, 'c170_nat_p1_wt30_pca', 'P1', 'WT30', dict(core=(24, 30), p5=28, p7=30), 'Day-3 reference: native P1 WT30 +Ca'),
    (DAY1, 'c170_p1_rev_pca', 'P1', 'REV', P1_20, 'Day-1 reference: P1 reversed tag +Ca'),
    (DAY1, 'c170_p1_scr1_pca', 'P1', 'SCR', P1_20, 'Day-1 reference: P1 scramble 1'),
    (DAY1, 'c170_p1_scr2_pca', 'P1', 'SCR', P1_20, 'Day-1 reference: P1 scramble 2'),
    (DAY1, 'c170_p1_scr3_pca', 'P1', 'SCR', P1_20, 'Day-1 reference: P1 scramble 3'),
    (DAY1, 'c170_p1_if2aa_pca', 'P1', 'IF2AA', P1_20, 'Day-1 reference: P1 IF->AA'),
    (DAY2, 'c170_p1_de2kk_pca', 'P1', 'DE2KK', P1_20, 'Day-2 reference: P1 DE->KK'),
    (DAY2, 'c170_p2_drfe_wp190973958_pca', 'P2', 'DRFE_on_P2', DRFE, 'Day-2 reference: DRFE on its own P2 socket +Ca'),
]


def cif(root, job, k):
    return glob.glob(os.path.join(root, job, f'*_model_{k}.cif'))[0]


def ca_site(ligA):
    res = {int(p.split(':')[0]) for p in ligA.split(';') if p}
    docked = bool(res & {28, 31, 186})
    alt = bool(res & {45, 47, 168})
    if docked and not alt:
        return 'docked_Q28_C31_D186'
    if alt and not docked:
        return 'alternative_N45_P47_D168'
    if docked and alt:
        return 'both'
    return 'other(' + ','.join(map(str, sorted(res))) + ')' if res else 'none'


# ---- geometry vs XM2 sample 0 (gemmi) ----
def ca_atoms(st, ch):
    out = {}
    for r in st[0][ch]:
        a = r.find_atom('CA', '*')
        if a:
            out[r.seqid.num] = np.array([a.pos.x, a.pos.y, a.pos.z])
    return out


def superpose(mob, ref, off_m=0):
    m = ca_atoms(mob, 'A'); r = ca_atoms(ref, 'A')
    common = sorted(k for k in m if k + off_m in r)
    P = np.array([m[k] for k in common]); Q = np.array([r[k + off_m] for k in common])
    pc = P.mean(0); qc = Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    rms = np.sqrt((((P - pc) @ R.T + qc - Q) ** 2).sum(1).mean())
    return (lambda X: (X - pc) @ R.T + qc), rms


REF = gemmi.read_structure(cif(DAY1, 'c170_xm2_p1sock_p3tag_pca', 0))
REF_MOTIF = np.array([ca_atoms(REF, 'B')[7 + i] for i in range(7)])


def geometry(root, job, core, off):
    rows = []
    for k in range(5):
        st = gemmi.read_structure(cif(root, job, k))
        apply, srms = superpose(st, REF, off)
        row = dict(socket_ca_rmsd_vs_xm2=float(srms))
        if core is not None:
            mt = ca_atoms(st, 'B')
            P = np.array([apply(mt[core[0] + i]) for i in range(7)])
            Q = REF_MOTIF
            row['motif_ca_rmsd_vs_xm2'] = float(np.sqrt(((P - Q) ** 2).sum(1).mean()))
            row['motif_centroid_shift_vs_xm2'] = float(np.linalg.norm(P.mean(0) - Q.mean(0)))
            row['motif_ca_rmsd_vs_xm2_reversed'] = float(np.sqrt(((P - Q[::-1]) ** 2).sum(1).mean()))
            v = P[6] - P[0]; w = Q[6] - Q[0]
            row['motif_axis_angle_vs_xm2_deg'] = float(np.degrees(np.arccos(np.clip(np.dot(v, w) / np.linalg.norm(v) / np.linalg.norm(w), -1, 1))))
            ion = [np.array([a.pos.x, a.pos.y, a.pos.z]) for ch in st[0] for r in ch if r.name == 'CA' for a in r]
            refion = [np.array([a.pos.x, a.pos.y, a.pos.z]) for ch in REF[0] for r in ch if r.name == 'CA' for a in r]
            if ion and refion:
                row['ca_shift_vs_xm2'] = float(np.linalg.norm(apply(ion[0]) - refion[0]))
        rows.append(row)
    return rows


def register_label(g):
    r, rr, ang = g.get('motif_ca_rmsd_vs_xm2'), g.get('motif_ca_rmsd_vs_xm2_reversed'), g.get('motif_axis_angle_vs_xm2_deg')
    if r is None:
        return ''
    if r <= 3.0:
        return 'XM2-like'
    if rr <= 4.5 and ang >= 120:
        return 'antiparallel_in_cleft'
    if g.get('motif_centroid_shift_vs_xm2', 99) <= 4.0:
        return 'in_cleft_other_orientation'
    return 'elsewhere'


def msa_templates(root, job):
    d = os.path.join(root, job)
    def n(pat):
        fs = glob.glob(os.path.join(d, 'msas', pat))
        return sum(1 for l in open(fs[0]) if l.startswith('>')) if fs else 0
    ta = sorted(os.path.basename(f) for f in glob.glob(os.path.join(d, 'templates', '*chains_a.cif')))
    tb = sorted(os.path.basename(f) for f in glob.glob(os.path.join(d, 'templates', '*chains_b.cif')))
    ids = lambda fs, ch: ','.join(re.search(r'^data_(\S+)', open(os.path.join(d, 'templates', f)).read(), re.M).group(1) for f in fs)
    return dict(socket_unpaired_msa_seqs=n('*unpaired_msa_chains_a.a3m'), tag_unpaired_msa_seqs=n('*unpaired_msa_chains_b.a3m'),
                socket_templates=len(ta), socket_template_ids=ids(ta, 'a'), tag_templates=len(tb), tag_template_ids=ids(tb, 'b'))


def verify_inputs():
    design = {j['name'].lower(): j for j in json.load(open(os.path.join(REPO, 'protocol/alphafold_server/day5_p1_other_tags.json')))}
    xm2 = None
    rows = []
    present = sorted(os.path.basename(p) for p in glob.glob(os.path.join(DAY5, 'c170_*')))
    for job in present:
        d = os.path.join(DAY5, job)
        jr = json.load(open(glob.glob(os.path.join(d, '*job_request.json'))[0]))
        jr = jr[0] if isinstance(jr, list) else jr
        req = d2.norm(jr['sequences'])
        prots = [x[1] for x in req if x[0] == 'P']
        ions = [f"{x[1]}x{x[2]}" for x in req if x[0] == 'ion']
        dj = design.get(jr['name'].lower())
        ok = []
        for k in range(5):
            at = d1.parse_cif(cif(DAY5, job, k))
            nca = sum(1 for a in at if a['comp'] == 'CA' and a['el'] == 'CA')
            ok.append(d1.chain_seq(at, 'A') == prots[0] and d1.chain_seq(at, 'B') == prots[1] and nca == (1 if ions else 0))
        xm2at = d1.parse_cif(cif(DAY1, 'c170_xm2_p1sock_p3tag_pca', 0))
        strict = re.search(r'IF.D.FE', prots[1])
        relaxed = [m.start() + 1 for m in re.finditer(r'[ILMV]F.[DE].FE', prots[1])]
        rows.append(dict(job=job, request_name=jr['name'], in_day5_design=dj is not None,
                         request_matches_design=(d2.norm(dj['sequences']) == req) if dj else False,
                         seed=','.join(jr.get('modelSeeds') or []) or 'auto',
                         n_models=len(glob.glob(os.path.join(d, '*_model_*.cif'))),
                         socket_len=len(prots[0]), socket_identical_to_XM2_socket=prots[0] == d1.chain_seq(xm2at, 'A'),
                         tag_seq=prots[1], tag_len=len(prots[1]), ions=','.join(ions) or 'none',
                         models_match_request=f"{sum(ok)}/5",
                         strict_IF_D_FE_start=strict.start() + 1 if strict else 'not found',
                         relaxed_motif_start=','.join(map(str, relaxed)) or 'not found',
                         motif_ends_at_c_terminus=(prots[1].endswith('FE'))))
    for name in design:
        if name not in present:
            j = design[name]
            prots = [s['proteinChain']['sequence'] for s in j['sequences'] if 'proteinChain' in s]
            rows.append(dict(job=name.lower(), request_name=name, in_day5_design=True, request_matches_design='absent from archive',
                             socket_len=len(prots[0]), tag_seq=prots[1], tag_len=len(prots[1])))
    return rows


def tail_contacts_xm2():
    rows = []
    for k in range(5):
        at = d1.parse_cif(cif(DAY1, 'c170_xm2_p1sock_p3tag_pca', k))
        A = [a for a in at if a['chain'] == 'A' and a['comp'] in d1.AA3 and a['el'] != 'H']
        seqB = d1.chain_seq(at, 'B')
        for r in range(14, 26):
            B = [a for a in at if a['chain'] == 'B' and int(a['seq']) == r and a['el'] != 'H']
            D = np.linalg.norm(d1.xyz(B)[:, None, :] - d1.xyz(A)[None, :, :], axis=-1)
            cont = sorted({int(A[j]['seq']) for j in np.where(D < d1.CONTACT_CUT)[1]})
            rows.append(dict(job='c170_xm2_p1sock_p3tag_pca', sample=k, tag_residue=f"{seqB[r-1]}{r}",
                             n_socket_residues_within_4_5A=len(cont), socket_residues=','.join(map(str, cont))))
    return rows


def full_length_check():
    """AlphaFold DB monomer model of UniProt A0A2P1PMF9 (278 aa = WP_146151713.1 residues 11-288).
    UniProt n = WP n - 10; construct residue c = WP (c + 25) = UniProt (c + 15)."""
    if not os.path.exists(FULL_AF):
        return [], {}
    st = gemmi.read_structure(FULL_AF)
    res = {r.seqid.num: r for r in st[0][0]}
    heavy = lambda i: [a for a in res[i] if a.element.name != 'H']
    plddt = {i: float(np.mean([a.b_iso for a in res[i]])) for i in res}
    rows = []
    for i in range(217, 279):  # dockerin WP 227-288
        for j in range(1, 217):
            dm = min(a.pos.dist(b.pos) for a in heavy(i) for b in heavy(j))
            if dm < 4.5:
                rows.append(dict(dockerin_uniprot=i, dockerin_wp=i + 10, dockerin_res=res[i].name,
                                 partner_uniprot=j, partner_wp=j + 10, partner_construct=(j - 15 if j >= 16 else ''),
                                 partner_res=res[j].name, min_heavy_dist=round(dm, 2),
                                 partner_in_construct=16 <= j <= 216))
    summ = dict(plddt_dockerin_mean=float(np.mean([plddt[i] for i in range(217, 279)])),
                plddt_core_mean=float(np.mean([plddt[i] for i in range(16, 217)])))
    ca = lambda i: np.array([res[i].find_atom('CA', '*').pos.x, res[i].find_atom('CA', '*').pos.y, res[i].find_atom('CA', '*').pos.z])
    for c in (28, 31, 186, 188, 190, 192):
        u = c + 15
        ds = sorted((float(np.linalg.norm(ca(i) - ca(u))), i + 10) for i in range(217, 279))
        summ[f'construct_{c}_nearest_dockerin_CA'] = f"{ds[0][0]:.1f} A (WP {ds[0][1]})"
    return rows, summ


def write_tsv(path, rows, cols=None):
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows:
            w.writerow(['' if r.get(c) is None else (f"{r[c]:.3f}" if isinstance(r.get(c), float) else r.get(c)) for c in cols])


def fmt(x, n=2):
    return d1.r2(x, n)


def main():
    os.makedirs(OUT, exist_ok=True)
    write_tsv(os.path.join(OUT, 'af3_day5_input_verification.tsv'), verify_inputs())
    per_sample, per_job, msa_rows = [], [], []
    todo = [(DAY5, j, s['fam'], s['variant'], dict(core=s['core'], p5=s['p5'], p7=s['p7']), s['sock_off'], s['role'], 'day5', 'day5') for j, s in JOBS.items()]
    todo += [(root, j, fam, var, reg, 10 if 'ntrim' in j else 0, role, 'day3' if root == DAY3 else 'day2' if root == DAY2 else 'day1', 'reference')
             for root, j, fam, var, reg, role in REFS]
    for root, job, fam, var, reg, off, role, day, group in todo:
        spec = dict(reg, sock_off=off, variant=var, group=group)
        ss = d3.analyse_complex(root, job, spec, day)
        geo = geometry(root, job, reg['core'] if var not in ('REV', 'SCR') else None, off)
        for s, g in zip(ss, geo):
            s['family'] = fam
            s.update(g)
            s['ca_site'] = ca_site(s['ca_ligA_fullnum'])
            s['register_vs_xm2'] = register_label(g)
            s['strict_pattern_found'] = s['motif_found']
        per_sample += ss
        row = d3.summarise(job, ss, role, group)
        row['day'] = day
        row['family'] = fam
        row['iptm_mean'] = fmt(float(np.mean([s['iptm_socket_tag'] for s in ss])))
        pc = [s['parent_cls'] for s in ss]
        row['parentreg_classes_0to4'] = ','.join(pc)
        row['ca_site_0to4'] = ','.join(s['ca_site'] for s in ss)
        for key in ('socket_ca_rmsd_vs_xm2', 'motif_ca_rmsd_vs_xm2', 'motif_centroid_shift_vs_xm2', 'motif_ca_rmsd_vs_xm2_reversed',
                    'motif_axis_angle_vs_xm2_deg', 'ca_shift_vs_xm2'):
            if all(s.get(key) is None for s in ss):
                continue
            row[key + '_0to4'] = ','.join(fmt(s.get(key), 1 if 'deg' in key else 2) for s in ss)
        row['register_vs_xm2_0to4'] = ','.join(s['register_vs_xm2'] for s in ss)
        row['strict_pattern_found_0to4'] = ','.join(str(s['strict_pattern_found']) for s in ss)
        row['day1rule_core_label_0to4'] = row.pop('core_label_0to4', '')
        mt = msa_templates(root, job)
        row.update(mt)
        msa_rows.append(dict(job=job, day=day, **mt))
        per_job.append(row)
    jcols = ['job', 'day', 'group', 'role', 'family', 'variant', 'seed', 'tag_seq', 'parent_core', 'strict_pattern_found_0to4',
             'iptm_socket_tag_0to4', 'iptm_mean', 'iptm_best_sample', 'ipae_parent_core_mean', 'ipae_parent_core_0to4',
             'day1rule_core_label_0to4', 'ipae_core_0to4', 'parentreg_classes_0to4', 'day1rule_classes_0to4',
             'pos5_O_ca_0to4', 'pos7_OE_ca_0to4', 'ca_site_0to4', 'ca_ligA_fullnum_0to4', 'ca_ligB_0to4', 'ca_plddt_0to4',
             'hb_pairs_fullnum_0to4', 'n_hb_0to4', 'register_vs_xm2_0to4', 'motif_ca_rmsd_vs_xm2_0to4',
             'motif_centroid_shift_vs_xm2_0to4', 'motif_ca_rmsd_vs_xm2_reversed_0to4', 'motif_axis_angle_vs_xm2_deg_0to4',
             'socket_ca_rmsd_vs_xm2_0to4', 'ca_shift_vs_xm2_0to4', 'plddt_parent_core_0to4', 'tag_plddt_0to4', 'socket_plddt_mean',
             'ipae_nflank_0to4', 'ipae_cflank_0to4', 'clash_pairs_lt2_0to4', 'disulfide_sg_0to4',
             'socket_unpaired_msa_seqs', 'tag_unpaired_msa_seqs', 'socket_templates', 'socket_template_ids', 'tag_templates', 'tag_template_ids']
    write_tsv(os.path.join(OUT, 'af3_day5_per_job.tsv'), per_job, jcols)
    pcols = ['job', 'day', 'group', 'sample', 'seed', 'family', 'variant', 'socket_len', 'seqB', 'ranking_score',
             'iptm_socket_tag', 'iptm_summary', 'cls', 'parent_cls', 'strict_pattern_found', 'ca_site', 'ca_plddt', 'ligA', 'ca_ligA_fullnum', 'ligB',
             'pos5_res', 'pos5_O_ca', 'pos7_res', 'pos7_OE_ca',
             'n_hb', 'n_hb_35', 'hb_pairs_fullnum', 'hb_nflank', 'hb_motif', 'hb_cflank',
             'ipae_whole', 'core_label', 'ipae_core', 'parent_core', 'ipae_parent_core', 'plddt_parent_core',
             'nflank', 'ipae_nflank', 'cflank', 'ipae_cflank', 'tag_plddt', 'socket_plddt',
             'register_vs_xm2', 'motif_ca_rmsd_vs_xm2', 'motif_centroid_shift_vs_xm2', 'motif_ca_rmsd_vs_xm2_reversed',
             'motif_axis_angle_vs_xm2_deg', 'socket_ca_rmsd_vs_xm2', 'ca_shift_vs_xm2',
             'motif_socket_contacts_fullnum', 'clash_pairs_lt2', 'min_interchain_dist', 'disulfide_sg', 'has_clash_flag']
    with open(os.path.join(OUT, 'af3_day5_per_sample.tsv'), 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(pcols)
        for s in per_sample:
            out = []
            for c in pcols:
                v = s.get(c)
                if isinstance(v, float):
                    v = f"{v:.3f}" if ('ipae' in c or c == 'ranking_score') else f"{v:.2f}"
                if isinstance(v, (np.floating,)):
                    v = f"{float(v):.2f}"
                out.append('' if v is None else v)
            w.writerow(out)
    write_tsv(os.path.join(OUT, 'af3_day5_msa_templates.tsv'), msa_rows)
    write_tsv(os.path.join(OUT, 'af3_day5_xm2_tail_contacts.tsv'), tail_contacts_xm2())
    rows, summ = full_length_check()
    if rows:
        write_tsv(os.path.join(OUT, 'af3_day5_p1_fulllength_dockerin_contacts.tsv'), rows)
        json.dump(summ, open(os.path.join(OUT, 'af3_day5_p1_fulllength_summary.json'), 'w'), indent=1)
    print(f"{len(per_job)} jobs, {len(per_sample)} samples -> {OUT}")
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main()
