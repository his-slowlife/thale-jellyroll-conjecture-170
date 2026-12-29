#!/usr/bin/env python3
"""Day-3 AlphaFold Server audit for Conjecture #170.

Jobs (14 unique; 15 folders received):
  * 5 jobs from protocol/alphafold_server/day3_pos5_swaps.json (P2 socket):
      DAFE A15R, DRFE R15A, DAFE A15G, DRFE R15G (+Ca) and DRFE without Ca.
  * 9 jobs from protocol/alphafold_server/day4_pair1_diagnosis.json (Pair-1 diagnosis),
      received in a second archive together with a duplicate DAFE A15R run.
  * The duplicate c170_p2_dafe_a15r_pca is compared file by file and counted once.

Reuses scripts/audit_af3_day2.py (which imports scripts/audit_af3_day1_5samples_pae.py),
so every definition and threshold is identical to the Day-1/Day-2 audits:
  * Ca2+ ligands: protein O/N/S atoms < 3.2 A from the CA ion; bridge classes as Day 1.
  * Inter-chain backbone H-bonds: N...O <= 3.3 A (3.5 A also counted).
  * ipAE(S) = 0.5*(mean PAE[A,S] + mean PAE[S,A]); core = the 7-residue motif window.
  * Clashes: inter-chain heavy-atom pairs < 2.0 A; socket disulfide SG-SG; AF3 has_clash.
Register mapping (each tag's own register):
  * P2 tags (DAFE/DRFE scaffolds, 20 aa): motif B11-17, pos-5 = B15, pos-7 = B17.
  * P1 WT20 tag AQGSGTILDDDNRIFIDGFE: motif B14-20, pos-5 = B18, pos-7 = B20.
  * P1 WT30 tag (WT20 + 10 N-terminal residues): motif B24-30, pos-5 = B28, pos-7 = B30.
  * XS3 DRFE tag on the P1 NTRIM socket: P2 register B11-17.
  * P1 NTRIM REV: no register; Day-1 min-window core kept, reversed parent core B1-7 reported.
  * D211A mutates the socket, not the tag, so the tag register is unchanged.
  * Apo sockets (no tag): only Ca placement, Ca pLDDT and socket pLDDT.
Socket residue numbering: NTRIM sockets lack the first 10 residues (CSVAAWTGGA) of the
full P1 socket construct, so socket_offset = 10 is added to put H-bond partners and Ca
ligands on the full-construct numbering (columns *_fullnum).

Usage:
  python audit_af3_day3.py DAY3_DIR DAY2_DIR DAY1_DIR OUT_DIR [REPO_DIR] [DUP_A_DIR DUP_B_DIR]
"""
import csv, glob, hashlib, json, os, sys
import numpy as np

ARGS = sys.argv[1:]
REPO = ARGS[4] if len(ARGS) > 4 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.argv = [sys.argv[0], '/nonexistent', '/nonexistent', '/nonexistent', REPO]
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import audit_af3_day2 as d2  # noqa: E402
d1 = d2.d1

DAY3 = ARGS[0] if ARGS else '/workspace/conjecture170/day3/jobs'
DAY2 = ARGS[1] if len(ARGS) > 1 else '/workspace/conjecture170/day2'
DAY1 = ARGS[2] if len(ARGS) > 2 else '/workspace/conjecture170/day1_folds'
OUT = ARGS[3] if len(ARGS) > 3 else os.path.join(REPO, 'audit', 'af3_server_day3')
DUP_A = ARGS[5] if len(ARGS) > 5 else '/workspace/conjecture170/day3/incoming_a/c170_p2_dafe_a15r_pca'
DUP_B = ARGS[6] if len(ARGS) > 6 else '/workspace/conjecture170/day3/incoming_b/c170_p2_dafe_a15r_pca'

# job -> dict(fam, variant, core, p5, p7, sock_off, group, role)
P2 = dict(core=(11, 17), p5=15, p7=17)
P1_20 = dict(core=(14, 20), p5=18, p7=20)
P1_30 = dict(core=(24, 30), p5=28, p7=30)
JOBS = {
    'c170_p2_dafe_a15r_pca': dict(fam='P2', variant='DAFE_A15R', **P2, sock_off=0, group='swap',
                                 role='DAFE scaffold, pos-5 A->R, +Ca'),
    'c170_p2_drfe_r15a_pca': dict(fam='P2', variant='DRFE_R15A', **P2, sock_off=0, group='swap',
                                 role='DRFE scaffold, pos-5 R->A, +Ca'),
    'c170_p2_dafe_a15g_pca': dict(fam='P2', variant='DAFE_A15G', **P2, sock_off=0, group='swap',
                                 role='DAFE scaffold, pos-5 A->G, +Ca'),
    'c170_p2_drfe_r15g_pca': dict(fam='P2', variant='DRFE_R15G', **P2, sock_off=0, group='swap',
                                 role='DRFE scaffold, pos-5 R->G, +Ca'),
    'c170_p2_drfe_wp190973958_mca': dict(fam='P2', variant='DRFE_mCa', **P2, sock_off=0, group='swap',
                                        role='DRFE scaffold, pos-5 R, no Ca'),
    'c170_p1_d211a_wt20_pca': dict(fam='P1', variant='D211A', **P1_20, sock_off=0, group='p1',
                                  role='P1 socket Ca-site mutant D211A (construct D186A) + native WT20 +Ca'),
    'c170_p1_apo_jr_pca': dict(fam='P1', variant='APO_JR', core=None, p5=None, p7=None, sock_off=0, group='apo',
                              role='P1 full socket alone +Ca'),
    'c170_p1_ntrim_wt20_pca': dict(fam='P1', variant='NTRIM_WT20', **P1_20, sock_off=10, group='p1',
                                  role='P1 NTRIM socket + native WT20 +Ca'),
    'c170_p1_ntrim_wt30_pca': dict(fam='P1', variant='NTRIM_WT30', **P1_30, sock_off=10, group='p1',
                                  role='P1 NTRIM socket + native WT30 +Ca'),
    'c170_p1_apo_ntrim_pca': dict(fam='P1', variant='APO_NTRIM', core=None, p5=None, p7=None, sock_off=10,
                                 group='apo', role='P1 NTRIM socket alone +Ca'),
    'c170_p1_w31a_wt20_pca': dict(fam='P1', variant='W31A', **P1_20, sock_off=0, group='p1',
                                 role='P1 socket W31A (construct W6A) + native WT20 +Ca'),
    'c170_xs3_p1ntrim_drfetag_pca': dict(fam='P2', variant='XS3_DRFE', **P2, sock_off=10, group='p1',
                                        role='P1 NTRIM socket + DRFE tag (P2 paralog) +Ca'),
    'c170_nat_p1_wt30_pca': dict(fam='P1', variant='WT30', **P1_30, sock_off=0, group='p1',
                                role='P1 full socket + native WT30 +Ca'),
    'c170_p1_ntrim_rev_pca': dict(fam='P1', variant='REV', **P1_20, sock_off=10, group='p1',
                                 role='P1 NTRIM socket + reversed WT20 (negative control) +Ca'),
}
REFS = [  # (root, job, fam, variant, sock_off, role)
    (DAY2, 'c170_p2_drfe_wp190973958_pca', 'P2', 'DRFE', 0, 'Day-2 reference: DRFE scaffold, pos-5 R, +Ca'),
    (DAY1, 'c170_nat_p2_wt20_pca', 'P2', 'DAFE', 0, 'Day-1 reference: DAFE scaffold, pos-5 A, +Ca'),
    (DAY1, 'c170_nat_p2_wt20_mca', 'P2', 'DAFE_mCa', 0, 'Day-1 reference: DAFE scaffold, pos-5 A, no Ca'),
    (DAY2, 'c170_nat_p1_wt20_pca', 'P1', 'WT', 0, 'Day-2 reference: native P1 +Ca'),
    (DAY1, 'c170_nat_p1_wt20_mca', 'P1', 'WT_mCa', 0, 'Day-1 reference: native P1 no Ca'),
    (DAY1, 'c170_xm2_p1sock_p3tag_pca', 'P3', 'XM2', 0, 'Day-1 reference: P1 socket + P3 tag +Ca'),
    (DAY1, 'c170_xs2_p2sock_p1tag_pca', 'P1', 'XS2', 0, 'Day-1 reference: P2 socket + P1 tag +Ca'),
    (DAY1, 'c170_xs1_p1sock_p2tag_pca', 'P2', 'XS1', 0, 'Day-1 reference: P1 socket + P2 tag +Ca'),
    (DAY2, 'c170_xs1_p1sock_p2tag_mca', 'P2', 'XS1_mCa', 0, 'Day-2 reference: P1 socket + P2 tag no Ca'),
    (DAY1, 'c170_p1_rev_pca', 'P1', 'REV', 0, 'Day-1 reference: P1 full socket + reversed tag +Ca'),
    (DAY1, 'c170_p1_scr1_pca', 'P1', 'SCR', 0, 'Day-1 reference: P1 scramble 1'),
    (DAY1, 'c170_p1_scr2_pca', 'P1', 'SCR', 0, 'Day-1 reference: P1 scramble 2'),
    (DAY1, 'c170_p1_scr3_pca', 'P1', 'SCR', 0, 'Day-1 reference: P1 scramble 3'),
    (DAY1, 'c170_p1_if2aa_pca', 'P1', 'IF2AA', 0, 'Day-1 reference: P1 IF->AA'),
    (DAY2, 'c170_p1_de2kk_pca', 'P1', 'DE2KK', 0, 'Day-2 reference: P1 DE->KK'),
]


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def compare_dup():
    rows = []
    fa = sorted(os.path.relpath(p, DUP_A) for p in glob.glob(os.path.join(DUP_A, '**', '*'), recursive=True) if os.path.isfile(p))
    fb = sorted(os.path.relpath(p, DUP_B) for p in glob.glob(os.path.join(DUP_B, '**', '*'), recursive=True) if os.path.isfile(p))
    for f in sorted(set(fa) | set(fb)):
        a = sha(os.path.join(DUP_A, f)) if f in fa else ''
        b = sha(os.path.join(DUP_B, f)) if f in fb else ''
        note = ''
        if a != b and f.endswith('.json'):
            try:
                ja, jb = json.load(open(os.path.join(DUP_A, f))), json.load(open(os.path.join(DUP_B, f)))
                if isinstance(ja, list) and isinstance(jb, list) and all(isinstance(x, dict) for x in ja + jb):
                    same_names = [x.get('name') for x in ja] == [y.get('name') for y in jb]
                    same_pairs = all(sorted(zip(x['queryIndices'], x['templateIndices'])) == sorted(zip(y['queryIndices'], y['templateIndices'])) for x, y in zip(ja, jb))
                    note = f"same template names in same order={same_names}; (query, template) index pairs identical as sets={same_pairs}; differs only in entry order"
                elif isinstance(ja, dict) and isinstance(jb, dict):
                    same_keys = set(ja) == set(jb)
                    same_sets = all(sorted(map(str, ja[k])) == sorted(map(str, jb[k])) if isinstance(ja[k], list) else ja[k] == jb[k] for k in ja) if same_keys else False
                    note = f"same keys={same_keys}; same content ignoring list order={same_sets}"
            except Exception as e:
                note = f'compare failed: {e}'
        rows.append(dict(file=f, sha256_archive_a=a, sha256_archive_b=b, identical=a == b, note=note))
    return rows


def verify_inputs():
    inputs = d2.load_inputs()
    rows = []
    for job in JOBS:
        d = os.path.join(DAY3, job)
        jr = json.load(open(glob.glob(os.path.join(d, '*job_request.json'))[0]))
        jr = jr[0] if isinstance(jr, list) else jr
        req = d2.norm(jr['sequences'])
        prots = [x[1] for x in req if x[0] == 'P']
        ions = [f"{x[1]}x{x[2]}" for x in req if x[0] == 'ion']
        matches = [f for f, j in inputs.get(jr['name'].lower(), []) if d2.norm(j['sequences']) == req]
        diffs = [f for f, j in inputs.get(jr['name'].lower(), []) if d2.norm(j['sequences']) != req]
        ok = []
        for k in range(5):
            at = d1.parse_cif(glob.glob(os.path.join(d, f'*_model_{k}.cif'))[0])
            nca = sum(1 for a in at if a['comp'] == 'CA' and a['el'] == 'CA')
            good = d1.chain_seq(at, 'A') == prots[0] and nca == (1 if ions else 0)
            if len(prots) > 1:
                good = good and d1.chain_seq(at, 'B') == prots[1]
            else:
                good = good and d1.chain_seq(at, 'B') == ''
            ok.append(good)
        rows.append(dict(job=job, request_name=jr['name'], group=JOBS[job]['group'],
                         seed=','.join(jr.get('modelSeeds') or []) or 'auto',
                         socket_len=len(prots[0]), socket_seq=prots[0],
                         tag_seq=prots[1] if len(prots) > 1 else '', ions=','.join(ions) or 'none',
                         input_files_matching=';'.join(matches), input_files_differing=';'.join(diffs),
                         models_match_request_5=f"{sum(ok)}/5"))
    return rows


def fullnum(pairs, off):
    out = []
    for a, i, b, j, dist in pairs:
        ii = i + off if a == 'A' else i
        jj = j + off if b == 'A' else j
        out.append(f"{a}{ii}-{b}{jj}")
    return ';'.join(out)


def lig_fullnum(lig, off):
    if not lig or not off:
        return lig
    parts = []
    for p in lig.split(';'):
        s, rest = p.split(':', 1)
        parts.append(f"{int(s) + off}:{rest}")
    return ';'.join(parts)


def tag_contacts_with_socket(at, lo, hi, cut=4.5):
    """Socket residues (chain A numbering) with any heavy atom < cut from tag residues lo..hi."""
    xs = [a for a in at if a['chain'] == 'B' and lo <= int(a['seq']) <= hi and a['comp'] in d1.AA3 and a['el'] != 'H']
    ys = [a for a in at if a['chain'] == 'A' and a['comp'] in d1.AA3 and a['el'] != 'H']
    if not xs or not ys:
        return ''
    D = np.linalg.norm(d1.xyz(xs)[:, None, :] - d1.xyz(ys)[None, :, :], axis=-1)
    res = sorted({int(ys[j]['seq']) for j in np.where(D < cut)[1]})
    return ','.join(f"{d1.ONE[[a for a in ys if int(a['seq']) == r][0]['comp']]}{r}" for r in res)


def analyse_complex(root, job, spec, day):
    # Register d2.analyse through a family entry carrying this tag's own register.
    d2.FAM['_D3'] = (tuple(spec['core']), spec['p5'], spec['p7'], None)
    ss = d2.analyse(root, job, '_D3', spec['variant'])
    off = spec['sock_off']
    for s in ss:
        s['day'] = day
        s['group'] = spec.get('group', 'reference')
        s['socket_offset'] = off
        d = os.path.join(root, job)
        at = d1.parse_cif(glob.glob(os.path.join(d, f"*model_{s['sample']}.cif"))[0])
        s['socket_len'] = len(d1.chain_seq(at, 'A'))
        hb = d1.hbonds(at, d1.HB_CUT)
        s['hb_pairs_fullnum'] = fullnum(hb, off)
        s['ca_ligA_fullnum'] = lig_fullnum(s['ligA'], off)
        # tag N-flank = residues before the motif window; C-flank = residues after it
        c0, c1 = spec['core']
        L = len(s['seqB'])
        nfl = list(range(1, c0))
        cfl = list(range(c1 + 1, L + 1))
        fd = json.load(open(glob.glob(os.path.join(d, f"*full_data_{s['sample']}.json"))[0]))
        pae = np.array(fd['pae'], dtype=float)
        tc = np.array(fd['token_chain_ids']); tr = np.array(fd['token_res_ids'], dtype=int)
        idxA = np.where(tc == 'A')[0]; idxB = np.where(tc == 'B')[0]
        ip = lambda res: d1.ipae(pae, idxA, idxB[np.isin(tr[idxB], res)]) if res else None
        s['ipae_nflank'] = ip(nfl)
        s['ipae_cflank'] = ip(cfl)
        s['nflank'] = f"{s['seqB'][:c0-1]}@1-{c0-1}"
        s['cflank'] = f"{s['seqB'][c1:]}@{c1+1}-{L}" if cfl else ''
        # H-bonds that involve the tag N-flank / motif / C-flank
        def region(i):
            return 'N' if i < c0 else 'M' if i <= c1 else 'C'
        s['hb_nflank'] = sum(1 for a, i, b, j, _ in hb if region(i if a == 'B' else j) == 'N')
        s['hb_motif'] = sum(1 for a, i, b, j, _ in hb if region(i if a == 'B' else j) == 'M')
        s['hb_cflank'] = sum(1 for a, i, b, j, _ in hb if region(i if a == 'B' else j) == 'C')
        s['nflank_socket_contacts'] = tag_contacts_with_socket(at, 1, c0 - 1) if nfl else ''
        if off and s['nflank_socket_contacts']:
            s['nflank_socket_contacts_fullnum'] = ','.join(
                f"{x[0]}{int(x[1:]) + off}" for x in s['nflank_socket_contacts'].split(','))
        else:
            s['nflank_socket_contacts_fullnum'] = s['nflank_socket_contacts']
        # motif-window contacts on socket, full numbering
        mc = tag_contacts_with_socket(at, c0, c1)
        s['motif_socket_contacts_fullnum'] = ','.join(f"{x[0]}{int(x[1:]) + off}" for x in mc.split(',')) if mc else ''
        # tag position 20 equivalent for P1 WT20 is the terminal E; keep b20 only for  tags >= 20 as day2
    return ss


def analyse_apo(job, spec):
    d = os.path.join(DAY3, job)
    off = spec['sock_off']
    out = []
    for k in range(5):
        at = d1.parse_cif(glob.glob(os.path.join(d, f'*_model_{k}.cif'))[0])
        sc = json.load(open(glob.glob(os.path.join(d, f'*_summary_confidences_{k}.json'))[0]))
        seqA = d1.chain_seq(at, 'A')
        cc = d1.ca_class(at, None)
        ions = [a for a in at if a['comp'] == 'CA' and a['el'] == 'CA']
        near = []
        for a in at:
            if a['comp'] in d1.AA3 and a['el'] != 'H':
                dd = float(np.linalg.norm(a['xyz'] - ions[0]['xyz']))
                if dd < 4.0:
                    near.append((dd, int(a['seq']), a['comp'], a['atom']))
        near.sort()
        s = dict(job=job, sample=k, ranking_score=sc['ranking_score'], ptm=sc.get('ptm'),
                 socket_len=len(seqA), ca_plddt=cc['ca_plddt'], ca_ligA=cc['ligA'],
                 ca_ligA_fullnum=lig_fullnum(cc['ligA'], off), n_lig=len([x for x in cc['ligA'].split(';') if x]),
                 atoms_within_4A=';'.join(f"{d1.ONE[c]}{s_ + off}:{atm}:{dd:.2f}" for dd, s_, c, atm in near),
                 socket_plddt=float(np.mean([d1.res_plddt(at, 'A', r) for r in range(1, len(seqA) + 1)])),
                 nterm_plddt=float(np.mean([d1.res_plddt(at, 'A', r) for r in range(1, 11)])) if not off else None,
                 has_clash_flag=sc.get('has_clash'))
        # N-terminal strand placement: distance of W6 (full) or equivalent to the C-terminal edge
        out.append(s)
    return out


def write_tsv(path, rows, cols=None):
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows:
            w.writerow(['' if r.get(c) is None else (f"{r[c]:.3f}" if isinstance(r.get(c), float) else r.get(c)) for c in cols])


def fmt(x, n=2):
    return d1.r2(x, n)


def summarise(job, samples, role, group):
    row = d2.summarise(job, samples, role)
    s0 = samples[0]
    row['group'] = group
    row['socket_len'] = s0['socket_len']
    row['socket_offset'] = s0['socket_offset']
    for key in ('ipae_nflank', 'ipae_cflank', 'hb_nflank', 'hb_motif', 'hb_cflank'):
        if all(s.get(key) is None for s in samples):
            continue
        mu, sd = d1.ms([s.get(key) for s in samples])
        row[key + '_mean'] = fmt(mu)
        row[key + '_0to4'] = ','.join(fmt(s.get(key)) for s in samples)
    row['hb_pairs_fullnum_0to4'] = ' | '.join(s['hb_pairs_fullnum'] or '-' for s in samples)
    row['ca_ligA_fullnum_0to4'] = ' | '.join(s['ca_ligA_fullnum'] or '-' for s in samples)
    row['nflank'] = s0['nflank']
    row['cflank'] = s0['cflank']
    row['motif_socket_contacts_fullnum_0to4'] = ' | '.join(s['motif_socket_contacts_fullnum'] or '-' for s in samples)
    row['nflank_socket_contacts_fullnum_0to4'] = ' | '.join(s['nflank_socket_contacts_fullnum'] or '-' for s in samples)
    row['pos5_sidechain_contacts_0to4'] = ' | '.join(s.get('pos5_sidechain_contacts') or '-' for s in samples)
    row['iptm_best_sample'] = fmt(max(s['iptm_socket_tag'] for s in samples))
    return row


def main():
    os.makedirs(OUT, exist_ok=True)
    write_tsv(os.path.join(OUT, 'af3_day3_duplicate_check.tsv'), compare_dup())
    write_tsv(os.path.join(OUT, 'af3_day3_input_verification.tsv'), verify_inputs())
    per_sample, rows, apo = [], [], []
    for job, spec in JOBS.items():
        if spec['group'] == 'apo':
            apo += analyse_apo(job, spec)
            continue
        ss = analyse_complex(DAY3, job, spec, 'day3')
        per_sample += ss
        rows.append(summarise(job, ss, spec['role'], spec['group']))
    for root, job, fam, variant, off, role in REFS:
        (c0, c1), p5, p7, tail = d2.FAM[fam]
        spec = dict(core=(c0, c1), p5=p5, p7=p7, sock_off=off, variant=variant)
        ss = analyse_complex(root, job, spec, 'day2' if root == DAY2 else 'day1')
        per_sample += ss
        rows.append(summarise(job, ss, role, 'reference'))
    write_tsv(os.path.join(OUT, 'af3_day3_per_job.tsv'), rows)
    pcols = ['job', 'day', 'group', 'sample', 'seed', 'family', 'variant', 'socket_len', 'seqB', 'ranking_score',
             'iptm_socket_tag', 'iptm_summary', 'cls', 'parent_cls', 'ca_plddt', 'ligA', 'ca_ligA_fullnum', 'ligB',
             'pos5_res', 'pos5_O_ca', 'pos7_res', 'pos7_OE_ca', 'pos5_sidechain_contacts', 'pos5_sidechain_N_ca',
             'pos5_phi', 'pos5_psi', 'pos6_phi', 'pos6_psi',
             'n_hb', 'n_hb_35', 'hb_pairs', 'hb_pairs_fullnum', 'hb_nflank', 'hb_motif', 'hb_cflank',
             'ipae_whole', 'core_label', 'ipae_core', 'parent_core', 'ipae_parent_core', 'plddt_parent_core',
             'nflank', 'ipae_nflank', 'cflank', 'ipae_cflank', 'ipae_rev_core', 'tag_plddt', 'socket_plddt',
             'motif_socket_contacts_fullnum', 'nflank_socket_contacts_fullnum',
             'clash_pairs_lt2', 'min_interchain_dist', 'clash_pairs', 'disulfide_sg', 'has_clash_flag']
    with open(os.path.join(OUT, 'af3_day3_per_sample.tsv'), 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(pcols)
        for s in per_sample:
            out = []
            for c in pcols:
                v = s.get(c)
                if isinstance(v, float):
                    v = f"{v:.3f}" if ('ipae' in c or c == 'ranking_score') else f"{v:.2f}"
                out.append('' if v is None else v)
            w.writerow(out)
    write_tsv(os.path.join(OUT, 'af3_day3_apo_sockets.tsv'), apo)
    write_tsv(os.path.join(OUT, 'af3_day3_edge_pairing.tsv'), edge_pairing())
    print(f"{len(rows)} complex jobs, {len(per_sample)} samples, {len(apo)} apo samples -> {OUT}")


def edge_pairing():
    """Intra-socket backbone H-bonds (N...O <= 3.3 A, |i-j| >= 3) touching residues 184-192
    (full-construct numbering), plus inter-chain backbone H-bonds. Checks the Day-4 claim that
    the P1 edge 184-191 is paired with the internal strand 56-62."""
    jobs = [(DAY3, j, JOBS[j]['sock_off']) for j in ('c170_p1_apo_jr_pca', 'c170_p1_apo_ntrim_pca', 'c170_p1_w31a_wt20_pca')]
    jobs += [(DAY1, 'c170_xm2_p1sock_p3tag_pca', 0), (DAY2, 'c170_nat_p1_wt20_pca', 0), (DAY1, 'c170_xs1_p1sock_p2tag_pca', 0),
             (DAY1, 'c170_nat_p2_wt20_pca', 0), (DAY2, 'c170_p2_drfe_wp190973958_pca', 0), (DAY1, 'c170_xs2_p2sock_p1tag_pca', 0),
             (DAY1, 'c170_nat_p3_wt25_pca', 0)]
    rows = []
    for root, job, off in jobs:
        for k in range(5):
            at = d1.parse_cif(glob.glob(os.path.join(root, job, f'*_model_{k}.cif'))[0])
            N = [a for a in at if a['chain'] == 'A' and a['atom'] == 'N' and a['comp'] in d1.AA3]
            O = [a for a in at if a['chain'] == 'A' and a['atom'] == 'O' and a['comp'] in d1.AA3]
            pairs = set()
            for n in N:
                for o in O:
                    i, j = int(n['seq']), int(o['seq'])
                    if abs(i - j) < 3:
                        continue
                    if float(np.linalg.norm(n['xyz'] - o['xyz'])) <= d1.HB_CUT:
                        a, b = sorted((i + off, j + off))
                        if 184 <= a <= 192 or 184 <= b <= 192:
                            pairs.add((a, b))
            inter = ''
            if d1.chain_seq(at, 'B'):
                inter = fullnum(d1.hbonds(at, d1.HB_CUT), off)
            rows.append(dict(job=job, sample=k, intra_socket_backbone_hb_touching_184_192_fullnum=';'.join(f'{a}-{b}' for a, b in sorted(pairs)),
                             interchain_backbone_hb_fullnum=inter))
    return rows


if __name__ == '__main__':
    main()
