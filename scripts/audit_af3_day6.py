#!/usr/bin/env python3
"""Day-6 AlphaFold Server audit for Conjecture #170: the 30-job batch in
protocol/alphafold_server/day6_batch30.json (design and pre-stated readings in
protocol/alphafold_server/day6_batch30_design.md, motif windows in day6_batch30_jobs.tsv).

Reuses scripts/audit_af3_cross_day.py -> audit_af3_day3.py -> audit_af3_day2.py ->
audit_af3_day1_5samples_pae.py, so definitions and thresholds are unchanged:
  * Ca ligands: protein O/N/S < 3.2 A from the Ca ion; bridge classes as Day 1, at the tag's own register.
  * Inter-chain backbone H-bonds: N...O <= 3.3 A.
  * ipAE(S) = 0.5*(mean PAE[A,S] + mean PAE[S,A]); core = the 7-residue motif window from the TSV.
  * Clashes: inter-chain heavy-atom pairs < 2.0 A.
  * Registered contact_probs scores use the fixed per-socket reference pairs written by the cross-day audit.
  * Register in the P2 frame uses the cross-day socket superposition maps.
  * Tag MSA depth / motif coverage as in the cross-day audit.
Multi-ion jobs (full P1 socket, 3 Ca): the bridge class and pos-5/pos-7 distances are computed for the
ion at the socket site (ligands at construct 28/31/186) or, if no ion is there, for the ion at the
alternative site (45/47/168); every ion is also classified by site. With 1 Ca on the full socket the
single ion goes to a dockerin loop, so the bridge class is reported as NO_SOCKET_CA.
Full P1 socket numbering: construct residue c = WP c+25; residues 1-201 are identical to the 26-226 construct.

Pre-stated docking rule (design): docks = mean core ipAE <= 6 A, motif RMSD to the docked reference <= 3 A,
and FULL or HALF bridge in >= 3/5 samples; fails = core ipAE >= 13 A and no FULL bridge; otherwise partial.

Usage: python scripts/audit_af3_day6.py [DATA_ROOT] [REPO_DIR]
"""
import csv, glob, json, os, re, sys, collections
import numpy as np
import gemmi

DATA = sys.argv[1] if len(sys.argv) > 1 else '/workspace/conjecture170'
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, 'audit', 'af3_server_day6')
os.makedirs(OUT, exist_ok=True)
_argv = sys.argv
sys.argv = [sys.argv[0], DATA, REPO]
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import audit_af3_cross_day as xd  # noqa: E402
sys.argv = _argv
d3 = xd.d3
d2 = d3.d2
d1 = d3.d1

DAY6 = os.path.join(DATA, 'day6')
ROOTS = dict(xd.ROOTS)
HB = d1.HB_CUT

TSV = list(csv.DictReader(open(os.path.join(REPO, 'protocol/alphafold_server/day6_batch30_jobs.tsv')), delimiter='\t'))
DESIGN = {j['name'].lower(): j for j in json.load(open(os.path.join(REPO, 'protocol/alphafold_server/day6_batch30.json')))}


def sock_type(block_or_src):
    s = block_or_src
    if 'P1' in s:
        return 'P1'
    if 'P2' in s:
        return 'P2'
    return 'P3'


JOBS = {}
for r in TSV:
    job = r['name'].lower()
    st = 'P1' if r['block'][0] in 'ABF' else 'P2' if r['block'][0] in 'CD' else 'P3' if r['block'][0] == 'E' else ('P3' if '_p3_' in r['name'].lower() else 'P2')
    win = r['motif_window_tag_1based']
    if win:
        c0, c1 = map(int, win.split('-'))
    elif 'REV' in r['name']:
        c0, c1 = 1, 7  # reversed parent window B1-7
    else:
        c0 = c1 = None
    JOBS[job] = dict(order=int(r['order']), block=r['block'], socket_type=st, tag=r['tag_sequence'],
                     core=(c0, c1) if c0 else None, p5=int(r['pos5_tag_index']) if r['pos5_tag_index'] else (5 if c0 else None),
                     p7=int(r['pos7_tag_index']) if r['pos7_tag_index'] else (7 if c0 else None),
                     ca=int(r['ca_count']), role=r['change'], replicate_of=r['replicate_of'],
                     full_socket=int(r['socket_len']) == 263, reversed='REV' in r['name'],
                     seeds=r['modelSeeds'])

# earlier reference jobs recomputed with the same code
REFS = [
    ('day1', 'c170_xm2_p1sock_p3tag_pca', 'P1', (7, 13), 'ref: XM2, P3 tag on P1 26-226 +Ca'),
    ('day1', 'c170_xm2_p1sock_p3tag_mca', 'P1', (7, 13), 'ref: XM2 no Ca'),
    ('day2', 'c170_nat_p1_wt20_pca', 'P1', (14, 20), 'ref: native P1 WT20 on P1 26-226 +Ca'),
    ('day1', 'c170_p1_rev_pca', 'P1', (1, 7), 'ref: P1 reversed tag'),
    ('day5', 'c170_p1jr_drfetag_pca', 'P1', (11, 17), 'ref: DRFE on P1 26-226'),
    ('day5', 'c170_xm2_p3tag_cutfe_pca', 'P1', (7, 13), 'ref: XM2 cut after FE on P1 26-226'),
    ('day1', 'c170_nat_p2_wt20_pca', 'P2', (11, 17), 'ref: native P2 DAFE +Ca'),
    ('day3', 'c170_p2_dafe_a15g_pca', 'P2', (11, 17), 'ref: DAFE A15G'),
    ('day3', 'c170_p2_dafe_a15r_pca', 'P2', (11, 17), 'ref: DAFE A15R'),
    ('day3', 'c170_p2_drfe_r15a_pca', 'P2', (11, 17), 'ref: DRFE R15A'),
    ('day2', 'c170_p2_drfe_wp190973958_pca', 'P2', (11, 17), 'ref: DRFE +Ca'),
    ('day1', 'c170_p2_scr3_pca', 'P2', (11, 17), 'ref: P2 scramble 3'),
    ('day1', 'c170_nat_p3_wt25_pca', 'P3', (7, 13), 'ref: native P3 +Ca'),
    ('day2', 'c170_p3_w20a_pca', 'P3', (7, 13), 'ref: P3 W20A'),
    ('day2', 'c170_p3_if2aa_pca', 'P3', (7, 13), 'ref: P3 IF2AA'),
]
for day, job, st, core, role in REFS:
    JOBS[job] = dict(order=0, block='ref_' + day, socket_type=st, tag=None, core=core, p5=core[0] + 4, p7=core[0] + 6,
                     ca=None, role=role, replicate_of='', full_socket=False, reversed=job in xd.NO_REGISTER,
                     seeds='', root=ROOTS[day], day=day)
for job in list(JOBS):
    if 'root' not in JOBS[job]:
        JOBS[job]['root'] = DAY6
        JOBS[job]['day'] = 'day6'


def jdir(job):
    return os.path.join(JOBS[job]['root'], job)


def write_tsv(path, rows, cols=None):
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows:
            out = []
            for c in cols:
                v = r.get(c)
                if isinstance(v, (float, np.floating)):
                    v = f"{v:.3f}" if 'ipae' in c or c == 'ranking_score' else f"{v:.2f}"
                out.append('' if v is None else v)
            w.writerow(out)


def fmt(x, n=2):
    return '' if x is None or x == '' else (f"{x:.{n}f}" if isinstance(x, (float, np.floating)) else str(x))


# ------------------------------------------------------------------ verification
def verify():
    rows = []
    for job, s in JOBS.items():
        if s['day'] != 'day6':
            continue
        d = jdir(job)
        jr = json.load(open(glob.glob(os.path.join(d, '*job_request.json'))[0]))
        jr = jr[0] if isinstance(jr, list) else jr
        dj = DESIGN[job]
        req = d2.norm(jr['sequences'])
        prots = [x[1] for x in req if x[0] == 'P']
        nca_req = sum(x[2] for x in req if x[0] == 'ion')
        ok = []
        for k in range(5):
            at = d1.parse_cif(xd.cif(d, k))
            nca = sum(1 for a in at if a['comp'] == 'CA' and a['el'] == 'CA')
            good = d1.chain_seq(at, 'A') == prots[0] and nca == nca_req
            good = good and (d1.chain_seq(at, 'B') == prots[1] if len(prots) > 1 else d1.chain_seq(at, 'B') == '')
            ok.append(good)
        tag = prots[1] if len(prots) > 1 else ''
        win_ok = ''
        if s['core'] and tag and not s['reversed']:
            c0, c1 = s['core']
            win_ok = bool(xd.RELAXED.fullmatch(tag[c0 - 1:c1])) and s['p5'] == c0 + 4 and s['p7'] == c0 + 6
        seeds_ok = (not dj.get('modelSeeds')) or dj['modelSeeds'] == jr.get('modelSeeds')
        rows.append(dict(order=s['order'], job=job, block=s['block'], request_name=jr['name'],
                         sequences_and_ions_match_design=d2.norm(dj['sequences']) == req,
                         seeds_match_design=seeds_ok, returned_seed=','.join(jr.get('modelSeeds') or []),
                         socket_len=len(prots[0]), tag_seq=tag, ca_count=nca_req,
                         tsv_tag_matches=(tag == s['tag']), motif_window=f"{s['core'][0]}-{s['core'][1]}" if s['core'] else '',
                         motif_window_matches_relaxed_pattern=win_ok,
                         n_models=len(glob.glob(os.path.join(d, '*_model_*.cif'))), models_match_request=f"{sum(ok)}/5"))
    return rows


# ------------------------------------------------------------------ ions
SITE = {'P1': dict(socket={28, 31, 186}, alt={45, 47, 168}),
        'P2': dict(socket={30, 33, 184}, alt=set()),
        'P3': dict(socket={2, 5, 161}, alt=set())}


def ion_table(at, stype, full_socket):
    ions = [a for a in at if a['comp'] == 'CA' and a['el'] == 'CA']
    out = []
    for ion in ions:
        ligA, ligB = [], []
        for a in at:
            if a['comp'] not in d1.AA3 or a['el'] not in ('O', 'N', 'S'):
                continue
            dd = float(np.linalg.norm(a['xyz'] - ion['xyz']))
            if dd < d1.CA_CUT:
                (ligA if a['chain'] == 'A' else ligB).append((int(a['seq']), a['comp'], a['atom'], dd))
        ligA.sort(key=lambda t: t[3]); ligB.sort(key=lambda t: t[3])
        res = {t[0] for t in ligA}
        if res & SITE[stype]['socket']:
            site = 'socket_site'
        elif SITE[stype]['alt'] and res & SITE[stype]['alt']:
            site = 'alternative_site'
        elif full_socket and res & set(range(202, 214)):
            site = 'dockerin_loop1_WP227-238'
        elif full_socket and res & set(range(234, 246)):
            site = 'dockerin_loop2_WP259-270'
        elif res & set(range(44, 47)) and stype == 'P1':
            site = 'near_alternative_D44_T46'
        else:
            site = 'other'
        f = lambda L: ';'.join(f"{s}:{d1.ONE.get(c, c)}:{a}:{dd:.2f}" for s, c, a, dd in L)
        out.append(dict(ion=f"{ion['chain']}", site=site, plddt=ion['b'], ligA=f(ligA), ligB=f(ligB),
                        ligB_raw=ligB, xyz=ion['xyz']))
    return out


def bridge_for_ion(ion, p5, p7):
    if ion is None:
        return 'NO_SOCKET_CA', None, None
    ligA = ion['ligA']; ligB = ion['ligB_raw']
    d5 = None; d7 = None
    if not ligA and not ligB:
        return 'NO_LIGAND', d5, d7
    if ligA and not ligB:
        cls = 'A_ONLY'
    elif ligB and not ligA:
        cls = 'B_ONLY'
    else:
        has_o = any(s == p5 and a == 'O' for s, c, a, dd in ligB)
        has_e = any(s == p7 and c == 'GLU' and a in ('OE1', 'OE2') for s, c, a, dd in ligB)
        cls = 'FULL_BRIDGE' if has_o and has_e else 'HALF_BRIDGE' if (has_o or has_e) else 'NON_CANONICAL'
    return cls, d5, d7


def dist_to(at, ion, ch, seq, names):
    xs = [a for a in at if a['chain'] == ch and a['seq'] == str(seq) and a['atom'] in names]
    if ion is None or not xs:
        return None
    return min(float(np.linalg.norm(a['xyz'] - ion['xyz'])) for a in xs)


def sg(at, i, j):
    a = d2.atom(at, 'A', i, {'SG'}); b = d2.atom(at, 'A', j, {'SG'})
    if a and b:
        return float(np.linalg.norm(a[0]['xyz'] - b[0]['xyz']))
    return None


# ------------------------------------------------------------------ geometry / register
def residues(st, ch):
    return xd.residues(st, ch)


REFS_GEO = {'P1': ('day1', 'c170_xm2_p1sock_p3tag_pca'), 'P2': ('day2', 'c170_p2_drfe_wp190973958_pca'),
            'P3': ('day1', 'c170_nat_p3_wt25_pca')}
GEOREF = {}
for st_, (day, job) in REFS_GEO.items():
    st = gemmi.read_structure(xd.cif(os.path.join(ROOTS[day], job), 0))
    GEOREF[st_] = (dict((n, x) for n, _, x in residues(st, 'A')), dict((n, x) for n, _, x in residues(st, 'B')))

MAPS = {}
for r in csv.DictReader(open(os.path.join(REPO, 'audit/af3_cross_day/register_socket_superposition_maps.tsv')), delimiter='\t'):
    if r['target'] == 'P2':
        MAPS[r['mobile']] = {int(a): int(b) for a, b in (p.split(':') for p in r['mapping'].split(';'))}
MAPS['P2'] = None


def geometry(job, k, core):
    s = JOBS[job]; stype = s['socket_type']
    st = gemmi.read_structure(xd.cif(jdir(job), k))
    A = dict((n, x) for n, _, x in residues(st, 'A'))
    refA, refB = GEOREF[stype]
    common = sorted(n for n in A if n in refA and n <= 201 if stype == 'P1') if stype == 'P1' else sorted(n for n in A if n in refA)
    P = np.array([A[n] for n in common]); Q = np.array([refA[n] for n in common])
    R, pc, qc = xd.kabsch(P, Q)
    srms = float(np.sqrt((((P - pc) @ R.T + qc - Q) ** 2).sum(1).mean()))
    row = dict(socket_ca_rmsd_to_ref=srms, n_socket_ca_fit=len(common))
    if core and 'B' in [c.name for c in st[0]]:
        B = dict((n, x) for n, _, x in residues(st, 'B'))
        c0 = core[0]
        M = np.array([B[c0 + i] for i in range(7)]) @ R.T + (qc - pc @ R.T)
        # reference motif
        rc0 = {'P1': 7, 'P2': 11, 'P3': 7}[stype]
        Qm = np.array([refB[rc0 + i] for i in range(7)])
        row['motif_ca_rmsd_to_ref'] = float(np.sqrt(((M - Qm) ** 2).sum(1).mean()))
        row['motif_ca_rmsd_to_ref_reversed'] = float(np.sqrt(((M - Qm[::-1]) ** 2).sum(1).mean()))
        row['motif_centroid_shift_to_ref'] = float(np.linalg.norm(M.mean(0) - Qm.mean(0)))
    # dockerin placement for full socket: distance of dockerin to socket Ca site Q28
    return row


def hb_register(at, core, stype, reversed_tag=False):
    hb = d1.hbonds(at, HB)
    out = []
    for c1, i, c2, j, dd in hb:
        a, b = (i, j) if c1 == 'A' else (j, i)
        ap2 = a if MAPS[stype] is None else MAPS[stype].get(a)
        if core:
            m = b - core[0] + 1
        else:
            m = f'B{b}'
        side = 'A' if c1 == 'A' else 'B'
        out.append((m if isinstance(m, str) else m, f"{side}{ap2 if ap2 is not None else 'u' + str(a)}"))
    out.sort(key=lambda t: (str(t[0]).zfill(4) if isinstance(t[0], int) else 'z' + str(t[0]), t[1]))
    return ' '.join(f"m{m}:{p}" for m, p in out), hb


# ------------------------------------------------------------------ contact probs
PAIRDEF = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(os.path.join(REPO, 'audit/af3_cross_day/contact_registered_pair_definitions.tsv')), delimiter='\t'):
    PAIRDEF[r['socket_type']][r['pair_set']].append((int(r['motif_pos']), int(r['socket_res_refnum'])))


def contact_scores(job, core):
    s = JOBS[job]; stype = s['socket_type']
    d = jdir(job)
    fd = xd.full_data(d, 0)
    cp = np.array(fd['contact_probs'], dtype=float)
    same = all(np.array_equal(cp, np.array(xd.full_data(d, k)['contact_probs'])) for k in range(1, 5))
    ti = xd.token_index(fd)
    tag = d1.chain_seq(d1.parse_cif(xd.cif(d, 0)), 'B')
    L = len(tag)
    c0 = core[0]
    sA = sorted(r for (c, r) in ti if c == 'A')
    res = dict(contact_probs_identical_across_samples=same)
    for kind in ('hb', 'contact'):
        pairs = PAIRDEF[stype][kind]
        vals, bg = [], []
        for m, a in pairs:
            t = c0 + m - 1
            if 1 <= t <= L and ('A', a) in ti and ('B', t) in ti:
                vals.append(cp[ti[('B', t)], ti[('A', a)]])
                others = [x for x in sA if abs(x - a) > 2]
                bg.append(float(np.mean([cp[ti[('B', t)], ti[('A', x)]] for x in others])))
            else:
                vals.append(np.nan)
        res[f'{kind}_registered_cp'] = float(np.nanmean(vals)) if vals else None
        res[f'{kind}_registered_bg'] = float(np.mean(bg)) if bg else None
        res[f'{kind}_registered_pairs'] = ';'.join(f"m{m}-A{a}:{v:.2f}" for (m, a), v in zip(pairs, vals))
    mres = [c0 + m - 1 for m in range(1, 8) if 1 <= c0 + m - 1 <= L]
    res['motif_max_cp_mean'] = float(np.mean([max(cp[ti[('B', t)], ti[('A', x)]] for x in sA) for t in mres]))
    # where does each motif residue have its highest contact probability on the socket
    res['motif_argmax_socket_res'] = ','.join(str(max(sA, key=lambda x: cp[ti[('B', t)], ti[('A', x)]])) for t in mres)
    return res


# ------------------------------------------------------------------ main per-sample
def analyse():
    per_sample, ions_rows = [], []
    for job, s in JOBS.items():
        d = jdir(job)
        core = s['core']
        for k in range(5):
            at = d1.parse_cif(xd.cif(d, k))
            fd = xd.full_data(d, k)
            sc = xd.summary(d, k)
            seqA, seqB = d1.chain_seq(at, 'A'), d1.chain_seq(at, 'B')
            jr = json.load(open(glob.glob(os.path.join(d, '*job_request.json'))[0]))
            jr = jr[0] if isinstance(jr, list) else jr
            row = dict(job=job, day=s['day'], block=s['block'], order=s['order'], sample=k,
                       seed=','.join(jr.get('modelSeeds') or []), socket_type=s['socket_type'],
                       socket_len=len(seqA), tag_seq=seqB, ranking_score=sc['ranking_score'],
                       has_clash_flag=sc.get('has_clash'))
            ions = ion_table(at, s['socket_type'], s['full_socket'])
            for n, io in enumerate(ions):
                ions_rows.append(dict(job=job, day=s['day'], block=s['block'], sample=k, ion_index=n, ion_chain=io['ion'],
                                      site=io['site'], ca_plddt=io['plddt'], ligands_socket=io['ligA'], ligands_tag=io['ligB']))
            row['n_ca'] = len(ions)
            row['ca_sites'] = ','.join(io['site'] for io in ions)
            sock_ion = next((io for io in ions if io['site'] == 'socket_site'), None)
            alt_ion = next((io for io in ions if io['site'] == 'alternative_site'), None)
            use = sock_ion or alt_ion
            row['bridge_ion'] = 'socket_site' if sock_ion else 'alternative_site' if alt_ion else 'none'
            row['socket_site_ca_plddt'] = sock_ion['plddt'] if sock_ion else None
            row['socket_site_ligA'] = sock_ion['ligA'] if sock_ion else ''
            row['socket_site_ligB'] = sock_ion['ligB'] if sock_ion else ''
            # disulfides
            row['ss_C1_C31'] = sg(at, 1, 31) if s['socket_type'] == 'P1' else sg(at, 1, 33) if s['socket_type'] == 'P2' else None
            if s['full_socket']:
                row['ss_C200_C259'] = sg(at, 200, 259)
                row['ss_C235_C248'] = sg(at, 235, 248)
                row['dockerin_plddt'] = float(np.mean([d1.res_plddt(at, 'A', r) for r in range(202, 264)]))
            row['socket_plddt_1_201'] = float(np.mean([d1.res_plddt(at, 'A', r) for r in range(1, min(201, len(seqA)) + 1)]))
            if seqB:
                row['iptm'] = sc['chain_pair_iptm'][0][1]
                pae = np.array(fd['pae'], dtype=float)
                tc = np.array(fd['token_chain_ids']); tr = np.array(fd['token_res_ids'], dtype=int)
                idxA = np.where(tc == 'A')[0]; idxB = np.where(tc == 'B')[0]
                ip = lambda res: d1.ipae(pae, idxA, idxB[np.isin(tr[idxB], res)]) if res else None
                L = len(seqB)
                c0, c1 = core
                row['core_window'] = f"{seqB[c0-1:c1]}@{c0}-{c1}"
                row['ipae_core'] = ip(list(range(c0, c1 + 1)))
                row['ipae_whole'] = ip(list(range(1, L + 1)))
                row['ipae_nflank'] = ip(list(range(1, c0)))
                row['ipae_cflank'] = ip(list(range(c1 + 1, L + 1)))
                row['plddt_core'] = float(np.mean([d1.res_plddt(at, 'B', r) for r in range(c0, c1 + 1)]))
                row['tag_plddt'] = float(np.mean([d1.res_plddt(at, 'B', r) for r in range(1, L + 1)]))
                if c1 < L:
                    row['plddt_cflank'] = float(np.mean([d1.res_plddt(at, 'B', r) for r in range(c1 + 1, L + 1)]))
                cls, _, _ = bridge_for_ion(use, s['p5'], s['p7'])
                row['bridge_class'] = cls
                row['pos5_res'] = f"{seqB[s['p5']-1]}{s['p5']}"
                row['pos7_res'] = f"{seqB[s['p7']-1]}{s['p7']}"
                row['pos5_O_ca'] = dist_to(at, use, 'B', s['p5'], {'O'})
                row['pos7_OE_ca'] = dist_to(at, use, 'B', s['p7'], {'OE1', 'OE2'})
                # nearest ion to the pos-5 carbonyl, any ion (diagnostic for the 1-Ca jobs)
                allions = [a for a in at if a['comp'] == 'CA' and a['el'] == 'CA']
                o5 = d2.atom(at, 'B', s['p5'], {'O'})
                row['pos5_O_nearest_any_ca'] = min((float(np.linalg.norm(o5[0]['xyz'] - io['xyz'])) for io in allions), default=None) if o5 else None
                hb_txt, hb = hb_register(at, core, s['socket_type'])
                row['n_hb'] = len(hb)
                row['hb_pairs'] = ';'.join(f"{a}{i}-{b}{j}" for a, i, b, j, _ in hb)
                row['hb_register_P2frame'] = hb_txt
                def region(i):
                    return 'N' if i < c0 else 'M' if i <= c1 else 'C'
                row['hb_motif'] = sum(1 for a, i, b, j, _ in hb if region(i if a == 'B' else j) == 'M')
                row['hb_cflank'] = sum(1 for a, i, b, j, _ in hb if region(i if a == 'B' else j) == 'C')
                row['hb_nflank'] = sum(1 for a, i, b, j, _ in hb if region(i if a == 'B' else j) == 'N')
                row['motif_socket_contacts'] = d3.tag_contacts_with_socket(at, c0, c1)
                if c1 < L:
                    row['cflank_socket_contacts'] = d3.tag_contacts_with_socket(at, c1 + 1, L)
                if s['full_socket']:
                    # tag contacts with the dockerin (construct 202-263), heavy < 4.5
                    Bt = [a for a in at if a['chain'] == 'B' and a['el'] != 'H']
                    Dk = [a for a in at if a['chain'] == 'A' and int(a['seq']) >= 202 and a['el'] != 'H']
                    if Bt and Dk:
                        D = np.linalg.norm(d1.xyz(Bt)[:, None, :] - d1.xyz(Dk)[None, :, :], axis=-1)
                        row['tag_dockerin_min_dist'] = float(D.min())
                        row['tag_residues_touching_dockerin'] = ','.join(sorted({f"{seqB[int(Bt[i]['seq'])-1]}{Bt[i]['seq']}" for i in np.where(D < 4.5)[0]}, key=lambda x: int(x[1:])))
                ncl, mind, cpz = d2.interchain_clashes(at)
                row['clash_pairs_lt2'] = ncl
                row['min_interchain_dist'] = mind
                row.update(geometry(job, k, core))
            else:
                row.update(geometry(job, k, None))
            per_sample.append(row)
    return per_sample, ions_rows


def outcome(mean_core, mean_rmsd, n_bridge, n_full, reversed_tag=False):
    if reversed_tag:
        return 'control_no_motif'
    if mean_core <= 6.0 and mean_rmsd is not None and mean_rmsd <= 3.0 and n_bridge >= 3:
        return 'docks'
    if mean_core >= 13.0 and n_full == 0:
        return 'fails'
    return 'partial'


def main():
    ver = verify()
    write_tsv(os.path.join(OUT, 'af3_day6_input_verification.tsv'), ver)
    per_sample, ions_rows = analyse()
    write_tsv(os.path.join(OUT, 'af3_day6_ca_ions_per_sample.tsv'), ions_rows)
    # contact scores and MSA per job
    extra = {}
    for job, s in JOBS.items():
        d = jdir(job)
        tag = d1.chain_seq(d1.parse_cif(xd.cif(d, 0)), 'B')
        e = {}
        if tag:
            e.update(contact_scores(job, s['core']))
            ms = xd.msa_stats(d, job, tag, None if s['reversed'] else s['core'][0], s['socket_type'])
        else:
            ms = xd.msa_stats_socket_only(d)
        for kk, v in ms.items():
            e[kk] = v
        extra[job] = e
    byjob = collections.defaultdict(list)
    for r in per_sample:
        byjob[r['job']].append(r)
    per_job = []
    for job, s in JOBS.items():
        ss = byjob[job]
        row = dict(order=s['order'], job=job, day=s['day'], block=s['block'], role=s['role'], socket_type=s['socket_type'],
                   socket_len=ss[0]['socket_len'], tag_seq=ss[0]['tag_seq'], seed=ss[0]['seed'], n_ca=ss[0]['n_ca'],
                   core_window=ss[0].get('core_window', ''), replicate_of=s['replicate_of'])
        row['ca_sites_0to4'] = ' | '.join(x['ca_sites'] for x in ss)
        if ss[0]['tag_seq']:
            for key in ('iptm', 'ipae_core', 'ipae_whole', 'ipae_nflank', 'ipae_cflank', 'motif_ca_rmsd_to_ref',
                        'motif_centroid_shift_to_ref', 'socket_ca_rmsd_to_ref', 'n_hb', 'tag_plddt', 'plddt_core', 'plddt_cflank',
                        'pos5_O_ca', 'pos7_OE_ca'):
                vals = [x.get(key) for x in ss]
                if all(v is None for v in vals):
                    continue
                vv = [v for v in vals if v is not None]
                row[key + '_mean'] = float(np.mean(vv))
                row[key + '_min'] = float(np.min(vv)); row[key + '_max'] = float(np.max(vv))
                row[key + '_0to4'] = ','.join(fmt(v) for v in vals)
            cls = [x['bridge_class'] for x in ss]
            row['bridge_class_0to4'] = ','.join(cls)
            row['full_bridge'] = cls.count('FULL_BRIDGE')
            row['half_bridge'] = cls.count('HALF_BRIDGE')
            row['bridge_ion_0to4'] = ','.join(x['bridge_ion'] for x in ss)
            row['hb_register_P2frame_0to4'] = ' | '.join(x['hb_register_P2frame'] or '-' for x in ss)
            row['clash_pairs_lt2_0to4'] = ','.join(str(x['clash_pairs_lt2']) for x in ss)
            if s['full_socket']:
                row['tag_dockerin_min_dist_0to4'] = ','.join(fmt(x.get('tag_dockerin_min_dist')) for x in ss)
                row['tag_residues_touching_dockerin_0to4'] = ' | '.join(x.get('tag_residues_touching_dockerin') or '-' for x in ss)
            nfull = cls.count('FULL_BRIDGE')
            nb = nfull + cls.count('HALF_BRIDGE')
            row['outcome_prestated'] = outcome(row['ipae_core_mean'], row.get('motif_ca_rmsd_to_ref_mean'), nb, nfull, s['reversed'])
            if s['reversed']:
                row['outcome_prestated'] = 'control_no_motif'
            # pose-only variant ignoring the bridge criterion (used for 1-Ca jobs whose ion is not at the socket site)
            row['pose_ok_samples_rmsd_le3'] = sum(1 for x in ss if x.get('motif_ca_rmsd_to_ref') is not None and x['motif_ca_rmsd_to_ref'] <= 3.0)
        row['ss_C1_C31_or_C33_0to4'] = ','.join(fmt(x.get('ss_C1_C31')) for x in ss)
        if s['full_socket']:
            row['ss_C200_C259_0to4'] = ','.join(fmt(x.get('ss_C200_C259')) for x in ss)
            row['ss_C235_C248_0to4'] = ','.join(fmt(x.get('ss_C235_C248')) for x in ss)
            row['dockerin_plddt_0to4'] = ','.join(fmt(x.get('dockerin_plddt'), 1) for x in ss)
        row['socket_ca_rmsd_to_ref_0to4'] = ','.join(fmt(x.get('socket_ca_rmsd_to_ref')) for x in ss)
        for kk, v in extra[job].items():
            row[kk] = fmt(v, 3) if isinstance(v, float) else v
        per_job.append(row)
    per_job.sort(key=lambda r: (r['day'] != 'day6', r['order']))
    write_tsv(os.path.join(OUT, 'af3_day6_per_job.tsv'), per_job)
    write_tsv(os.path.join(OUT, 'af3_day6_per_sample.tsv'), per_sample)
    for r in per_job:
        print(r['order'], r['job'], r['block'], r['tag_seq'], r.get('core_window'), 'iptm', fmt(r.get('iptm_mean')),
              'core', fmt(r.get('ipae_core_mean')), r.get('ipae_core_0to4'), 'rmsd', fmt(r.get('motif_ca_rmsd_to_ref_mean')),
              r.get('motif_ca_rmsd_to_ref_0to4'), r.get('bridge_class_0to4'), 'hb', r.get('n_hb_0to4'), r.get('outcome_prestated'),
              'msa', r.get('tag_unpaired_msa_seqs'), r.get('tag_unpaired_motif_cov_mean'), r.get('tag_unpaired_seqs_covering_motif'),
              'cp', r.get('hb_registered_cp'), r.get('contact_registered_cp'))
    bad = [v for v in ver if not (v['sequences_and_ions_match_design'] and v['seeds_match_design'] and v['models_match_request'] == '5/5' and v['tsv_tag_matches'])]
    print('verification problems:', bad)
    print('window problems:', [v['job'] for v in ver if v['motif_window_matches_relaxed_pattern'] is False])


if __name__ == '__main__':
    main()


# ------------------------------------------------------------------ block tables, seed pools, figure
def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def fnum(x):
    try:
        return float(x)
    except Exception:
        return None


def block_tables():
    pj = {r['job']: r for r in read_tsv(os.path.join(OUT, 'af3_day6_per_job.tsv'))}
    ps = read_tsv(os.path.join(OUT, 'af3_day6_per_sample.tsv'))
    ions = read_tsv(os.path.join(OUT, 'af3_day6_ca_ions_per_sample.tsv'))

    def base(job):
        r = pj[job]
        return dict(order=r['order'], job=job, block=r['block'], tag_seq=r['tag_seq'], n_ca=r['n_ca'],
                    iptm_mean=r.get('iptm_mean', ''), iptm_0to4=r.get('iptm_0to4', ''),
                    ipae_core_mean=r.get('ipae_core_mean', ''), ipae_core_0to4=r.get('ipae_core_0to4', ''),
                    motif_rmsd_mean=r.get('motif_ca_rmsd_to_ref_mean', ''), motif_rmsd_0to4=r.get('motif_ca_rmsd_to_ref_0to4', ''),
                    bridge_0to4=r.get('bridge_class_0to4', ''), full_bridge=r.get('full_bridge', ''), half_bridge=r.get('half_bridge', ''),
                    n_hb_0to4=r.get('n_hb_0to4', ''), clash_pairs_lt2_0to4=r.get('clash_pairs_lt2_0to4', ''),
                    hb_registered_cp=r.get('hb_registered_cp', ''), contact_registered_cp=r.get('contact_registered_cp', ''),
                    tag_msa_unpaired=r.get('tag_unpaired_msa_seqs', ''), tag_msa_paired=r.get('tag_paired_msa_seqs', ''),
                    motif_cov_mean=r.get('tag_unpaired_motif_cov_mean', ''), seqs_covering_motif=r.get('tag_unpaired_seqs_covering_motif', ''),
                    outcome=r.get('outcome_prestated', ''), pose_ok_samples=r.get('pose_ok_samples_rmsd_le3', ''))

    order = sorted([j for j, s in JOBS.items() if s['day'] == 'day6'], key=lambda j: JOBS[j]['order'])
    # Block A/F ion placement
    rows = []
    for job in order + ['c170_xm2_p1sock_p3tag_pca', 'c170_nat_p1_wt20_pca', 'c170_p1jr_drfetag_pca', 'c170_p1_rev_pca']:
        if JOBS[job]['socket_type'] != 'P1' or (JOBS[job]['day'] == 'day6' and JOBS[job]['block'][0] not in 'AF'):
            continue
        b = base(job)
        for k in range(5):
            ii = [x for x in ions if x['job'] == job and int(x['sample']) == k]
            b[f'ions_s{k}'] = '; '.join(f"{x['site']}(pLDDT {float(x['ca_plddt']):.0f})" for x in ii)
        jj = [r for r in pj.values() if r['job'] == job][0]
        b['ss_C200_C259_0to4'] = jj.get('ss_C200_C259_0to4', '')
        b['tag_dockerin_min_dist_0to4'] = jj.get('tag_dockerin_min_dist_0to4', '')
        b['ca_sites_0to4'] = jj.get('ca_sites_0to4', '')
        rows.append(b)
    write_tsv(os.path.join(OUT, 'af3_day6_blockAF_p1full_and_ions.tsv'), rows)

    rows = []
    for job in ['c170_xm2_p1sock_p3tag_pca', 'c170_xm2_p3tag_cutfe_pca'] + [j for j in order if JOBS[j]['block'].startswith('B')]:
        b = base(job)
        r = pj[job]
        b['tag_len'] = len(r['tag_seq'])
        b['coverage_per_pos'] = r.get('tag_unpaired_coverage_per_pos', '')
        b['ipae_cflank_0to4'] = r.get('ipae_cflank_0to4', '')
        b['hb_register_P2frame_s0'] = (r.get('hb_register_P2frame_0to4', '') or '').split(' | ')[0]
        rows.append(b)
    write_tsv(os.path.join(OUT, 'af3_day6_blockB_tail_msa.tsv'), rows)

    rows = []
    for job in ['c170_nat_p2_wt20_pca', 'c170_d6_p2_nat_dafe_seed170604', 'c170_p2_drfe_r15a_pca'] + \
            [j for j in order if JOBS[j]['block'].startswith('C')] + \
            ['c170_p2_drfe_wp190973958_pca'] + [j for j in order if JOBS[j]['block'].startswith('D')]:
        b = base(job)
        t = pj[job]['tag_seq']
        b['pos1_9'] = t[:9]; b['pos10'] = t[9]; b['pos20'] = t[19]
        b['hb_register_P2frame_s0'] = (pj[job].get('hb_register_P2frame_0to4', '') or '').split(' | ')[0]
        rows.append(b)
    write_tsv(os.path.join(OUT, 'af3_day6_blockCD_p2_flanks_and_native_tags.tsv'), rows)

    rows = []
    for job in ['c170_nat_p3_wt25_pca', 'c170_p3_w20a_pca', 'c170_d6_p3_w20a_seed170603', 'c170_p3_if2aa_pca'] + \
            [j for j in order if JOBS[j]['block'].startswith('E')]:
        b = base(job)
        b['coverage_per_pos'] = pj[job].get('tag_unpaired_coverage_per_pos', '')
        rows.append(b)
    write_tsv(os.path.join(OUT, 'af3_day6_blockE_p3_w20.tsv'), rows)

    # Block G seed pools
    groups = {
        'DAFE_A15G': ['c170_p2_dafe_a15g_pca', 'c170_d6_p2_dafe_a15g_seed170601', 'c170_d6_p2_dafe_a15g_seed170602'],
        'native_DAFE': ['c170_nat_p2_wt20_pca', 'c170_d6_p2_nat_dafe_seed170604'],
        'P3_W20A': ['c170_p3_w20a_pca', 'c170_d6_p3_w20a_seed170603'],
    }
    rows = []
    for g, jobs in groups.items():
        allip, allcore = [], []
        for job in jobs:
            ss = [x for x in ps if x['job'] == job]
            ip = [float(x['iptm']) for x in ss]; co = [float(x['ipae_core']) for x in ss]
            allip += ip; allcore += co
            cls = [x['bridge_class'] for x in ss]
            rows.append(dict(group=g, job=job, seed=ss[0]['seed'], level='seed',
                             iptm_mean=np.mean(ip), iptm_min=min(ip), iptm_max=max(ip), iptm_sd=np.std(ip, ddof=1),
                             ipae_core_mean=np.mean(co), ipae_core_min=min(co), ipae_core_max=max(co), ipae_core_sd=np.std(co, ddof=1),
                             motif_rmsd_0to4=','.join(x['motif_ca_rmsd_to_ref'] for x in ss),
                             bridge_0to4=','.join(cls), full_bridge=cls.count('FULL_BRIDGE'), half_bridge=cls.count('HALF_BRIDGE'),
                             outcome=pj[job]['outcome_prestated']))
        rows.append(dict(group=g, job='pooled', seed='', level='pooled_samples',
                         iptm_mean=np.mean(allip), iptm_min=min(allip), iptm_max=max(allip), iptm_sd=np.std(allip, ddof=1),
                         ipae_core_mean=np.mean(allcore), ipae_core_min=min(allcore), ipae_core_max=max(allcore),
                         ipae_core_sd=np.std(allcore, ddof=1)))
        means_ip = [float(pj[j]['iptm_mean']) for j in jobs]; means_co = [float(pj[j]['ipae_core_mean']) for j in jobs]
        rows.append(dict(group=g, job='seed_means_range', seed='', level='between_seed',
                         iptm_mean=max(means_ip) - min(means_ip), ipae_core_mean=max(means_co) - min(means_co),
                         iptm_min=min(means_ip), iptm_max=max(means_ip), ipae_core_min=min(means_co), ipae_core_max=max(means_co)))
    write_tsv(os.path.join(OUT, 'af3_day6_blockG_seed_replicates.tsv'), rows)
    return pj, ps


def make_figure(pj, ps):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    col = {'docks': '#2a7f3f', 'partial': '#e08a1e', 'fails': '#b03a3a', 'control_no_motif': '#777777', '': '#444444'}

    def samples(job, key):
        return [fnum(x[key]) for x in ps if x['job'] == job]

    fig = plt.figure(figsize=(19, 15))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.42, wspace=0.55)

    # Panel A: all Day-6 jobs, core ipAE
    ax = fig.add_subplot(gs[0, 0])
    items = []
    groupsA = [
        ('A/F full P1 socket', ['c170_d6_p1full_xm2_3ca', 'c170_d6_p1full_xm2_1ca', 'c170_d6_p1full_wt20_3ca', 'c170_d6_p1full_wt20_1ca',
                                'c170_d6_p1full_wt20rev_3ca', 'c170_d6_p1full_drfe_3ca',
                                'c170_xm2_p1sock_p3tag_pca', 'c170_nat_p1_wt20_pca', 'c170_p1jr_drfetag_pca']),
        ('B XM2 tail / MSA on P1', ['c170_d6_p1jr_xm2_nexttofe25_pca', 'c170_d6_p1jr_xm2cutfe_ngs25_pca', 'c170_d6_p1jr_xm2_tailgs_pca',
                                    'c170_d6_p1jr_xm2_tailrev_pca', 'c170_d6_p1jr_xm2_tow20_pca', 'c170_d6_p1jr_p1wt20_p3tail_pca',
                                    'c170_xm2_p3tag_cutfe_pca']),
        ('C/D/G P2 socket', ['c170_nat_p2_wt20_pca', 'c170_d6_p2_nat_dafe_seed170604', 'c170_p2_dafe_a15g_pca',
                             'c170_d6_p2_dafe_a15g_seed170601', 'c170_d6_p2_dafe_a15g_seed170602', 'c170_p2_drfe_r15a_pca',
                             'c170_d6_p2_dafe_d10p_pca', 'c170_d6_p2_dafe_q20d_pca', 'c170_d6_p2_dafe_n9swap_pca',
                             'c170_d6_p2_drfea_d20q_pca', 'c170_d6_p2_drfea_p10d_pca', 'c170_d6_p2_drfea_n9swap_pca',
                             'c170_d6_p2_wp_190976567_pca', 'c170_d6_p2_wp_190974593_pca', 'c170_d6_p2_wp_190976833_pca']),
        ('E/G P3 socket', ['c170_nat_p3_wt25_pca', 'c170_p3_w20a_pca', 'c170_d6_p3_w20a_seed170603', 'c170_d6_p3_w20f_pca',
                           'c170_d6_p3_w20l_pca', 'c170_d6_p3_mda8020153_wt25_pca']),
    ]
    labels, ypos = [], []
    y = 0
    for gname, jobs in groupsA:
        y -= 1
        labels.append(gname); ypos.append(y)
        for job in jobs:
            y -= 1
            r = pj[job]
            vals = [v for v in samples(job, 'ipae_core') if v is not None]
            c = col.get(r['outcome_prestated'], '#444444')
            ref = r['day'] != 'day6'
            ax.plot([min(vals), max(vals)], [y, y], color=c, lw=1.2, alpha=0.7)
            ax.scatter(vals, [y] * len(vals), s=16, color=c, marker='o' if not ref else 's', zorder=3)
            ax.scatter([np.mean(vals)], [y], marker='|', s=120, color='black', zorder=4)
            nm = job.replace('c170_d6_', '').replace('c170_', 'ref: ')
            labels.append(('    ' if not ref else '    ') + nm + ('' if not ref else ''))
            ypos.append(y)
    ax.axvline(6, color='grey', ls='--', lw=0.8); ax.axvline(13, color='grey', ls=':', lw=0.8)
    ax.set_yticks(ypos); ax.set_yticklabels(labels, fontsize=7.5)
    for tick, lab in zip(ax.get_yticklabels(), labels):
        if not lab.startswith('    '):
            tick.set_fontweight('bold')
    ax.set_xlabel('core ipAE (Å), 5 samples per job; black tick = mean; dashed 6 Å, dotted 13 Å')
    ax.set_title('A. Day-6 jobs and references: core ipAE', loc='left', fontsize=11)
    ax.invert_yaxis()

    # Panel B: Block B
    ax = fig.add_subplot(gs[0, 1])
    bj = [('full XM2 (Day 1)', 'c170_xm2_p1sock_p3tag_pca'), ('XM2 cut after FE (Day 5)', 'c170_xm2_p3tag_cutfe_pca'),
          ('native N-ext, ends at FE', 'c170_d6_p1jr_xm2_nexttofe25_pca'), ('GS N-ext, ends at FE', 'c170_d6_p1jr_xm2cutfe_ngs25_pca'),
          ('GS tail', 'c170_d6_p1jr_xm2_tailgs_pca'), ('reversed tail', 'c170_d6_p1jr_xm2_tailrev_pca'),
          ('tail to W20 (*clashes 4/5)', 'c170_d6_p1jr_xm2_tow20_pca'), ('P1 WT20 + P3 tail', 'c170_d6_p1jr_p1wt20_p3tail_pca')]
    for i, (lab, job) in enumerate(bj):
        r = pj[job]
        vals = samples(job, 'ipae_core')
        rms = samples(job, 'motif_ca_rmsd_to_ref')
        c = col.get(r['outcome_prestated'], '#444444')
        ax.scatter(vals, [i] * 5, color=c, s=30)
        msa = r.get('tag_unpaired_msa_seqs', '')
        cov = r.get('tag_unpaired_seqs_covering_motif', '')
        ax.text(23.2, i, f"MSA {msa} / cov {cov}\nipTM {float(r['iptm_mean']):.2f}, RMSD {np.mean(rms):.1f}", fontsize=7.5, va='center')
    ax.set_yticks(range(len(bj))); ax.set_yticklabels([b[0] for b in bj], fontsize=9)
    ax.invert_yaxis(); ax.set_xlim(0, 31)
    ax.axvline(6, color='grey', ls='--', lw=0.8); ax.axvline(13, color='grey', ls=':', lw=0.8)
    ax.set_xlabel('core ipAE (Å); right: tag unpaired MSA sequences / sequences covering the motif')
    ax.set_title('B. Block B: XM2 tail, length, N-flank and MSA on P1 26-226', loc='left', fontsize=11)

    # Panel C: P2 pos-5 = A landscape
    ax = fig.add_subplot(gs[1, 0])
    cj = [('DAFE A (Day 1)', 'c170_nat_p2_wt20_pca'), ('DAFE A (seed 170604)', 'c170_d6_p2_nat_dafe_seed170604'),
          ('DAFE A15G (Day 3)', 'c170_p2_dafe_a15g_pca'), ('DAFE A15G (seed 170601)', 'c170_d6_p2_dafe_a15g_seed170601'),
          ('DAFE A15G (seed 170602)', 'c170_d6_p2_dafe_a15g_seed170602'), ('DRFE R15A (Day 3)', 'c170_p2_drfe_r15a_pca'),
          ('DAFE D10P', 'c170_d6_p2_dafe_d10p_pca'), ('DAFE Q20D', 'c170_d6_p2_dafe_q20d_pca'),
          ('DAFE N9 swap', 'c170_d6_p2_dafe_n9swap_pca'), ('DRFE(A) D20Q', 'c170_d6_p2_drfea_d20q_pca'),
          ('DRFE(A) P10D', 'c170_d6_p2_drfea_p10d_pca'), ('DRFE(A) N9 swap', 'c170_d6_p2_drfea_n9swap_pca')]
    for i, (lab, job) in enumerate(cj):
        r = pj[job]
        vals = samples(job, 'iptm')
        c = col.get(r['outcome_prestated'], '#444444')
        ax.scatter(vals, [i] * 5, color=c, s=30)
        ax.text(0.955, i, pj[job]['tag_seq'], fontsize=7, va='center', family='monospace')
    ax.set_yticks(range(len(cj))); ax.set_yticklabels([c[0] for c in cj], fontsize=9)
    ax.invert_yaxis(); ax.set_xlim(0.15, 1.12)
    ax.set_xlabel('ipTM, 5 samples (sequence at right)')
    ax.set_title('C. P2 socket: DAFE seed dependence and Block C flank swaps (pos-5 = A)', loc='left', fontsize=11)

    # Panel D: P3 W20 and P1 full socket
    ax = fig.add_subplot(gs[1, 1])
    dj = [('native P3 (Day 1)', 'c170_nat_p3_wt25_pca'), ('W20A (Day 2)', 'c170_p3_w20a_pca'), ('W20A (seed 170603)', 'c170_d6_p3_w20a_seed170603'),
          ('W20F', 'c170_d6_p3_w20f_pca'), ('W20L', 'c170_d6_p3_w20l_pca'), ('2nd native P3 tag MDA8020153', 'c170_d6_p3_mda8020153_wt25_pca'),
          ('XM2 on P1 26-226 (Day 1)', 'c170_xm2_p1sock_p3tag_pca'), ('XM2 on full P1, 3 Ca', 'c170_d6_p1full_xm2_3ca'),
          ('XM2 on full P1, 1 Ca', 'c170_d6_p1full_xm2_1ca'), ('WT20 on full P1, 3 Ca', 'c170_d6_p1full_wt20_3ca'),
          ('WT20 on full P1, 1 Ca', 'c170_d6_p1full_wt20_1ca'), ('DRFE on full P1, 3 Ca', 'c170_d6_p1full_drfe_3ca')]
    for i, (lab, job) in enumerate(dj):
        r = pj[job]
        vals = samples(job, 'ipae_core')
        c = col.get(r['outcome_prestated'], '#444444')
        ax.scatter(vals, [i] * 5, color=c, s=30)
        ax.text(23.2, i, f"MSA {r.get('tag_unpaired_msa_seqs', '')}\nRMSD {float(r['motif_ca_rmsd_to_ref_mean']):.1f}", fontsize=7.5, va='center')
    ax.set_yticks(range(len(dj))); ax.set_yticklabels([d[0] for d in dj], fontsize=9)
    ax.invert_yaxis(); ax.set_xlim(0, 30)
    ax.axvline(6, color='grey', ls='--', lw=0.8); ax.axvline(13, color='grey', ls=':', lw=0.8)
    ax.set_xlabel('core ipAE (Å); right: tag unpaired MSA sequences, mean motif RMSD to docked reference')
    ax.set_title('D. Block E (P3 W20) and Blocks A/F (full P1 socket with dockerin)', loc='left', fontsize=11)

    handles = [Line2D([], [], marker='o', ls='', color=col[k], label=f'{k} (pre-stated rule)') for k in ('docks', 'partial', 'fails', 'control_no_motif')]
    handles.append(Line2D([], [], marker='s', ls='', color='grey', label='reference job from Days 1-5'))
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 0.012), ncol=5, frameon=False, fontsize=9)
    fig.suptitle('Conjecture #170, Day-6 AF3 Server batch (30 jobs). All structures are AF3 predictions.', fontsize=13)
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    fig.text(0.5, 0.002, '* tail-to-W20 meets the docking rule by scores, but samples 1-4 have 66-99 inter-chain heavy-atom pairs < 2.0 A (tag W20 overlaps socket W6).', ha='center', fontsize=8.5)
    fig.savefig(os.path.join(OUT, 'af3_day6_summary.png'), dpi=130)
    print('figure saved')


if __name__ == '__main__':
    pj_, ps_ = block_tables()
    make_figure(pj_, ps_)
