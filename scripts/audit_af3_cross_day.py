#!/usr/bin/env python3
"""Cross-day AlphaFold Server audit for Conjecture #170 (Day 1 to Day 5 returns).

Builds one combined table of every returned job and three analyses:
  1. tag MSA depth / coverage vs docking outcome
  2. AF3 contact_probs: registered motif-register contact score vs off-register background
  3. beta-pairing register comparison across the three sockets

Reuses scripts/audit_af3_day3.py -> audit_af3_day2.py -> audit_af3_day1_5samples_pae.py for
structure parsing and thresholds (Ca ligands < 3.2 A, backbone H-bonds N...O <= 3.3 A,
ipAE(S) = 0.5*(mean PAE[A,S] + mean PAE[S,A])), and the per-job metrics already written by the
Day-1/2/3/5 audits. Everything structural here is an AF3 prediction.

Usage:
  python scripts/audit_af3_cross_day.py [DATA_ROOT] [REPO_DIR]
  defaults: DATA_ROOT=/workspace/conjecture170, REPO_DIR=repository root
Outputs go to audit/af3_cross_day/.
"""
import csv, glob, hashlib, json, os, re, sys, collections
import numpy as np
import gemmi

DATA = sys.argv[1] if len(sys.argv) > 1 else '/workspace/conjecture170'
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, 'audit', 'af3_cross_day')
os.makedirs(OUT, exist_ok=True)

_argv = sys.argv
sys.argv = [sys.argv[0], '/nonexistent', '/nonexistent', '/nonexistent', REPO]
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import audit_af3_day3 as d3  # noqa: E402
sys.argv = _argv
d1 = d3.d1

ROOTS = {'day1': os.path.join(DATA, 'day1_folds'), 'day2': os.path.join(DATA, 'day2'),
         'day3': os.path.join(DATA, 'day3', 'jobs'), 'day5': os.path.join(DATA, 'day5')}
HB_CUT = d1.HB_CUT  # 3.3 A


def write_tsv(path, rows, cols=None):
    if not rows:
        open(path, 'w').close(); return
    cols = cols or list(rows[0].keys())
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, '') for c in cols})


def fmt(x, n=2):
    if x is None or x == '':
        return ''
    if isinstance(x, (float, np.floating)):
        return f'{x:.{n}f}'
    return str(x)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


# ---------------------------------------------------------------- job inventory
def job_dirs():
    out = []
    for day, root in ROOTS.items():
        for d in sorted(glob.glob(os.path.join(root, '*'))):
            if os.path.isdir(d) and glob.glob(os.path.join(d, '*_model_0.cif')):
                out.append((day, os.path.basename(d), d))
    return out


def cif(d, k):
    return glob.glob(os.path.join(d, f'*_model_{k}.cif'))[0]


def full_data(d, k):
    return json.load(open(glob.glob(os.path.join(d, f'*_full_data_{k}.json'))[0]))


def summary(d, k):
    return json.load(open(glob.glob(os.path.join(d, f'*_summary_confidences_{k}.json'))[0]))


# motif window (tag numbering, 1-based) in each tag's own register; None = no motif register
# (scrambled / reversed controls). Windows follow the Day-2/3/5 audits.
RELAXED = re.compile(r'[ILMV]F.[DE].[FY]E')
NO_REGISTER = {'c170_p1_rev_pca', 'c170_p1_scr1_pca', 'c170_p1_scr2_pca', 'c170_p1_scr3_pca',
               'c170_p2_rev_pca', 'c170_p2_rev_pca_2', 'c170_p2_scr1_pca', 'c170_p2_scr2_pca',
               'c170_p2_scr3_pca', 'c170_p3_rev_pca', 'c170_p3_scr1_pca', 'c170_p3_scr2_pca',
               'c170_p3_scr3_pca', 'c170_p1_ntrim_rev_pca'}
# positional parent window used for controls that lost the motif (as in Day 2)
PARENT_POS = {'P1': 14, 'P2': 11, 'P3': 7}


def motif_start(job, tag):
    if job in NO_REGISTER:
        return None
    hits = [m.start() for m in RELAXED.finditer(tag)]
    if hits:
        return hits[-1] + 1
    # IF2AA / DE2KK keep the parent register
    if 'p1' in job or 'xm1' in job:
        return 14
    if 'p2' in job:
        return 27 if len(tag) == 36 else 11
    if 'p3' in job:
        return 7
    raise ValueError(job)


def socket_info(job, seqA):
    """Return (socket_type, offset to the reference numbering of that socket type, variant)."""
    n = len(seqA)
    if seqA.startswith('CSVAAWTGGAQN') or seqA.startswith('CSVAAATGGAQN') or job == 'c170_p1_apo_jr_pca':
        var = 'D211A' if 'd211a' in job else 'W31A' if 'w31a' in job else 'WT'
        return 'P1', 0, var
    if seqA.startswith('QNSPTAGGPPTA') or 'ntrim' in job:
        return 'P1', 10, 'NTRIM'
    if seqA.startswith('CTVERWTNSLTE'):
        return 'P2', 0, 'WT'
    if seqA.startswith('ALPTCTVERWTN'):
        return 'P2', -4, 'MAT'
    if seqA.startswith('FTGNFGLRVTID'):
        return 'P3', 0, 'WT'
    if seqA.startswith('VSLDVIGAAAFT'):
        return 'P3', -10, 'MAT'
    raise ValueError((job, seqA[:12], n))


def tag_family(job, tag, c0):
    if not tag:
        return 'apo'
    if job in NO_REGISTER:
        return 'control_scr_rev'
    if 'if2aa' in job or 'de2kk' in job:
        return 'control_mutant'
    if tag.startswith('LVPNDS') or 'xm2' in job:
        return 'P3tag'
    if 'PVQLEVGSPP' in tag:
        return 'P2_DRFE_scaffold'
    if 'MPVQLNVAP' in tag:
        return 'P2_DAFE_scaffold'
    if 'AQGSGTILDDDNR' in tag:
        return 'P1tag_WT'
    return 'P1tag_other_native'


# ---------------------------------------------------------------- MSA
def read_a3m(path):
    seqs, cur = [], None
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'):
            if cur is not None:
                seqs.append(cur)
            cur = ''
        elif cur is not None:
            cur += l.strip()
    if cur is not None:
        seqs.append(cur)
    # match columns: drop lowercase insertions
    return [''.join(c for c in s if not c.islower()) for s in seqs]


def msa_stats(d, job, tag, c0, sock_family):
    res = {}
    for kind in ('unpaired', 'paired'):
        for ch, name in (('a', 'socket'), ('b', 'tag')):
            fs = glob.glob(os.path.join(d, 'msas', f'*{kind}_msa_chains_{ch}.a3m'))
            seqs = read_a3m(fs[0]) if fs else []
            res[f'{name}_{kind}_msa_seqs'] = len(seqs)
            if name == 'tag' and seqs:
                q = seqs[0]
                assert q == tag, (job, q, tag)
                cov = [sum(1 for s in seqs if i < len(s) and s[i] not in '-.') for i in range(len(q))]
                res[f'tag_{kind}_coverage_per_pos'] = ','.join(map(str, cov))
                if c0 is not None:
                    mpos = list(range(c0 - 1, c0 + 6))
                    res[f'tag_{kind}_motif_cov_mean'] = float(np.mean([cov[i] for i in mpos]))
                    res[f'tag_{kind}_motif_cov_min'] = int(min(cov[i] for i in mpos))
                    tail = list(range(c0 + 6, len(q)))
                    nfl = list(range(0, c0 - 1))
                    res[f'tag_{kind}_tail_cov_mean'] = float(np.mean([cov[i] for i in tail])) if tail else None
                    res[f'tag_{kind}_nflank_cov_mean'] = float(np.mean([cov[i] for i in nfl])) if nfl else None
                    # sequences (excluding query) that cover the whole motif
                    res[f'tag_{kind}_seqs_covering_motif'] = sum(
                        1 for s in seqs[1:] if all(i < len(s) and s[i] not in '-.' for i in mpos))
                    res[f'tag_{kind}_seqs_covering_any_tail'] = sum(
                        1 for s in seqs[1:] if any(i < len(s) and s[i] not in '-.' for i in tail)) if tail else None
                res[f'tag_{kind}_unique_seqs'] = len(set(seqs))
                res[f'tag_{kind}_neq_median'] = None
    for ch, name in (('a', 'socket'), ('b', 'tag')):
        t = sorted(glob.glob(os.path.join(d, 'templates', f'*chains_{ch}.cif')))
        res[f'{name}_templates'] = len(t)
        res[f'{name}_template_ids'] = ','.join(
            re.search(r'^data_(\S+)', open(f).read(), re.M).group(1) for f in t)
    return res


# ---------------------------------------------------------------- metrics from earlier audits
def load_prev():
    A = os.path.join(REPO, 'audit')
    prev = collections.defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(A, 'af3_server_day1/af3_day1_5samples_pae.tsv')), delimiter='\t'):
        prev[r['job']].update(day1=r)
    for r in csv.DictReader(open(os.path.join(A, 'af3_server_day2/af3_day2_per_job.tsv')), delimiter='\t'):
        prev[r['job']].update(day2=r)
    for r in csv.DictReader(open(os.path.join(A, 'af3_server_day3/af3_day3_per_job.tsv')), delimiter='\t'):
        prev[r['job']].update(day3=r)
    for r in csv.DictReader(open(os.path.join(A, 'af3_server_day5/af3_day5_per_job.tsv')), delimiter='\t'):
        prev[r['job']].update(day5=r)
    ps = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(A, 'af3_server_day1/af3_day1_5samples_pae_per_sample.tsv')), delimiter='\t'):
        ps[r['job']].append(r)
    return prev, ps


def parent_class(at, p5, p7):
    return d3.d2.parent_class(at, p5, p7)


def ipae_window(fd, res):
    pae = np.array(fd['pae'], dtype=float)
    tc = np.array(fd['token_chain_ids']); tr = np.array(fd['token_res_ids'], dtype=int)
    idxA = np.where(tc == 'A')[0]; idxB = np.where(tc == 'B')[0]
    return d1.ipae(pae, idxA, idxB[np.isin(tr[idxB], res)])


def per_sample_metrics(d, job, c0, parent_pos):
    rows = []
    for k in range(5):
        at = d1.parse_cif(cif(d, k))
        fd = full_data(d, k)
        sc = summary(d, k)
        seqB = d1.chain_seq(at, 'B')
        r = dict(job=job, sample=k, iptm=sc['chain_pair_iptm'][0][1] if len(seqB) else None,
                 ranking_score=sc['ranking_score'])
        if seqB:
            start = c0 if c0 is not None else parent_pos
            win = list(range(start, start + 7))
            r['core_window'] = f"{seqB[start-1:start+6]}@{start}-{start+6}"
            r['ipae_core'] = ipae_window(fd, win)
            r['ipae_whole'] = ipae_window(fd, list(range(1, len(seqB) + 1)))
            r['bridge_class'] = parent_class(at, start + 4, start + 6) if c0 is not None else d1.ca_class(at, None)['cls']
            r['tag_plddt'] = float(np.mean([d1.res_plddt(at, 'B', i) for i in range(1, len(seqB) + 1)]))
            hb = d1.hbonds(at, HB_CUT)
            r['n_hb'] = len(hb)
            r['hb_pairs'] = ';'.join(f"{a}{i}-{b}{j}" for a, i, b, j, _ in hb)
        rows.append(r)
    return rows


# ---------------------------------------------------------------- structure superposition
def residues(st, ch):
    out = []
    for r in st[0][ch]:
        a = r.find_atom('CA', '*')
        if a and len(r) > 1:
            out.append((r.seqid.num, gemmi.find_tabulated_residue(r.name).one_letter_code.upper(),
                        np.array([a.pos.x, a.pos.y, a.pos.z])))
    return out


def kabsch(P, Q):
    pc = P.mean(0); qc = Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, pc, qc


def fit(A, B, pairs):
    P = np.array([A[i][2] for i, j in pairs]); Q = np.array([B[j][2] for i, j in pairs])
    R, pc, qc = kabsch(P, Q)
    return R, qc - pc @ R.T


def nw_struct(A, B, Ra, ta, d0=3.0, gap=-1.0):
    PA = np.array([x[2] for x in A]) @ Ra.T + ta; PB = np.array([x[2] for x in B])
    Sc = 1 / (1 + (np.linalg.norm(PA[:, None] - PB[None], axis=-1) / d0) ** 2)
    n, m = len(A), len(B)
    F = np.full((n + 1, m + 1), 0.0); T = np.zeros((n + 1, m + 1), int)
    F[:, 0] = gap * np.arange(n + 1); F[0, :] = gap * np.arange(m + 1)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            c = (F[i-1, j-1] + Sc[i-1, j-1], F[i-1, j] + gap, F[i, j-1] + gap)
            k = int(np.argmax(c)); F[i, j] = c[k]; T[i, j] = k
    pairs = []; i, j = n, m
    while i > 0 and j > 0:
        k = T[i, j]
        if k == 0:
            pairs.append((i-1, j-1)); i -= 1; j -= 1
        elif k == 1:
            i -= 1
        else:
            j -= 1
    return pairs[::-1]


def superpose_struct(A, B, core_cut=3.0):
    """Structure-based alignment: Needleman-Wunsch on a structure-derived similarity, iterated from a
    centroid overlay, then refit on the core (pairs within core_cut) until stable.
    Returns (pairs as residue numbers, R, t, core RMSD)."""
    PA = np.array([x[2] for x in A]); PB = np.array([x[2] for x in B])
    Ra = np.eye(3); ta = PB.mean(0) - PA.mean(0)
    prev = None
    for _ in range(30):
        pairs = nw_struct(A, B, Ra, ta)
        Ra, ta = fit(A, B, pairs)
        if pairs == prev:
            break
        prev = pairs
    for _ in range(20):
        Ra, ta = fit(A, B, pairs)
        P = np.array([A[i][2] for i, j in pairs]) @ Ra.T + ta; Q = np.array([B[j][2] for i, j in pairs])
        dd = np.linalg.norm(P - Q, axis=1)
        keep = [p for p, x in zip(pairs, dd) if x < core_cut]
        if len(keep) == len(pairs) or len(keep) < 10:
            break
        pairs = keep
    Ra, ta = fit(A, B, pairs)
    P = np.array([A[i][2] for i, j in pairs]) @ Ra.T + ta; Q = np.array([B[j][2] for i, j in pairs])
    rms = float(np.sqrt(((P - Q) ** 2).sum(1).mean()))
    return [(A[i][0], B[j][0]) for i, j in pairs], Ra, ta, rms


# ---------------------------------------------------------------- main
def main():
    jobs = job_dirs()
    prev, ps1 = load_prev()
    inv = []
    for day, job, d in jobs:
        at = d1.parse_cif(cif(d, 0))
        seqA, seqB = d1.chain_seq(at, 'A'), d1.chain_seq(at, 'B')
        nca = sum(1 for a in at if a['comp'] == 'CA' and a['el'] == 'CA')
        stype, soff, svar = socket_info(job, seqA)
        c0 = motif_start(job, seqB) if seqB else None
        inv.append(dict(day=day, job=job, dir=d, seqA=seqA, seqB=seqB, socket_len=len(seqA), tag_len=len(seqB),
                        n_ca=nca, socket_type=stype, socket_offset=soff, socket_variant=svar, motif_start=c0,
                        tag_family=tag_family(job, seqB, c0)))
    names = [x['job'] for x in inv]
    assert len(names) == len(set(names)), 'duplicate job folders'

    # duplicate DAFE A15R check (incoming archives)
    dup_rows = []
    A = os.path.join(DATA, 'day3', 'incoming_a', 'c170_p2_dafe_a15r_pca')
    B = os.path.join(DATA, 'day3', 'incoming_b', 'c170_p2_dafe_a15r_pca')
    if os.path.isdir(A) and os.path.isdir(B):
        fa = {os.path.relpath(p, A): p for p in glob.glob(A + '/**/*', recursive=True) if os.path.isfile(p)}
        fb = {os.path.relpath(p, B): p for p in glob.glob(B + '/**/*', recursive=True) if os.path.isfile(p)}
        for k in sorted(set(fa) | set(fb)):
            same = k in fa and k in fb and sha(fa[k]) == sha(fb[k])
            dup_rows.append(dict(file=k, identical=same))
        used = [x for x in inv if x['job'] == 'c170_p2_dafe_a15r_pca'][0]['dir']
        for k in sorted(fa):
            if k.endswith('.cif') and 'model' in k:
                dup_rows.append(dict(file='used_copy_vs_incoming_a:' + k,
                                     identical=sha(os.path.join(used, k)) == sha(fa[k])))
    write_tsv(os.path.join(OUT, 'duplicate_dafe_a15r_check.tsv'), dup_rows)

    # per-sample metrics
    global samples_global
    samples = {}
    for x in inv:
        if not x['seqB']:
            continue
        fam_pos = PARENT_POS[x['socket_type']] if x['tag_len'] != 36 else 27
        if x['tag_family'] == 'P1tag_WT' and x['tag_len'] == 30:
            fam_pos = 24
        x['parent_pos'] = fam_pos
        samples[x["job"]] = per_sample_metrics(x['dir'], x['job'], x['motif_start'], fam_pos)

    combined = []
    for x in inv:
        row = {k: x[k] for k in ('job', 'day', 'socket_type', 'socket_variant', 'socket_len', 'socket_offset',
                                 'tag_family', 'seqB', 'tag_len', 'n_ca', 'motif_start')}
        row['tag_seq'] = row.pop('seqB')
        if x['seqB']:
            ss = samples[x['job']]
            row['core_window'] = ss[0]['core_window']
            row['iptm_0to4'] = ','.join(fmt(s['iptm']) for s in ss)
            row['iptm_mean'] = fmt(float(np.mean([s['iptm'] for s in ss])))
            row['ipae_core_0to4'] = ','.join(fmt(s['ipae_core']) for s in ss)
            row['ipae_core_mean'] = fmt(float(np.mean([s['ipae_core'] for s in ss])))
            row['bridge_class_0to4'] = ','.join(s['bridge_class'] for s in ss)
            row['full_bridge_count'] = sum(s['bridge_class'] == 'FULL_BRIDGE' for s in ss)
            row['half_bridge_count'] = sum(s['bridge_class'] == 'HALF_BRIDGE' for s in ss)
            row['n_hb_0to4'] = ','.join(str(s['n_hb']) for s in ss)
            row['tag_plddt_mean'] = fmt(float(np.mean([s['tag_plddt'] for s in ss])), 1)
            m = float(row['ipae_core_mean'])
            if x['motif_start'] is None:
                row['outcome'] = 'control_no_motif'
            elif m <= 6.0:
                row['outcome'] = 'docked'
            elif m <= 8.0:
                row['outcome'] = 'intermediate'
            else:
                row['outcome'] = 'not_docked'
        else:
            row['outcome'] = 'apo_no_tag'
        ms = msa_stats(x['dir'], x['job'], x['seqB'], x['motif_start'], x['socket_type']) if x['seqB'] else \
            msa_stats_socket_only(x['dir'])
        for k, v in ms.items():
            row[k] = fmt(v, 1) if isinstance(v, float) else v
        combined.append(row)
    write_tsv(os.path.join(OUT, 'all_jobs_combined.tsv'), combined)
    global samples_global
    samples_global = samples
    contact_analysis(inv, combined)
    samples_global = samples
    register_analysis(inv, combined)
    msa_analysis(combined)
    return inv, samples, combined


def msa_stats_socket_only(d):
    res = {}
    for kind in ('unpaired', 'paired'):
        fs = glob.glob(os.path.join(d, 'msas', f'*{kind}_msa_chains_a.a3m'))
        res[f'socket_{kind}_msa_seqs'] = len(read_a3m(fs[0])) if fs else 0
    return res




# ---------------------------------------------------------------- analysis 2: contact_probs
# Confidently docked references per socket type (from the Day-1..Day-5 audits, before this analysis):
#   P1 socket: XM2 +Ca only.
#   P2 socket: XS2 +/-Ca, XM3 +/-Ca, DRFE +/-Ca, DRFE R15A, DRFE R15G, DAFE A15R.
#   P3 socket: native P3 +Ca, mature-socket native P3 +/-Ca.
REF_JOBS = {
    'P1': ['c170_xm2_p1sock_p3tag_pca'],
    'P2': ['c170_xs2_p2sock_p1tag_pca', 'c170_xs2_p2sock_p1tag_mca', 'c170_xm3_p2sock_p3tag_pca',
           'c170_xm3_p2sock_p3tag_mca', 'c170_p2_drfe_wp190973958_pca', 'c170_p2_drfe_wp190973958_mca',
           'c170_p2_drfe_r15a_pca', 'c170_p2_drfe_r15g_pca', 'c170_p2_dafe_a15r_pca'],
    'P3': ['c170_nat_p3_wt25_pca', 'c170_nat_p3_mat_wt25_pca', 'c170_nat_p3_mat_wt25_mca'],
}
EDGE_CONTACT_CUT = 4.5  # heavy-atom contact, same cutoff as Day-2 residue contacts


def token_index(fd):
    tc = fd['token_chain_ids']; tr = fd['token_res_ids']
    return {(c, int(r)): i for i, (c, r) in enumerate(zip(tc, tr))}


def heavy_min(at, ch1, s1, ch2, s2):
    a = [x for x in at if x['chain'] == ch1 and x['seq'] == str(s1) and x['el'] != 'H' and x['comp'] in d1.AA3]
    b = [x for x in at if x['chain'] == ch2 and x['seq'] == str(s2) and x['el'] != 'H' and x['comp'] in d1.AA3]
    if not a or not b:
        return None
    return float(np.min(np.linalg.norm(d1.xyz(a)[:, None, :] - d1.xyz(b)[None, :, :], axis=-1)))


def ref_pairs(x):
    """Motif-register pairs from geometry of one reference job, in the reference socket numbering.
    Returns dict (motif_pos, socket_res) -> dict(hb_samples, contact_samples)."""
    d = x['dir']; c0 = x['motif_start']; L = x['tag_len']
    out = collections.defaultdict(lambda: dict(hb=0, contact=0))
    for k in range(5):
        at = d1.parse_cif(cif(d, k))
        hbset = set()
        for c1, i, c2, j, _ in d1.hbonds(at, HB_CUT):
            a, b = (i, j) if c1 == 'A' else (j, i)
            hbset.add((a, b))
        sA = sorted({int(a['seq']) for a in at if a['chain'] == 'A' and a['comp'] in d1.AA3})
        for m in range(-2, 8):
            t = c0 + m - 1
            if t < 1 or t > L:
                continue
            for a in sA:
                if (a, t) in hbset:
                    out[(m, a)]['hb'] += 1
                dd = heavy_min(at, 'B', t, 'A', a)
                if dd is not None and dd < EDGE_CONTACT_CUT:
                    out[(m, a)]['contact'] += 1
    return out


def contact_analysis(inv, combined):
    byjob = {x['job']: x for x in inv}
    comb = {r['job']: r for r in combined}
    # token mapping check
    tok_rows = []
    cps_identical = True
    for x in inv:
        fd0 = full_data(x['dir'], 0)
        cp0 = np.array(fd0['contact_probs'])
        same = all(np.array_equal(cp0, np.array(full_data(x['dir'], k)['contact_probs'])) for k in range(1, 5))
        cps_identical &= same
        tc = fd0['token_chain_ids']; tr = [int(v) for v in fd0['token_res_ids']]
        order = []
        for c in tc:
            if not order or order[-1] != c:
                order.append(c)
        ok = all(tr[i] == i + 1 for i, c in enumerate(tc) if c == 'A')
        bidx = [i for i, c in enumerate(tc) if c == 'B']
        okb = all(tr[i] == n + 1 for n, i in enumerate(bidx))
        tok_rows.append(dict(job=x['job'], token_chain_order='>'.join(order), n_tokens=len(tc),
                             contact_probs_shape=f'{cp0.shape[0]}x{cp0.shape[1]}',
                             chainA_token_eq_resid_minus1=ok, chainB_tokens_sequential=okb,
                             ion_tokens=sum(1 for c in tc if c not in ('A', 'B')),
                             contact_probs_identical_across_5_samples=same))
    write_tsv(os.path.join(OUT, 'contact_probs_token_check.tsv'), tok_rows)

    # reference pair tables
    refinfo = {}
    rows = []
    for stype, refs in REF_JOBS.items():
        for rj in refs:
            x = byjob[rj]
            rp = ref_pairs(x)
            refinfo[rj] = rp
            for (m, a), v in sorted(rp.items()):
                if v['hb'] or v['contact'] >= 3:
                    rows.append(dict(socket_type=stype, ref_job=rj, motif_pos=m, socket_res_refnum=a + x['socket_offset'],
                                     hb_samples=v['hb'], contact_samples_lt4_5=v['contact']))
    write_tsv(os.path.join(OUT, 'contact_reference_pairs_geometry.tsv'), rows)

    def consensus(refs, key, min_refs_frac=0.5, min_samples=3):
        cnt = collections.Counter()
        for rj in refs:
            x = byjob[rj]
            for (m, a), v in refinfo[rj].items():
                if 1 <= m <= 7 and v[key] >= min_samples:
                    cnt[(m, a + x['socket_offset'])] += 1
        need = max(1, int(np.ceil(min_refs_frac * len(refs))))
        return sorted([p for p, c in cnt.items() if c >= need]), cnt

    defs = {}
    def_rows = []
    for stype, refs in REF_JOBS.items():
        hb_pairs, hb_cnt = consensus(refs, 'hb')
        ct_pairs, ct_cnt = consensus(refs, 'contact')
        defs[stype] = dict(hb=hb_pairs, contact=ct_pairs)
        for kind, pp, cnt in (('hb', hb_pairs, hb_cnt), ('contact', ct_pairs, ct_cnt)):
            for p in pp:
                def_rows.append(dict(socket_type=stype, pair_set=kind, motif_pos=p[0], socket_res_refnum=p[1],
                                     n_refs_with_pair=cnt[p], n_refs=len(refs)))
    # leave-one-reference-out definitions for P2 and P3
    loo = {}
    for stype in ('P2', 'P3'):
        for rj in REF_JOBS[stype]:
            others = [r for r in REF_JOBS[stype] if r != rj]
            loo[rj] = dict(hb=consensus(others, 'hb')[0], contact=consensus(others, 'contact')[0])
    write_tsv(os.path.join(OUT, 'contact_registered_pair_definitions.tsv'), def_rows)

    per_job = []
    for x in inv:
        if not x['seqB']:
            continue
        stype = x['socket_type']
        c0 = x['motif_start'] if x['motif_start'] is not None else x['parent_pos']
        fd = full_data(x['dir'], 0)
        cp = np.array(fd['contact_probs'], dtype=float)
        ti = token_index(fd)
        L = x['tag_len']
        sA = sorted(r for (c, r) in ti if c == 'A')

        def score(pairs, shift_m=0, shift_s=0, reverse=False):
            vals = []
            for m, a in pairs:
                mm = (8 - m) if reverse else m
                t = c0 + mm - 1 + shift_m
                s = a - x['socket_offset'] + shift_s
                if 1 <= t <= L and ('A', s) in ti and ('B', t) in ti:
                    vals.append(cp[ti[('B', t)], ti[('A', s)]])
                else:
                    vals.append(np.nan)
            return vals

        def bg(pairs):
            # background: for each registered motif position, mean contact prob to all socket residues
            # except the registered partner and its sequence neighbours (+-2)
            vals = []
            for m, a in pairs:
                t = c0 + m - 1
                if not (1 <= t <= L):
                    continue
                s0 = a - x['socket_offset']
                others = [s for s in sA if abs(s - s0) > 2]
                vals.append(float(np.mean([cp[ti[('B', t)], ti[('A', s)]] for s in others])))
            return float(np.mean(vals)) if vals else None

        res = dict(job=x['job'], day=x['day'], socket_type=stype, socket_variant=x['socket_variant'],
                   tag_family=x['tag_family'], outcome=comb[x['job']]['outcome'],
                   ipae_core_mean=comb[x['job']]['ipae_core_mean'], iptm_mean=comb[x['job']]['iptm_mean'],
                   motif_window_start=c0, register_defined=x['motif_start'] is not None,
                   is_reference=x['job'] in REF_JOBS[stype])
        for kind in ('hb', 'contact'):
            pairs = defs[stype][kind]
            if x['job'] in loo:
                pairs = loo[x['job']][kind]
                res[f'{kind}_pair_source'] = 'leave_one_reference_out'
            else:
                res[f'{kind}_pair_source'] = 'fixed_geometry_reference' if x['job'] in REF_JOBS[stype] else 'socket_consensus'
            v = score(pairs)
            res[f'{kind}_n_pairs'] = len(pairs)
            res[f'{kind}_registered'] = float(np.nanmean(v)) if len(v) else None
            res[f'{kind}_registered_pairs'] = ';'.join(f'm{m}-A{a}:{vv:.2f}' for (m, a), vv in zip(pairs, v))
            res[f'{kind}_background'] = bg(pairs)
            res[f'{kind}_shift_tag_plus1'] = float(np.nanmean(score(pairs, shift_m=1)))
            res[f'{kind}_shift_tag_minus1'] = float(np.nanmean(score(pairs, shift_m=-1)))
            res[f'{kind}_shift_tag_plus2'] = float(np.nanmean(score(pairs, shift_m=2)))
            res[f'{kind}_shift_tag_minus2'] = float(np.nanmean(score(pairs, shift_m=-2)))
            res[f'{kind}_reversed'] = float(np.nanmean(score(pairs, reverse=True)))
            if res[f'{kind}_background'] is not None:
                res[f'{kind}_registered_minus_bg'] = res[f'{kind}_registered'] - res[f'{kind}_background']
        # motif-to-socket maximum contact probability (register-free)
        mres = [c0 + m - 1 for m in range(1, 8) if 1 <= c0 + m - 1 <= L]
        res['motif_max_cp_mean'] = float(np.mean([max(cp[ti[('B', t)], ti[('A', s)]] for s in sA) for t in mres]))
        per_job.append(res)
    cols = list(per_job[0].keys())
    for r in per_job:
        for k in cols:
            if isinstance(r.get(k), float):
                r[k] = round(r[k], 3)
    write_tsv(os.path.join(OUT, 'contact_probs_registered_scores.tsv'), per_job, cols)
    # per-sample table: contact_probs are identical across samples (checked), geometry per sample
    ps_rows = []
    pj = {r['job']: r for r in per_job}
    for x in inv:
        if not x['seqB']:
            continue
        for k in range(5):
            s = samples_global[x['job']][k]
            ps_rows.append(dict(job=x['job'], sample=k, socket_type=x['socket_type'], outcome=comb[x['job']]['outcome'],
                                iptm=fmt(s['iptm']), ipae_core=fmt(s['ipae_core']), bridge_class=s['bridge_class'],
                                hb_registered=pj[x['job']]['hb_registered'],
                                contact_registered=pj[x['job']]['contact_registered'],
                                hb_background=pj[x['job']]['hb_background'],
                                contact_probs_same_as_sample0=True))
    write_tsv(os.path.join(OUT, 'contact_probs_per_sample.tsv'), ps_rows)
    return per_job, defs, cps_identical


# ---------------------------------------------------------------- analysis 3: register across sockets
SOCK_REF = {'P1': ('day1', 'c170_xm2_p1sock_p3tag_pca'), 'P2': ('day2', 'c170_p2_drfe_wp190973958_pca'),
            'P3': ('day1', 'c170_nat_p3_wt25_pca')}
# jobs whose motif sits in a confident docked pose (plus partially docked DAFE / XS1 / P1 cases shown separately)
REGISTER_JOBS = [
    'c170_xm2_p1sock_p3tag_pca', 'c170_xm2_p1sock_p3tag_mca',
    'c170_nat_p3_wt25_pca', 'c170_nat_p3_wt25_mca', 'c170_nat_p3_mat_wt25_pca', 'c170_nat_p3_mat_wt25_mca',
    'c170_xs2_p2sock_p1tag_pca', 'c170_xs2_p2sock_p1tag_mca', 'c170_xm3_p2sock_p3tag_pca', 'c170_xm3_p2sock_p3tag_mca',
    'c170_p2_drfe_wp190973958_pca', 'c170_p2_drfe_wp190973958_mca', 'c170_p2_drfe_r15a_pca', 'c170_p2_drfe_r15g_pca',
    'c170_p2_dafe_a15r_pca', 'c170_p2_dafe_a15g_pca', 'c170_nat_p2_wt20_pca', 'c170_nat_p2_wt20_mca',
    'c170_xs1_p1sock_p2tag_pca', 'c170_p1jr_drfetag_pca', 'c170_xm2_p3tag_cutfe_pca', 'c170_nat_p1_wt20_pca',
    'c170_p3_if2aa_pca',
]


def register_analysis(inv, combined):
    byjob = {x['job']: x for x in inv}
    comb = {r['job']: r for r in combined}
    dirs = {day: root for day, root in ROOTS.items()}
    S = {}
    for k, (day, job) in SOCK_REF.items():
        S[k] = residues(gemmi.read_structure(cif(os.path.join(dirs[day], job), 0)), 'A')
    maps = {}
    map_rows = []
    for a in ('P1', 'P3'):
        pairs, Ra, ta, rms = superpose_struct(S[a], S['P2'])
        maps[a] = dict(pairs)
        map_rows.append(dict(mobile=a, target='P2', n_core_pairs=len(pairs), core_ca_rmsd=round(rms, 2),
                             mapping=';'.join(f'{i}:{j}' for i, j in pairs)))
    maps['P2'] = {x[0]: x[0] for x in S['P2']}
    # direct P1->P3 as a check of transitivity
    pairs13, _, _, rms13 = superpose_struct(S['P1'], S['P3'])
    map_rows.append(dict(mobile='P1', target='P3', n_core_pairs=len(pairs13), core_ca_rmsd=round(rms13, 2),
                         mapping=';'.join(f'{i}:{j}' for i, j in pairs13)))
    # edge correspondence in the P2 frame, from the maps above
    edge = []
    for a, res in (('P1', [1, 2, 186, 188, 190, 192]), ('P2', [1, 2, 184, 186, 188, 190]), ('P3', [5, 6, 161, 163, 165, 167])):
        edge.append(dict(socket=a, residues=','.join(map(str, res)),
                         p2_frame=','.join(str(maps[a].get(x, 'unmapped')) for x in res)))
    write_tsv(os.path.join(OUT, 'register_edge_correspondence.tsv'), edge)
    write_tsv(os.path.join(OUT, 'register_socket_superposition_maps.tsv'), map_rows)

    # reference motif coordinates in the P2 frame
    def motif_ca(x, k):
        st = gemmi.read_structure(cif(x['dir'], k))
        B = {n: xyz for n, _, xyz in residues(st, 'B')}
        c0 = x['motif_start']
        return st, [B.get(c0 + i) for i in range(7)]

    rows = []
    for job in REGISTER_JOBS:
        x = byjob[job]
        stype = x['socket_type']
        # map this job's socket numbering -> its socket-type reference numbering -> P2 frame
        for k in range(5):
            st = gemmi.read_structure(cif(x['dir'], k))
            hb = d1.hbonds(d1.parse_cif(cif(x['dir'], k)), HB_CUT)
            pairs_txt = []
            for c1, i, c2, j, dd in hb:
                a, b = (i, j) if c1 == 'A' else (j, i)
                a_ref = a + x['socket_offset']
                a_p2 = maps[stype].get(a_ref)
                m = b - x['motif_start'] + 1
                pairs_txt.append((m, a_p2 if a_p2 is not None else f'unmapped{a_ref}', a, 'AN-BO' if c1 == 'A' else 'BN-AO', dd))
            rows.append(dict(job=job, sample=k, socket_type=stype, socket_variant=x['socket_variant'],
                             tag_family=x['tag_family'], outcome=comb[job]['outcome'],
                             ipae_core=fmt(samples_global[job][k]['ipae_core']),
                             hb_register_P2frame=' '.join(
                                 f"m{m}:{'A' if dr == 'AN-BO' else 'B'}{p}" for m, p, a, dr, dd in
                                 sorted(pairs_txt, key=lambda t: (t[0], str(t[1]))))))
            # geometry: superpose this job's socket onto its socket-type reference, then to P2 frame; compare motif
    write_tsv(os.path.join(OUT, 'register_hbonds_per_sample.tsv'), rows)

    # motif placement vs the socket-type reference docked motif, and vs P2 DRFE motif
    geo = []
    ref_motif = {}
    ref_sock = {}
    for stype, (day, job) in SOCK_REF.items():
        x = byjob[job]
        st, m = motif_ca(x, 0)
        ref_motif[stype] = np.array(m)
        ref_sock[stype] = residues(st, 'A')
    p2_to = {}
    for stype in ('P1', 'P3'):
        pairs, Ra, ta, rms = superpose_struct(S['P2'], S[stype])
        p2_to[stype] = (Ra, ta)
    for job in REGISTER_JOBS:
        x = byjob[job]
        stype = x['socket_type']
        for k in range(5):
            st, m = motif_ca(x, k)
            mob = residues(st, 'A')
            # align job socket to socket-type reference by residue number with offset
            refd = {n: xyz for n, _, xyz in ref_sock[stype]}
            common = [(n, n + x['socket_offset']) for n, _, _ in mob if n + x['socket_offset'] in refd]
            P = np.array([xyz for n, _, xyz in mob if n + x['socket_offset'] in refd])
            Q = np.array([refd[n + x['socket_offset']] for n, _, _ in mob if n + x['socket_offset'] in refd])
            R, pc, qc = kabsch(P, Q)
            srms = float(np.sqrt((((P - pc) @ R.T + qc - Q) ** 2).sum(1).mean()))
            M = np.array(m) @ R.T + (qc - pc @ R.T)
            Qm = ref_motif[stype]
            fwd = float(np.sqrt(((M - Qm) ** 2).sum(1).mean()))
            rev = float(np.sqrt(((M - Qm[::-1]) ** 2).sum(1).mean()))
            # per-position best match: for each motif position, nearest reference motif position
            Dm = np.linalg.norm(M[:, None] - Qm[None], axis=-1)
            nearest = [int(np.argmin(Dm[i])) + 1 for i in range(7)]
            geo.append(dict(job=job, sample=k, socket_type=stype, outcome=comb[job]['outcome'],
                            socket_ca_rmsd_to_ref=round(srms, 2), motif_ca_rmsd_forward=round(fwd, 2),
                            motif_ca_rmsd_reversed=round(rev, 2),
                            nearest_ref_motif_pos_for_m1_to_m7=','.join(map(str, nearest)),
                            orientation='forward' if fwd < rev else 'reversed'))
    write_tsv(os.path.join(OUT, 'register_motif_geometry_per_sample.tsv'), geo)




# ---------------------------------------------------------------- analysis 1: MSA depth vs outcome
def msa_analysis(combined):
    rows = []
    for r in combined:
        if r['outcome'] == 'apo_no_tag':
            continue
        rows.append({k: r.get(k, '') for k in (
            'job', 'day', 'socket_type', 'socket_variant', 'tag_family', 'tag_seq', 'tag_len', 'n_ca', 'motif_start',
            'outcome', 'ipae_core_mean', 'iptm_mean', 'full_bridge_count', 'half_bridge_count',
            'tag_unpaired_msa_seqs', 'tag_paired_msa_seqs', 'tag_unpaired_unique_seqs',
            'tag_unpaired_motif_cov_mean', 'tag_unpaired_motif_cov_min', 'tag_unpaired_seqs_covering_motif',
            'tag_unpaired_nflank_cov_mean', 'tag_unpaired_tail_cov_mean', 'tag_unpaired_seqs_covering_any_tail',
            'tag_paired_motif_cov_mean', 'tag_templates', 'tag_template_ids',
            'socket_unpaired_msa_seqs', 'socket_paired_msa_seqs', 'socket_templates',
            'tag_unpaired_coverage_per_pos')})
    write_tsv(os.path.join(OUT, 'msa_depth_per_job.tsv'), rows)

    # within-socket / within-tag-family comparisons (descriptive; jobs are not independent)
    groups = collections.OrderedDict()
    for r in rows:
        groups.setdefault((r['socket_type'], r['tag_family']), []).append(r)
    grows = []
    for (st, fam), rs in groups.items():
        for r in sorted(rs, key=lambda r: float(r['ipae_core_mean'])):
            grows.append(dict(socket_type=st, tag_family=fam, job=r['job'], socket_variant=r['socket_variant'],
                              n_ca=r['n_ca'], outcome=r['outcome'], ipae_core_mean=r['ipae_core_mean'],
                              tag_unpaired_msa_seqs=r['tag_unpaired_msa_seqs'],
                              tag_motif_cov_mean=r['tag_unpaired_motif_cov_mean'],
                              tag_seqs_covering_motif=r['tag_unpaired_seqs_covering_motif'],
                              tag_templates=r['tag_templates']))
    write_tsv(os.path.join(OUT, 'msa_within_socket_family.tsv'), grows)

    # descriptive association, reported without significance claims
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                rk[order[k]] = (i + j) / 2
            i = j + 1
        return rk

    def spearman(a, b):
        ra, rb = np.array(rank(a)), np.array(rank(b))
        if ra.std() == 0 or rb.std() == 0:
            return None
        return float(np.corrcoef(ra, rb)[0, 1])

    assoc = []
    subsets = {
        'all_motif_jobs': [r for r in rows if r['outcome'] in ('docked', 'intermediate', 'not_docked')],
        'motif_jobs_with_Ca': [r for r in rows if r['outcome'] in ('docked', 'intermediate', 'not_docked') and str(r['n_ca']) == '1'],
    }
    for st in ('P1', 'P2', 'P3'):
        subsets[f'{st}_socket_motif_jobs_with_Ca'] = [r for r in subsets['motif_jobs_with_Ca'] if r['socket_type'] == st]
    for name, rs in subsets.items():
        y = [float(r['ipae_core_mean']) for r in rs]
        for metric in ('tag_unpaired_msa_seqs', 'tag_unpaired_motif_cov_mean', 'tag_unpaired_seqs_covering_motif'):
            xs = [float(r[metric]) if r[metric] not in ('', None) else 0.0 for r in rs]
            assoc.append(dict(subset=name, n_jobs=len(rs), metric=metric,
                              spearman_vs_core_ipae=fmt(spearman(xs, y), 2),
                              note='descriptive only; jobs share sockets, tags and seeds'))
    # depth bins
    for name, rs in subsets.items():
        for lab, f in (('depth=1', lambda d: d == 1), ('2<=depth<=30', lambda d: 2 <= d <= 30), ('depth>30', lambda d: d > 30)):
            sel = [r for r in rs if f(int(r['tag_unpaired_msa_seqs']))]
            assoc.append(dict(subset=name, n_jobs=len(sel), metric=f'bin {lab}',
                              spearman_vs_core_ipae='',
                              note='docked %d / intermediate %d / not_docked %d' % (
                                  sum(r['outcome'] == 'docked' for r in sel), sum(r['outcome'] == 'intermediate' for r in sel),
                                  sum(r['outcome'] == 'not_docked' for r in sel))))
    write_tsv(os.path.join(OUT, 'msa_outcome_association_descriptive.tsv'), assoc)



def make_figure():
    try:
        import matplotlib
    except ImportError:
        print('matplotlib not available; figure not regenerated')
        return
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    C = list(csv.DictReader(open(os.path.join(OUT, 'all_jobs_combined.tsv')), delimiter='\t'))
    S = {r['job']: r for r in csv.DictReader(open(os.path.join(OUT, 'contact_probs_registered_scores.tsv')), delimiter='\t')}
    H = list(csv.DictReader(open(os.path.join(OUT, 'register_hbonds_per_sample.tsv')), delimiter='\t'))
    matplotlib.use('Agg')


    col = {'P1': '#1f77b4', 'P2': '#d62728', 'P3': '#2ca02c'}
    mk = {'docked': 'o', 'intermediate': 'D', 'not_docked': 'x', 'control_no_motif': '+'}
    fig, axes = plt.subplots(1, 3, figsize=(19, 6.4), gridspec_kw=dict(width_ratios=[1.05, 1.05, 1.25]))

    # ---- panel A: MSA depth vs core ipAE
    ax = axes[0]
    for r in C:
        if r['outcome'] in ('apo_no_tag',):
            continue
        x = int(r['tag_unpaired_msa_seqs']); y = float(r['ipae_core_mean'])
        m = mk[r['outcome']]
        if m in ('x', '+'):
            ax.scatter(x, y, c=col[r['socket_type']], marker=m, s=55, linewidths=1.6)
        else:
            ax.scatter(x, y, c=col[r['socket_type']], marker=m, s=55, edgecolors='k', linewidths=0.5)
    ax.set_xscale('log')
    ax.set_xlabel('tag unpaired MSA depth (sequences incl. query, log scale)')
    ax.set_ylabel('core ipAE at the tag register, mean of 5 samples (Å)')
    ax.axhline(6.0, color='grey', ls=':', lw=1)
    ax.set_title('A. Tag MSA depth vs docking outcome', loc='left', fontsize=12)
    lab = {
        'c170_xs2_p2sock_p1tag_pca': ('XS2 (P1 tag on P2): docks, depth 1', (2.2, 4.6)),
        'c170_p2_drfe_wp190973958_pca': ('DRFE on P2: docks, depth 1', (2.2, 0.9)),
        'c170_nat_p1_wt30_pca': ('P1 WT30: depth 2011, motif covered by only 5 seqs', (60, 23.0)),
        'c170_xm2_p1sock_p3tag_pca': ('XM2: docks, depth 115', (12, 7.4)),
        'c170_xm2_p3tag_cutfe_pca': ('XM2 cut after FE: depth 1', (1.15, 11.9)),
        'c170_p3_w20a_pca': ('P3 W20A: depth 20', (24, 22.9)),
        'c170_nat_p3_wt25_mca': ('native P3 no Ca: depth 115, same pose, low confidence', (3.2, 21.3)),
    }
    for r in C:
        if r['job'] in lab:
            t, xy = lab[r['job']]
            ax.annotate(t, (int(r['tag_unpaired_msa_seqs']), float(r['ipae_core_mean'])), xytext=xy,
                        fontsize=8, arrowprops=dict(arrowstyle='-', color='grey', lw=0.7))
    ax.set_ylim(-0.5, 24)

    # ---- panel B: registered contact score vs core ipAE
    ax = axes[1]
    for job, r in S.items():
        y = float(r['ipae_core_mean']); x = float(r['hb_registered'])
        m = mk[r['outcome']]
        if m in ('x', '+'):
            ax.scatter(x, y, c=col[r['socket_type']], marker=m, s=55, linewidths=1.6)
        else:
            fc = 'none' if r['is_reference'] == 'True' else col[r['socket_type']]
            ax.scatter(x, y, facecolors=fc, edgecolors=col[r['socket_type']] if r['is_reference'] == 'True' else 'k',
                       marker=m, s=70 if r['is_reference'] == 'True' else 55, linewidths=1.6 if r['is_reference'] == 'True' else 0.5)
    ax.set_xlabel('registered contact score (mean contact_prob over reference H-bond pairs)')
    ax.set_ylabel('core ipAE at the tag register, mean of 5 samples (Å)')
    ax.axhline(6.0, color='grey', ls=':', lw=1)
    ax.set_title('B. AF3 contact_probs at the motif register', loc='left', fontsize=12)
    lab = {
        'c170_xm2_p1sock_p3tag_pca': ('XM2 (P1 socket) +Ca', (0.55, 6.9)),
        'c170_xm2_p1sock_p3tag_mca': ('XM2 no Ca', (0.72, 11.8)),
        'c170_xs1_p1sock_p2tag_pca': ('XS1: DAFE on P1', (0.47, 11.9)),
        'c170_nat_p1_wt20_pca': ('native P1 WT20 +Ca', (0.27, 15.6)),
        'c170_p1jr_drfetag_pca': ('DRFE on P1', (0.22, 19.9)),
        'c170_xm2_p3tag_cutfe_pca': ('XM2 cut after FE', (0.0, 12.3)),
        'c170_nat_p2_wt20_pca': ('native P2 DAFE +Ca', (0.50, 9.6)),
        'c170_nat_p3_wt25_mca': ('native P3 no Ca', (0.50, 18.6)),
        'c170_p3_w20a_pca': ('P3 W20A', (0.10, 21.6)),
        'c170_p3_if2aa_pca': ('P3 IF2AA', (0.70, 9.4)),
        'c170_p1_rev_pca': ('P1 reversed tag', (0.27, 22.6)),
    }
    for job, (t, xy) in lab.items():
        r = S[job]
        ax.annotate(t, (float(r['hb_registered']), float(r['ipae_core_mean'])), xytext=xy, fontsize=8,
                    arrowprops=dict(arrowstyle='-', color='grey', lw=0.7))
    ax.set_xlim(-0.03, 1.05); ax.set_ylim(-0.5, 24)

    # ---- panel C: register map
    ax = axes[2]
    order = ['c170_xm2_p1sock_p3tag_pca', 'c170_xm2_p1sock_p3tag_mca',
             'c170_nat_p3_wt25_pca', 'c170_nat_p3_wt25_mca', 'c170_nat_p3_mat_wt25_pca', 'c170_nat_p3_mat_wt25_mca',
             'c170_xs2_p2sock_p1tag_pca', 'c170_xs2_p2sock_p1tag_mca', 'c170_xm3_p2sock_p3tag_pca', 'c170_xm3_p2sock_p3tag_mca',
             'c170_p2_drfe_wp190973958_pca', 'c170_p2_drfe_wp190973958_mca', 'c170_p2_drfe_r15a_pca', 'c170_p2_drfe_r15g_pca',
             'c170_p2_dafe_a15r_pca', 'c170_p2_dafe_a15g_pca', 'c170_nat_p2_wt20_pca',
             'c170_xs1_p1sock_p2tag_pca', 'c170_p1jr_drfetag_pca', 'c170_nat_p1_wt20_pca', 'c170_p3_if2aa_pca']
    short = {
     'c170_xm2_p1sock_p3tag_pca': 'P1 sock + P3 tag (XM2) +Ca', 'c170_xm2_p1sock_p3tag_mca': 'P1 sock + P3 tag (XM2) no Ca',
     'c170_nat_p3_wt25_pca': 'P3 native +Ca', 'c170_nat_p3_wt25_mca': 'P3 native no Ca',
     'c170_nat_p3_mat_wt25_pca': 'P3 native, mature sock +Ca', 'c170_nat_p3_mat_wt25_mca': 'P3 native, mature sock no Ca',
     'c170_xs2_p2sock_p1tag_pca': 'P2 sock + P1 tag (XS2) +Ca', 'c170_xs2_p2sock_p1tag_mca': 'P2 sock + P1 tag (XS2) no Ca',
     'c170_xm3_p2sock_p3tag_pca': 'P2 sock + P3 tag (XM3) +Ca', 'c170_xm3_p2sock_p3tag_mca': 'P2 sock + P3 tag (XM3) no Ca',
     'c170_p2_drfe_wp190973958_pca': 'P2 + DRFE +Ca', 'c170_p2_drfe_wp190973958_mca': 'P2 + DRFE no Ca',
     'c170_p2_drfe_r15a_pca': 'P2 + DRFE R15A', 'c170_p2_drfe_r15g_pca': 'P2 + DRFE R15G',
     'c170_p2_dafe_a15r_pca': 'P2 + DAFE A15R', 'c170_p2_dafe_a15g_pca': 'P2 + DAFE A15G (shifted)',
     'c170_nat_p2_wt20_pca': 'P2 native DAFE +Ca (weak)',
     'c170_xs1_p1sock_p2tag_pca': 'P1 sock + DAFE (XS1, not docked)', 'c170_p1jr_drfetag_pca': 'P1 sock + DRFE (not docked)',
     'c170_nat_p1_wt20_pca': 'P1 native +Ca (not docked)', 'c170_p3_if2aa_pca': 'P3 IF2AA (partial)',
    }
    cols_c = [(-1, 190), (0, 190), (1, 188), (2, 188), (3, 188), (4, 186), (5, 186), (6, 2)]
    M = np.zeros((len(order), len(cols_c)))
    for i, job in enumerate(order):
        rs = [h for h in H if h['job'] == job]
        for h in rs:
            seen = set()
            for tok in h['hb_register_P2frame'].split():
                m, s = tok.split(':')
                m = int(m[1:]); s = s[1:]
                if not s.isdigit():
                    continue
                s = int(s)
                for j, (mm, ss) in enumerate(cols_c):
                    if m == mm and s == ss and j not in seen:
                        M[i, j] += 1; seen.add(j)
        M[i] /= max(1, len(rs))
    im = ax.imshow(M, cmap='Blues', vmin=0, vmax=1, aspect='auto')
    ax.set_xticks(range(len(cols_c)))
    ax.set_xticklabels([f"m{m}\nA{s}" for m, s in cols_c], fontsize=8)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([short[j] for j in order], fontsize=8)
    for i in range(len(order)):
        for j in range(len(cols_c)):
            if M[i, j] > 0:
                ax.text(j, i, f'{M[i, j]:.1f}', ha='center', va='center', fontsize=7,
                        color='white' if M[i, j] > 0.6 else 'black')
    ax.set_xlabel('motif position : socket residue in the P2 frame\n(P1 188/190/192 = P2 186/188/190 = P3 163/165/167)')
    ax.set_title('C. Backbone H-bond register (fraction of 5 samples)', loc='left', fontsize=12)

    handles = [Line2D([], [], marker='o', ls='', color=col[k], label=f'{k} socket') for k in ('P1', 'P2', 'P3')]
    handles += [Line2D([], [], marker=mk[k], ls='', color='grey', label=k.replace('_', ' ')) for k in ('docked', 'intermediate', 'not_docked', 'control_no_motif')]
    handles += [Line2D([], [], marker='o', ls='', markerfacecolor='none', markeredgecolor='grey', label='contact reference (panel B)')]
    fig.legend(handles=handles, loc='lower center', ncol=8, frameon=False, fontsize=9)
    fig.suptitle('Conjecture #170: cross-day AF3 audit (Days 1-5). All structures are AF3 predictions.', fontsize=12)
    fig.tight_layout(rect=(0, 0.05, 1, 0.96))
    fig.savefig(os.path.join(OUT, 'cross_day_summary.png'), dpi=150)
    print('saved')


if __name__ == '__main__':
    inv, samples, combined = main()
    make_figure()
    for r in combined:
        print(r['job'], r['day'], r['socket_type'], r['socket_variant'], r['tag_family'], r.get('motif_start'),
              r.get('ipae_core_mean'), r.get('iptm_mean'), r['outcome'], r.get('tag_unpaired_msa_seqs'),
              r.get('tag_paired_msa_seqs'), r.get('socket_unpaired_msa_seqs'), r.get('tag_templates'),
              r.get('tag_unpaired_motif_cov_mean'), r.get('tag_unpaired_tail_cov_mean'))
