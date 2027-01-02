#!/usr/bin/env python3
"""Day-7 audit: between-seed reproducibility of the AlphaFold Server positives.

Day 6 found that one job (native DAFE on the pair-2 socket) gave ipTM 0.44 on the
Day-1 seed and 0.89 on a new seed with byte-identical input.  Day 7 replicates the
ten headline results with 30 fresh seeds and asks, for each content, how far the
per-seed mean moves.  The readings were pre-registered in
protocol/alphafold_server/day7_seed_replicates_design.md before the batch was run.

Metric definitions are the ones used in the Day-1..Day-6 audits:

  iptm         summary_confidences['chain_pair_iptm'][0][1] -- the socket/tag pair,
               not the top-level 'iptm', which is diluted by the Ca ion token.
  core ipAE    0.5 * (mean PAE[socket, core] + mean PAE[core, socket]), where the
               core is the motif window of the tag.
  motif window the C-terminal-most match of [ILMV]F.[DE].[FY]E in the tag chain.
  bridge       Ca ligands are protein O/N/S atoms within 3.2 A of the ion.
               FULL = the tag's pos-5 backbone O and the pos-7 Glu side-chain O are
               both within 3.2 A; HALF = one of the two; NON_CANONICAL = the ion has
               protein ligands but neither of those two; NONE = no protein ligand.
  register     CA RMSD of the seven motif residues to the docked reference, after a
               Kabsch fit on the socket CA atoms shared with the reference.
  H-bonds      inter-chain backbone N...O within 3.3 A.
  clashes      inter-chain heavy-atom pairs closer than 2.0 A.

Pre-stated docking rule (unchanged since Day 2): "docks" = mean core ipAE <= 6 A and
motif RMSD <= 3 A and a FULL or HALF bridge in at least 3 of 5 samples; "fails" =
mean core ipAE >= 13 A and no FULL bridge in any sample; otherwise "partial".

Usage
    python scripts/audit_af3_day7.py [DATA_ROOT] [REPO_DIR]

DATA_ROOT defaults to /workspace/conjecture170 and must contain the unpacked
AlphaFold Server result folders; the Day-7 folders and the earlier-seed folders
listed in HISTORICAL are located by name anywhere under it.  Results are written to
REPO_DIR/audit/af3_server_day7/.  Needs numpy only; mmCIF is read by column split,
as in scripts/analyse_interchain_hbonds.py.
"""
import glob
import json
import os
import re
import statistics as st
import sys

import numpy as np

AA3 = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU',
       'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']
ONE = dict(zip(AA3, 'ARNDCQEGHILKMFPSTWYV'))
AA3 = set(AA3)
MOTIF = re.compile(r'[ILMV]F.[DE].[FY]E')
HB_CUT, CLASH_CUT, CA_CUT = 3.3, 2.0, 3.2
DOCK_IPAE, DOCK_RMSD, DOCK_BRIDGE, FAIL_IPAE = 6.0, 3.0, 3, 13.0

# Docked references for the register measurement, one per socket.
REFERENCES = {
    'P1': 'c170_xm2_p1sock_p3tag_pca',
    'P2': 'c170_p2_drfe_wp190973958_pca',
    'P3': 'c170_nat_p3_wt25_pca',
}

# content -> (Day-7 label, earlier-seed job folders, what the content is)
CONTENTS = [
    ('DRFE', 'DRFE', ['c170_p2_drfe_wp190973958_pca'],
     'pair-2 socket + consensus DRFE paralog tag, the headline positive (Day 2)'),
    ('DAFE_A15R', 'DAFE_A15R', ['c170_p2_dafe_a15r_pca'],
     'native DAFE tag with Arg at motif position 5, basis of the Day-3 A<G<R ordering'),
    ('XM2', 'XM2', ['c170_xm2_p1sock_p3tag_pca'],
     'pair-1 socket + pair-3 tag, the positive control of every pair-1 comparison'),
    ('NAT_P3', 'NAT_P3', ['c170_nat_p3_wt25_pca'],
     'native pair 3, the only native pair that passes Stop-Gate 2'),
    ('P1_P3TAIL', 'P1_P3TAIL', ['c170_d6_p1jr_p1wt20_p3tail_pca'],
     'pair-1 socket + native pair-1 tag carrying the pair-3 tail, the single P1 rescue'),
    ('NAT_DAFE', 'NAT_DAFE', ['c170_nat_p2_wt20_pca', 'c170_d6_p2_nat_dafe_seed170604'],
     'native pair 2 (MS-observed DAFE tag), the job that split 0.44/0.89 on Day 6'),
    ('DRFE_R15A', 'DRFE_R15A', ['c170_p2_drfe_r15a_pca'],
     'DRFE scaffold with Ala at motif position 5'),
    ('WP976567', 'WP976567', ['c170_d6_p2_wp_190976567_pca'],
     'native Wenzhouxiangella R-tag WP_190976567.1 that docked on Day 6'),
    ('WP976833', 'WP976833', ['c170_d6_p2_wp_190976833_pca'],
     'native Wenzhouxiangella R-tag WP_190976833.1 that docked on Day 6'),
    ('W20L', 'W20L', ['c170_d6_p3_w20l_pca'],
     'pair-3 tag with the landmark Trp mutated to Leu, called partial on Day 6'),
]


def find_folder(root, name):
    hits = [d for d in glob.glob(os.path.join(root, '**', name), recursive=True)
            if os.path.isdir(d)]
    if not hits:
        raise SystemExit('cannot find result folder %s under %s' % (name, root))
    return hits[0]


def parse_cif(path):
    atoms = []
    for line in open(path):
        if not line.startswith(('ATOM', 'HETATM')):
            continue
        p = line.split()
        atoms.append(dict(atom=p[3], comp=p[5], chain=p[6], seq=int(p[15]),
                          xyz=np.array([float(p[10]), float(p[11]), float(p[12])]),
                          plddt=float(p[14]), het=line.startswith('HETATM')))
    return atoms


def split_chains(atoms):
    prot = [a for a in atoms if a['comp'] in AA3]
    cs = sorted({a['chain'] for a in prot})
    return prot, cs[0], (cs[1] if len(cs) > 1 else None)


def sequence(prot, ch):
    return ''.join(ONE[a['comp']] for a in prot if a['chain'] == ch and a['atom'] == 'CA')


def motif_window(seq):
    """1-based inclusive window of the C-terminal-most motif match."""
    last = None
    for m in MOTIF.finditer(seq):
        last = m
    return (last.start() + 1, last.end()) if last else None


def ca_by_residue(prot, ch):
    return {a['seq']: a['xyz'] for a in prot if a['chain'] == ch and a['atom'] == 'CA'}


def kabsch(P, Q):
    """Rotation taking Q onto P (both centred on their own means)."""
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    V, _, W = np.linalg.svd(Pc.T @ Qc)
    D = np.diag([1.0, 1.0, float(np.sign(np.linalg.det(V @ W)))])
    return V @ D @ W, P.mean(0), Q.mean(0)


def analyse_sample(folder, idx, ref):
    conf = json.load(open(glob.glob('%s/*summary_confidences_%d.json' % (folder, idx))[0]))
    full = json.load(open(glob.glob('%s/*full_data_%d.json' % (folder, idx))[0]))
    atoms = parse_cif(glob.glob('%s/*_model_%d.cif' % (folder, idx))[0])
    prot, A, B = split_chains(atoms)
    out = dict(sample=idx, ptm=conf['ptm'], ranking_score=conf['ranking_score'],
               has_clash=conf.get('has_clash'))
    if B is None:                                   # apo, no tag chain
        return out
    tag = sequence(prot, B)
    win = motif_window(tag)
    out.update(tag_seq=tag, core_window=('%d-%d' % win if win else ''),
               iptm=conf['chain_pair_iptm'][0][1])

    pae = np.array(full['pae'], dtype=float)
    tc = np.array(full['token_chain_ids'])
    tr = np.array(full['token_res_ids'])
    sock = np.where(tc == A)[0]
    if win:
        core = np.where((tc == B) & (tr >= win[0]) & (tr <= win[1]))[0]
        out['ipae_core'] = 0.5 * (pae[np.ix_(sock, core)].mean()
                                  + pae[np.ix_(core, sock)].mean())
    whole = np.where(tc == B)[0]
    out['ipae_whole'] = 0.5 * (pae[np.ix_(sock, whole)].mean()
                               + pae[np.ix_(whole, sock)].mean())

    Na = [a for a in prot if a['chain'] == A and a['atom'] == 'N']
    Oa = [a for a in prot if a['chain'] == A and a['atom'] == 'O']
    Nb = [a for a in prot if a['chain'] == B and a['atom'] == 'N']
    Ob = [a for a in prot if a['chain'] == B and a['atom'] == 'O']
    hb = []
    for donors, acceptors in ((Na, Ob), (Nb, Oa)):
        for n in donors:
            for o in acceptors:
                if np.linalg.norm(n['xyz'] - o['xyz']) <= HB_CUT:
                    hb.append('%s%d-%s%d' % (n['chain'], n['seq'], o['chain'], o['seq']))
    out['n_hb'] = len(hb)
    out['hb_pairs'] = ';'.join(hb)

    PA = np.array([a['xyz'] for a in prot if a['chain'] == A])
    PB = np.array([a['xyz'] for a in prot if a['chain'] == B])
    dm = np.linalg.norm(PA[:, None, :] - PB[None, :, :], axis=-1)
    out['clash_pairs_lt2'] = int((dm < CLASH_CUT).sum())
    out['min_interchain_dist'] = float(dm.min())

    ions = [a for a in atoms if a['het'] and a['comp'] == 'CA']
    out['n_ca'] = len(ions)
    out['bridge_class'] = 'NO_CA'
    if ions and win:
        p5, p7 = win[0] + 4, win[0] + 6
        best = None
        for ion in ions:
            o5 = [a for a in prot if a['chain'] == B and a['seq'] == p5 and a['atom'] == 'O']
            e7 = [a for a in prot if a['chain'] == B and a['seq'] == p7
                  and a['atom'] in ('OE1', 'OE2')]
            d5 = min((np.linalg.norm(a['xyz'] - ion['xyz']) for a in o5), default=99.0)
            d7 = min((np.linalg.norm(a['xyz'] - ion['xyz']) for a in e7), default=99.0)
            lig = sum(1 for a in prot if a['atom'][0] in 'ONS'
                      and np.linalg.norm(a['xyz'] - ion['xyz']) < CA_CUT)
            cand = (min(d5, d7), d5, d7, lig)
            if best is None or cand[0] < best[0]:
                best = cand
        _, d5, d7, lig = best
        out['bridge_class'] = ('FULL' if d5 < CA_CUT and d7 < CA_CUT else
                               'HALF' if d5 < CA_CUT or d7 < CA_CUT else
                               'NON_CANONICAL' if lig else 'NONE')
        out['pos5_O_ca'] = float(d5)
        out['pos7_OE_ca'] = float(d7)

    if ref is not None and win:
        rprot, rA, rB, rwin = ref
        mine, theirs = ca_by_residue(prot, A), ca_by_residue(rprot, rA)
        shared = sorted(set(mine) & set(theirs))
        if len(shared) >= 50:
            R, pm, qm = kabsch(np.array([theirs[i] for i in shared]),
                               np.array([mine[i] for i in shared]))
            tm, tt = ca_by_residue(prot, B), ca_by_residue(rprot, rB)
            m = [tm[i] for i in range(win[0], win[1] + 1) if i in tm]
            t = [tt[i] for i in range(rwin[0], rwin[1] + 1) if i in tt]
            if len(m) == len(t) == 7:
                fitted = (np.array(m) - qm) @ R.T + pm
                out['motif_ca_rmsd_to_ref'] = float(
                    np.sqrt(((fitted - np.array(t)) ** 2).sum(1).mean()))
                out['motif_centroid_shift_to_ref'] = float(
                    np.linalg.norm(fitted.mean(0) - np.array(t).mean(0)))
    return out


def load_reference(folder):
    prot, A, B = split_chains(parse_cif(sorted(glob.glob(folder + '/*_model_0.cif'))[0]))
    return prot, A, B, motif_window(sequence(prot, B))


def socket_key(job_request):
    chains = [s['proteinChain']['sequence'] for s in job_request['sequences']
              if 'proteinChain' in s]
    n = len(chains[0])
    return 'P3' if n == 171 else ('P1' if n in (201, 263) else 'P2')


def analyse_job(folder, refs):
    req = json.load(open(glob.glob(folder + '/*job_request.json')[0]))[0]
    key = socket_key(req)
    samples = [analyse_sample(folder, i, refs[key]) for i in range(5)]
    return dict(job=req['name'], folder=os.path.basename(folder.rstrip('/')),
                seed=(req.get('modelSeeds') or [''])[0], socket=key,
                request=req, samples=samples)


def mean(rows, field):
    vals = [r[field] for r in rows if r.get(field) is not None]
    return st.mean(vals) if vals else None


def summarise_seed(job):
    s = job['samples']
    ip = [x['iptm'] for x in s if x.get('iptm') is not None]
    bridges = [x.get('bridge_class') for x in s]
    rmsd = mean(s, 'motif_ca_rmsd_to_ref')
    ipae = mean(s, 'ipae_core')
    full = bridges.count('FULL')
    half = bridges.count('HALF')
    verdict = 'partial'
    if (ipae is not None and ipae <= DOCK_IPAE and rmsd is not None
            and rmsd <= DOCK_RMSD and full + half >= DOCK_BRIDGE):
        verdict = 'docks'
    elif ipae is not None and ipae >= FAIL_IPAE and full == 0:
        verdict = 'fails'
    return dict(job=job['job'], seed=job['seed'], socket=job['socket'],
                tag_seq=s[0].get('tag_seq', ''), core_window=s[0].get('core_window', ''),
                iptm_mean=st.mean(ip) if ip else None,
                iptm_min=min(ip) if ip else None, iptm_max=max(ip) if ip else None,
                iptm_0to4=','.join('%.2f' % v for v in ip),
                ipae_core_mean=ipae,
                ipae_core_0to4=','.join('%.1f' % x['ipae_core'] for x in s
                                        if x.get('ipae_core') is not None),
                motif_ca_rmsd_mean=rmsd,
                motif_ca_rmsd_0to4=','.join('%.2f' % x['motif_ca_rmsd_to_ref'] for x in s
                                            if x.get('motif_ca_rmsd_to_ref') is not None),
                bridge_class_0to4=','.join(b or '' for b in bridges),
                full_bridge=full, half_bridge=half,
                n_hb_mean=mean(s, 'n_hb'),
                clash_pairs_lt2_max=max(x.get('clash_pairs_lt2', 0) for x in s),
                min_interchain_dist=min(x.get('min_interchain_dist', 99.0) for x in s),
                has_clash_flagged=sum(1 for x in s if x.get('has_clash')),
                verdict_prestated=verdict)


def write_tsv(path, rows, cols):
    with open(path, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            out = []
            for c in cols:
                v = r.get(c)
                out.append('' if v is None else
                           ('%.3f' % v if isinstance(v, float) else str(v)))
            fh.write('\t'.join(out) + '\n')


def main():
    data = sys.argv[1] if len(sys.argv) > 1 else '/workspace/conjecture170'
    repo = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.dirname(
        os.path.abspath(__file__)))
    outdir = os.path.join(repo, 'audit', 'af3_server_day7')
    os.makedirs(outdir, exist_ok=True)

    refs = {k: load_reference(find_folder(data, v)) for k, v in REFERENCES.items()}
    planned = {j['name']: j for j in json.load(open(os.path.join(
        repo, 'protocol', 'alphafold_server', 'day7_seed_replicates.json')))}

    day7 = sorted(glob.glob(os.path.join(data, 'day7', '*/')) or
                  glob.glob(os.path.join(data, '**', 'c170_d7_*', ''), recursive=True))
    jobs7 = [analyse_job(d, refs) for d in day7
             if glob.glob(d + '/*summary_confidences_0.json')]
    if len(jobs7) != 30:
        print('warning: found %d Day-7 jobs, expected 30' % len(jobs7))

    # input verification: returned request must match what was submitted
    verif = []
    for j in jobs7:
        p = planned.get(j['job'])
        verif.append(dict(
            job=j['job'], seed=j['seed'],
            in_planned_json=bool(p),
            sequences_identical=bool(p) and json.dumps(p['sequences'], sort_keys=True)
            == json.dumps(j['request']['sequences'], sort_keys=True),
            seed_as_planned=bool(p) and p['modelSeeds'] == j['request']['modelSeeds'],
            n_chains=len(j['request']['sequences'])))
    write_tsv(os.path.join(outdir, 'af3_day7_input_verification.tsv'), verif,
              ['job', 'seed', 'in_planned_json', 'sequences_identical',
               'seed_as_planned', 'n_chains'])

    per_sample, per_seed, per_content = [], [], []
    for content, label, earlier, what in CONTENTS:
        jobs = [analyse_job(find_folder(data, f), refs) for f in earlier]
        for j in jobs:
            j['batch'] = 'days1-6'
        new = [j for j in jobs7 if j['job'].startswith('C170_D7_%s_s' % label)]
        for j in new:
            j['batch'] = 'day7'
        group = jobs + new
        for j in group:
            for s in j['samples']:
                per_sample.append(dict(s, content=content, job=j['job'], seed=j['seed'],
                                       batch=j['batch']))
        rows = []
        for j in group:
            r = summarise_seed(j)
            r.update(content=content, batch=j['batch'])
            rows.append(r)
        per_seed += rows

        m = [r['iptm_mean'] for r in rows]
        m7 = [r['iptm_mean'] for r in rows if r['batch'] == 'day7']
        a = [r['ipae_core_mean'] for r in rows if r['ipae_core_mean'] is not None]
        per_content.append(dict(
            content=content, what=what, n_seeds=len(rows), n_new_seeds=len(m7),
            iptm_seed_mean=st.mean(m), iptm_seed_min=min(m), iptm_seed_max=max(m),
            iptm_between_seed_range=max(m) - min(m),
            iptm_between_seed_sd=st.stdev(m) if len(m) > 1 else 0.0,
            iptm_day7_only_range=(max(m7) - min(m7)) if len(m7) > 1 else 0.0,
            iptm_within_seed_max_range=max(r['iptm_max'] - r['iptm_min'] for r in rows),
            ipae_core_seed_min=min(a) if a else None,
            ipae_core_seed_max=max(a) if a else None,
            ipae_core_between_seed_range=(max(a) - min(a)) if a else None,
            motif_rmsd_seed_max=max((r['motif_ca_rmsd_mean'] or 99.0) for r in rows),
            full_bridge_min=min(r['full_bridge'] for r in rows),
            full_bridge_max=max(r['full_bridge'] for r in rows),
            clash_pairs_lt2_max=max(r['clash_pairs_lt2_max'] for r in rows),
            verdicts=','.join(sorted({r['verdict_prestated'] for r in rows})),
            seed_stable=(max(m) - min(m)) <= 0.10))

    write_tsv(os.path.join(outdir, 'af3_day7_per_sample.tsv'), per_sample,
              ['content', 'job', 'seed', 'batch', 'sample', 'iptm', 'ptm',
               'ranking_score', 'ipae_core', 'ipae_whole', 'motif_ca_rmsd_to_ref',
               'motif_centroid_shift_to_ref', 'bridge_class', 'pos5_O_ca', 'pos7_OE_ca',
               'n_ca', 'n_hb', 'clash_pairs_lt2', 'min_interchain_dist', 'has_clash',
               'core_window', 'tag_seq', 'hb_pairs'])
    write_tsv(os.path.join(outdir, 'af3_day7_per_seed.tsv'), per_seed,
              ['content', 'batch', 'job', 'seed', 'socket', 'iptm_mean', 'iptm_min',
               'iptm_max', 'iptm_0to4', 'ipae_core_mean', 'ipae_core_0to4',
               'motif_ca_rmsd_mean', 'motif_ca_rmsd_0to4', 'bridge_class_0to4',
               'full_bridge', 'half_bridge', 'n_hb_mean', 'clash_pairs_lt2_max',
               'min_interchain_dist', 'has_clash_flagged', 'verdict_prestated',
               'core_window', 'tag_seq'])
    write_tsv(os.path.join(outdir, 'af3_day7_per_content.tsv'), per_content,
              ['content', 'n_seeds', 'n_new_seeds', 'iptm_seed_mean', 'iptm_seed_min',
               'iptm_seed_max', 'iptm_between_seed_range', 'iptm_between_seed_sd',
               'iptm_day7_only_range', 'iptm_within_seed_max_range',
               'ipae_core_seed_min', 'ipae_core_seed_max',
               'ipae_core_between_seed_range', 'motif_rmsd_seed_max',
               'full_bridge_min', 'full_bridge_max', 'clash_pairs_lt2_max',
               'verdicts', 'seed_stable', 'what'])

    print('%-10s %2s %6s %6s %6s %6s %6s %6s %s' % (
        'content', 'n', 'mean', 'min', 'max', 'range', 'sd', 'within', 'verdicts'))
    for c in per_content:
        print('%-10s %2d %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f %s' % (
            c['content'], c['n_seeds'], c['iptm_seed_mean'], c['iptm_seed_min'],
            c['iptm_seed_max'], c['iptm_between_seed_range'], c['iptm_between_seed_sd'],
            c['iptm_within_seed_max_range'], c['verdicts']))
    print('wrote', outdir)


if __name__ == '__main__':
    main()
