#!/usr/bin/env python3
"""Day-2 AlphaFold Server audit for Conjecture #170 (12 jobs x 5 samples).

Reuses scripts/audit_af3_day1_5samples_pae.py unchanged (imported as a module), so every
definition and threshold is identical to the Day-1 5-sample audit:
  * Ca2+ ligands: protein O/N/S atoms < 3.2 A from the CA ion.
  * Canonical tag site: motif IF.D.FE in chain B; pos-7 = terminal E, pos-5 = two residues before.
  * FULL_BRIDGE / HALF_BRIDGE / NON_CANONICAL / A_ONLY / B_ONLY / NO_LIGAND / NO_CA as in Day 1.
  * Inter-chain backbone H-bonds: N...O <= 3.3 A, both directions (3.5 A also reported).
  * ipAE(S) = 0.5*(mean PAE[A,S] + mean PAE[S,A]); core = 7-residue motif, or the lowest
    7-residue window per sample when the motif is absent.
  * Residue pLDDT = mean B_iso over the residue's heavy atoms.
  * W20 contacts = chain-A residues with any heavy atom < 4.5 A from B20.
  * Clash check (as reported for Day 1): inter-chain heavy-atom pairs < 2.0 A, plus the
    socket disulfide SG-SG distance and AF3's has_clash flag.
  * std = sample standard deviation (ddof = 1).

Register mapping for controls whose tag lost the IF.D.FE motif (documented in the report):
  * DE2KK (D->K, E->K) and IF2AA (I->A, F->A) keep the parent tag's length and register, so the
    parent motif window is used: P1 B14-20, P2 B11-17, P3 B7-13; pos-5 / pos-7 are the parent
    positions. A "parent-register" bridge class is reported next to the strict Day-1 class.
  * SCR / REV have no register. Day-1 core (min window) is kept; for the 25-aa P3 tags the
    positional windows B7-13 and B14-25 are also reported, matching native P3 core/tail.
  * DRFE (IFHDRFE) matches IF.D.FE directly: motif B11-17, pos-5 = R15, pos-7 = E17.

Usage:
  python audit_af3_day2.py DAY2_DIR DAY1_DIR OUT_DIR [REPO_DIR]
"""
import csv, glob, json, os, re, sys
import numpy as np
import gemmi

REPO = sys.argv[4] if len(sys.argv) > 4 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import audit_af3_day1_5samples_pae as d1  # noqa: E402

DAY2 = sys.argv[1] if len(sys.argv) > 1 else '/workspace/conjecture170/day2'
DAY1 = sys.argv[2] if len(sys.argv) > 2 else '/workspace/conjecture170/day1_folds'
OUT = sys.argv[3] if len(sys.argv) > 3 else os.path.join(REPO, 'audit', 'af3_server_day2')
CLASH_CUT = 2.0

# parent family -> (core window, pos5, pos7, tail window or None)
FAM = {
    'P1': ((14, 20), 18, 20, None),
    'P2': ((11, 17), 15, 17, None),
    'P3': ((7, 13), 11, 13, (14, 25)),
}
# job -> (family, variant, comparison role)
JOBS = {
    'c170_p2_drfe_wp190973958_pca': ('P2', 'DRFE', 'sharp test: consensus Wenzhouxiangella tag, pos-5 R'),
    'c170_nat_p1_wt20_pca': ('P1', 'WT', 'native Pair 1 +Ca (missing on Day 1)'),
    'c170_p3_w20a_pca': ('P3', 'W20A', 'Pair 3 tag Trp knockout'),
    'c170_p1_de2kk_pca': ('P1', 'DE2KK', 'charge-reversal control'),
    'c170_p2_de2kk_pca': ('P2', 'DE2KK', 'charge-reversal control'),
    'c170_p3_de2kk_pca': ('P3', 'DE2KK', 'charge-reversal control'),
    'c170_p3_rev_pca': ('P3', 'REV', 'reversed control'),
    'c170_p3_scr1_pca': ('P3', 'SCR', 'scrambled control'),
    'c170_p3_scr2_pca': ('P3', 'SCR', 'scrambled control'),
    'c170_p3_scr3_pca': ('P3', 'SCR', 'scrambled control'),
    'c170_p3_if2aa_pca': ('P3', 'IF2AA', 'hydrophobic-anchor control'),
    'c170_xs1_p1sock_p2tag_mca': ('P2', 'XS1_mCa', 'extra: Day-1 leftover XS1 without Ca'),
}
DAY1_REF = [
    'c170_nat_p1_wt20_mca', 'c170_nat_p2_wt20_pca', 'c170_nat_p2_wt20_mca', 'c170_xs1_p1sock_p2tag_pca',
    'c170_xs2_p2sock_p1tag_pca', 'c170_xs2_p2sock_p1tag_mca', 'c170_nat_p3_wt25_pca', 'c170_nat_p3_wt25_mca',
    'c170_nat_p3_mat_wt25_pca', 'c170_xm2_p1sock_p3tag_pca', 'c170_xm3_p2sock_p3tag_pca',
    'c170_p1_if2aa_pca', 'c170_p1_rev_pca', 'c170_p1_scr1_pca', 'c170_p1_scr2_pca', 'c170_p1_scr3_pca',
    'c170_p2_if2aa_pca', 'c170_p2_rev_pca', 'c170_p2_rev_pca_2', 'c170_p2_scr1_pca', 'c170_p2_scr2_pca',
    'c170_p2_scr3_pca',
]
# Family = the tag's parent register (XS2 carries the P1 tag; XM2/XM3 carry the P3 tag).
DAY1_FAM = {
    'c170_nat_p1_wt20_mca': 'P1', 'c170_xs2_p2sock_p1tag_pca': 'P1', 'c170_xs2_p2sock_p1tag_mca': 'P1',
    'c170_p1_if2aa_pca': 'P1', 'c170_p1_rev_pca': 'P1', 'c170_p1_scr1_pca': 'P1', 'c170_p1_scr2_pca': 'P1',
    'c170_p1_scr3_pca': 'P1',
    'c170_nat_p2_wt20_pca': 'P2', 'c170_nat_p2_wt20_mca': 'P2', 'c170_xs1_p1sock_p2tag_pca': 'P2',
    'c170_p2_if2aa_pca': 'P2', 'c170_p2_rev_pca': 'P2', 'c170_p2_rev_pca_2': 'P2', 'c170_p2_scr1_pca': 'P2',
    'c170_p2_scr2_pca': 'P2', 'c170_p2_scr3_pca': 'P2',
    'c170_nat_p3_wt25_pca': 'P3', 'c170_nat_p3_wt25_mca': 'P3', 'c170_nat_p3_mat_wt25_pca': 'P3',
    'c170_xm2_p1sock_p3tag_pca': 'P3', 'c170_xm3_p2sock_p3tag_pca': 'P3',
}
assert set(DAY1_FAM) == set(DAY1_REF)


def load_inputs():
    inputs = {}
    for f in sorted(glob.glob(os.path.join(REPO, 'protocol', 'alphafold_server', '*.json'))):
        try:
            d = json.load(open(f))
        except Exception:
            continue
        if isinstance(d, dict):
            d = next((v for v in d.values() if isinstance(v, list)), [])
        for j in d if isinstance(d, list) else []:
            if isinstance(j, dict) and 'sequences' in j and 'name' in j:
                inputs.setdefault(j['name'].lower(), []).append((os.path.basename(f), j))
    return inputs


def norm(seqs):
    out = []
    for s in seqs:
        if 'proteinChain' in s:
            out.append(('P', s['proteinChain']['sequence'], s['proteinChain'].get('count', 1)))
        elif 'ion' in s:
            out.append(('ion', s['ion']['ion'], s['ion'].get('count', 1)))
        else:
            out.append(('other', json.dumps(s, sort_keys=True)))
    return out


def verify_inputs(day2):
    inputs = load_inputs()
    day2_names = {j['name'].lower() for j in json.load(open(os.path.join(REPO, 'protocol/alphafold_server/day2_sharp_checks.json')))}
    rows = []
    for d in sorted(glob.glob(os.path.join(day2, 'c170_*'))):
        job = os.path.basename(d)
        jr = json.load(open(glob.glob(os.path.join(d, '*job_request.json'))[0]))
        jr = jr[0] if isinstance(jr, list) else jr
        req = norm(jr['sequences'])
        prots = [x[1] for x in req if x[0] == 'P']
        ions = [f"{x[1]}x{x[2]}" for x in req if x[0] == 'ion']
        matches = [f for f, j in inputs.get(jr['name'].lower(), []) if norm(j['sequences']) == req]
        diffs = [f for f, j in inputs.get(jr['name'].lower(), []) if norm(j['sequences']) != req]
        model_ok = []
        for k in range(5):
            at = d1.parse_cif(glob.glob(os.path.join(d, f'*_model_{k}.cif'))[0])
            nca = sum(1 for a in at if a['comp'] == 'CA' and a['el'] == 'CA')
            model_ok.append(d1.chain_seq(at, 'A') == prots[0] and d1.chain_seq(at, 'B') == prots[1]
                            and nca == (1 if ions else 0))
        rows.append(dict(job=job, request_name=jr['name'], in_day2_sharp_checks=jr['name'].lower() in day2_names,
                         seed=','.join(jr.get('modelSeeds') or []) or 'auto',
                         socket_len=len(prots[0]), tag_seq=prots[1], ions=','.join(ions) or 'none',
                         input_files_matching=';'.join(matches), input_files_differing=';'.join(diffs),
                         models_match_request_5=f"{sum(model_ok)}/5"))
    return rows


def atom(at, ch, seq, names):
    return [a for a in at if a['chain'] == ch and a['seq'] == str(seq) and a['atom'] in names]


def ion_dist(at, ch, seq, names):
    ions = [a for a in at if a['comp'] == 'CA' and a['el'] == 'CA']
    xs = atom(at, ch, seq, names)
    if not ions or not xs:
        return None
    return min(float(np.linalg.norm(a['xyz'] - ions[0]['xyz'])) for a in xs)


def interchain_clashes(at, cut=CLASH_CUT):
    A = [a for a in at if a['chain'] == 'A' and a['comp'] in d1.AA3 and a['el'] != 'H']
    B = [a for a in at if a['chain'] == 'B' and a['comp'] in d1.AA3 and a['el'] != 'H']
    D = np.linalg.norm(d1.xyz(A)[:, None, :] - d1.xyz(B)[None, :, :], axis=-1)
    pairs = [(f"A{A[i]['seq']}{A[i]['atom']}-B{B[j]['seq']}{B[j]['atom']}", float(D[i, j]))
             for i, j in zip(*np.where(D < cut))]
    pairs.sort(key=lambda t: t[1])
    return len(pairs), float(D.min()), ';'.join(f"{p}:{v:.2f}" for p, v in pairs[:6])


def residue_contacts(at, ch, seq, other='A', cut=d1.CONTACT_CUT, sidechain_only=False):
    xs = [a for a in at if a['chain'] == ch and a['seq'] == str(seq) and a['comp'] in d1.AA3
          and (not sidechain_only or a['atom'] not in ('N', 'CA', 'C', 'O'))]
    ys = [a for a in at if a['chain'] == other and a['comp'] in d1.AA3]
    if not xs or not ys:
        return [], None
    D = np.linalg.norm(d1.xyz(xs)[:, None, :] - d1.xyz(ys)[None, :, :], axis=-1)
    res = sorted({(int(ys[j]['seq']), ys[j]['comp']) for j in np.where(D < cut)[1]})
    return [f"{d1.ONE[c]}{s}" for s, c in res], float(D.min())


def torsion(cif, ch, i):
    st = gemmi.read_structure(cif)
    chain = st[0][ch]
    if i < 2 or i >= len(chain):
        return None, None
    try:
        phi, psi = gemmi.calculate_phi_psi(chain[i - 2], chain[i - 1], chain[i])
    except Exception:
        return None, None
    f = lambda x: None if x != x else float(np.degrees(x))  # NaN -> None
    return f(phi), f(psi)


def parent_class(at, p5, p7):
    """Bridge class using parent-tag numbering. Same ligand cutoff and class rules as Day 1."""
    ions = [a for a in at if a['comp'] == 'CA' and a['el'] == 'CA']
    if not ions:
        return 'NO_CA'
    ion = ions[0]
    ligA, ligB = [], []
    for a in at:
        if a['comp'] not in d1.AA3 or a['el'] not in ('O', 'N', 'S'):
            continue
        if float(np.linalg.norm(a['xyz'] - ion['xyz'])) < d1.CA_CUT:
            (ligA if a['chain'] == 'A' else ligB).append(a)
    if ligA and not ligB:
        return 'A_ONLY'
    if ligB and not ligA:
        return 'B_ONLY'
    if not ligA and not ligB:
        return 'NO_LIGAND'
    has_o = any(int(a['seq']) == p5 and a['atom'] == 'O' for a in ligB)
    has_e = any(int(a['seq']) == p7 and a['comp'] == 'GLU' and a['atom'] in ('OE1', 'OE2') for a in ligB)
    return 'FULL_BRIDGE' if has_o and has_e else 'HALF_BRIDGE' if (has_o or has_e) else 'NON_CANONICAL'


def analyse(root, job, fam, variant):
    d = os.path.join(root, job)
    (c0, c1), p5, p7, tail = FAM[fam]
    samples = []
    for k in range(5):
        cif = glob.glob(os.path.join(d, f'*_model_{k}.cif'))[0]
        fd = json.load(open(glob.glob(os.path.join(d, f'*_full_data_{k}.json'))[0]))
        sc = json.load(open(glob.glob(os.path.join(d, f'*_summary_confidences_{k}.json'))[0]))
        at = d1.parse_cif(cif)
        seqA, seqB = d1.chain_seq(at, 'A'), d1.chain_seq(at, 'B')
        m = re.search(r'IF.D.FE', seqB)
        motif = m.start() if m else None
        s = dict(job=job, day='day2' if root == DAY2 else 'day1', sample=k, family=fam, variant=variant,
                 seed='', ranking_score=sc['ranking_score'], iptm_summary=sc.get('iptm'),
                 iptm_socket_tag=sc['chain_pair_iptm'][0][1], has_clash_flag=sc.get('has_clash'),
                 seqB=seqB, motif_found=motif is not None)
        jr = glob.glob(os.path.join(d, '*job_request.json'))
        if jr:
            j = json.load(open(jr[0]))
            j = j[0] if isinstance(j, list) else j
            s['seed'] = ','.join(j.get('modelSeeds') or [])
        s.update(d1.ca_class(at, motif))
        hb = d1.hbonds(at, d1.HB_CUT)
        s['n_hb'] = len(hb)
        s['n_hb_35'] = len(d1.hbonds(at, d1.HB_CUT_ALT))
        s['hb_pairs'] = ';'.join(f"{a}{i}-{b}{j}" for a, i, b, j, _ in hb)
        ncl, mind, cp = interchain_clashes(at)
        s['clash_pairs_lt2'] = ncl
        s['min_interchain_dist'] = mind
        s['clash_pairs'] = cp
        c1s = atom(at, 'A', 1, {'SG'})
        ss = None
        for other in ('31', '33'):
            c2s = atom(at, 'A', other, {'SG'})
            if c1s and c2s and c1s[0]['comp'] == 'CYS' and c2s[0]['comp'] == 'CYS':
                ss = float(np.linalg.norm(c1s[0]['xyz'] - c2s[0]['xyz']))
        s['disulfide_sg'] = ss
        # parent-register distances and class
        s['parent_core'] = f"{seqB[c0-1:c1]}@{c0}-{c1}"
        s['pos5_res'] = f"{seqB[p5-1]}{p5}"
        s['pos7_res'] = f"{seqB[p7-1]}{p7}"
        s['pos5_O_ca'] = ion_dist(at, 'B', p5, {'O'})
        s['pos7_OE_ca'] = ion_dist(at, 'B', p7, {'OE1', 'OE2'})
        s['pos7_NZ_ca'] = ion_dist(at, 'B', p7, {'NZ'})
        s['parent_cls'] = parent_class(at, p5, p7)
        s['pos5_phi'], s['pos5_psi'] = torsion(cif, 'B', p5)
        s['pos6_phi'], s['pos6_psi'] = torsion(cif, 'B', p5 + 1)
        sc_res, sc_min = residue_contacts(at, 'B', p5, sidechain_only=True)
        s['pos5_sidechain_contacts'] = ','.join(sc_res)
        s['pos5_sidechain_min'] = sc_min
        s['pos5_sidechain_N_ca'] = ion_dist(at, 'B', p5, {'NE', 'NH1', 'NH2', 'NZ', 'ND1', 'ND2', 'OD1', 'OD2'})
        # PAE
        pae = np.array(fd['pae'], dtype=float)
        tc = np.array(fd['token_chain_ids']); tr = np.array(fd['token_res_ids'], dtype=int)
        idxA = np.where(tc == 'A')[0]; idxB = np.where(tc == 'B')[0]
        ip = lambda res: d1.ipae(pae, idxA, idxB[np.isin(tr[idxB], res)])
        pl = lambda res: float(np.mean([d1.res_plddt(at, 'B', r) for r in res]))
        s['ipae_whole'] = d1.ipae(pae, idxA, idxB)
        # Day-1 core definition
        if motif is not None:
            core_res = list(range(motif + 1, motif + 8))
            s['core_label'] = f"{seqB[motif:motif+7]}@{motif+1}-{motif+7}"
            s['ipae_core'] = ip(core_res)
        else:
            best = None
            for st in range(1, len(seqB) - 7 + 2):
                v = ip(list(range(st, st + 7)))
                if best is None or v < best[0]:
                    best = (v, st)
            s['ipae_core'] = best[0]
            s['core_label'] = f"minwin:{seqB[best[1]-1:best[1]+6]}@{best[1]}-{best[1]+6}"
        # parent-register windows
        pr = list(range(c0, c1 + 1))
        s['ipae_parent_core'] = ip(pr)
        s['plddt_parent_core'] = pl(pr)
        if tail:
            tw = list(range(tail[0], tail[1] + 1))
            s['ipae_tail'] = ip(tw)
            s['plddt_tail'] = pl(tw)
        s['tag_plddt'] = pl(list(range(1, len(seqB) + 1)))
        s['socket_plddt'] = float(np.mean([d1.res_plddt(at, 'A', r) for r in range(1, len(seqA) + 1)]))
        # REV: reversed parent core occupies positions L+1-c1 .. L+1-c0
        if variant == 'REV':
            rr = list(range(len(seqB) + 1 - c1, len(seqB) + 2 - c0))
            s['rev_core'] = f"{seqB[rr[0]-1:rr[-1]]}@{rr[0]}-{rr[-1]}"
            s['ipae_rev_core'] = ip(rr)
        # position 20 (W20 / W20A / whatever sits there)
        if len(seqB) >= 20:
            res, _ = residue_contacts(at, 'B', 20)
            s['b20_res'] = f"{seqB[19]}20"
            s['b20_contacts'] = len(res)
            s['b20_contact_list'] = ','.join(res)
            s['b20_plddt'] = d1.res_plddt(at, 'B', 20)
        samples.append(s)
    return samples


def ms(v):
    return d1.ms(v)


def fmt(x, n=2):
    return d1.r2(x, n)


def summarise(job, samples, role):
    s0 = samples[0]
    row = dict(job=job, day=s0['day'], role=role, family=s0['family'], variant=s0['variant'], seed=s0['seed'],
               tag_seq=s0['seqB'], motif_found=s0['motif_found'], parent_core=s0['parent_core'])
    for key, name in (('cls', 'day1rule'), ('parent_cls', 'parentreg')):
        cls = [s[key] for s in samples]
        row[f'{name}_classes_0to4'] = ','.join(cls)
        row[f'{name}_full'] = f"{cls.count('FULL_BRIDGE')}/5"
        row[f'{name}_half'] = f"{cls.count('HALF_BRIDGE')}/5"
        row[f'{name}_noncanonical'] = f"{cls.count('NON_CANONICAL')}/5"
    for key in ('iptm_socket_tag', 'iptm_summary', 'ranking_score', 'ca_plddt', 'n_hb', 'ipae_whole', 'ipae_core',
                'ipae_parent_core', 'plddt_parent_core', 'ipae_tail', 'plddt_tail', 'tag_plddt',
                'pos5_O_ca', 'pos7_OE_ca', 'pos5_psi', 'pos6_phi', 'b20_contacts', 'b20_plddt', 'ipae_rev_core'):
        if all(s.get(key) is None for s in samples):
            continue
        mu, sd = ms([s.get(key) for s in samples])
        n = 1 if key in ('plddt_parent_core', 'plddt_tail', 'tag_plddt', 'b20_plddt') else 2
        row[key + '_mean'] = fmt(mu, n)
        row[key + '_std'] = fmt(sd, n)
        if key == 'n_hb':
            row[key + '_0to4'] = ','.join('' if s.get(key) is None else str(s[key]) for s in samples)
        else:
            row[key + '_0to4'] = ','.join(fmt(s.get(key), n) for s in samples)
    row['core_label_0to4'] = ','.join(s['core_label'] for s in samples)
    row['hb_pairs_0to4'] = ' | '.join(s['hb_pairs'] or '-' for s in samples)
    row['ca_ligB_0to4'] = ' | '.join(s['ligB'] or '-' for s in samples)
    row['ca_ligA_0to4'] = ' | '.join(s['ligA'] or '-' for s in samples)
    row['clash_pairs_lt2_0to4'] = ','.join(str(s['clash_pairs_lt2']) for s in samples)
    row['min_interchain_dist_0to4'] = ','.join(fmt(s['min_interchain_dist']) for s in samples)
    row['disulfide_sg_0to4'] = ','.join(fmt(s['disulfide_sg']) for s in samples)
    row['has_clash_flag_0to4'] = ','.join(fmt(s['has_clash_flag'], 1) for s in samples)
    row['pos5_res'] = s0['pos5_res']
    row['pos7_res'] = s0['pos7_res']
    row['pos5_sidechain_contacts_0to4'] = ' | '.join(s['pos5_sidechain_contacts'] or '-' for s in samples)
    row['pos5_sidechain_N_ca_0to4'] = ','.join(fmt(s['pos5_sidechain_N_ca']) for s in samples)
    if 'b20_res' in s0:
        row['b20_res'] = s0['b20_res']
        row['b20_contact_list_0to4'] = ' | '.join(s['b20_contact_list'] or '-' for s in samples)
    if 'rev_core' in s0:
        row['rev_core'] = s0['rev_core']
    return row


def write_tsv(path, rows):
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, '') for k in cols})


def main():
    os.makedirs(OUT, exist_ok=True)
    ver = verify_inputs(DAY2)
    write_tsv(os.path.join(OUT, 'af3_day2_input_verification.tsv'), ver)
    per_sample, rows = [], []
    for job, (fam, variant, role) in JOBS.items():
        ss = analyse(DAY2, job, fam, variant)
        per_sample += ss
        rows.append(summarise(job, ss, role))
    for job in DAY1_REF:
        ss = analyse(DAY1, job, DAY1_FAM[job], 'day1_reference')
        per_sample += ss
        rows.append(summarise(job, ss, 'Day-1 reference (recomputed with identical code)'))
    write_tsv(os.path.join(OUT, 'af3_day2_per_job.tsv'), rows)
    pcols = ['job', 'day', 'sample', 'seed', 'family', 'variant', 'ranking_score', 'iptm_socket_tag', 'iptm_summary',
             'cls', 'parent_cls', 'ca_plddt', 'ligA', 'ligB', 'pos5_res', 'pos5_O_ca', 'pos7_res', 'pos7_OE_ca',
             'pos7_NZ_ca', 'pos5_phi', 'pos5_psi', 'pos6_phi', 'pos6_psi', 'pos5_sidechain_contacts',
             'pos5_sidechain_N_ca', 'n_hb', 'n_hb_35', 'hb_pairs', 'ipae_whole', 'core_label', 'ipae_core',
             'parent_core', 'ipae_parent_core', 'plddt_parent_core', 'ipae_tail', 'plddt_tail', 'rev_core',
             'ipae_rev_core', 'tag_plddt', 'socket_plddt', 'b20_res', 'b20_contacts', 'b20_contact_list', 'b20_plddt',
             'clash_pairs_lt2', 'min_interchain_dist', 'clash_pairs', 'disulfide_sg', 'has_clash_flag']
    with open(os.path.join(OUT, 'af3_day2_per_sample.tsv'), 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(pcols)
        for s in per_sample:
            out = []
            for c in pcols:
                v = s.get(c)
                if isinstance(v, float):
                    v = f"{v:.3f}" if ('ipae' in c or c == 'ranking_score') else f"{v:.2f}"
                elif isinstance(v, bool):
                    v = str(v)
                elif isinstance(v, int) and c in ('n_hb', 'n_hb_35'):
                    v = str(v)
                out.append('' if v is None else v)
            w.writerow(out)
    print(f"{len(rows)} jobs, {len(per_sample)} samples -> {OUT}")


if __name__ == '__main__':
    main()
