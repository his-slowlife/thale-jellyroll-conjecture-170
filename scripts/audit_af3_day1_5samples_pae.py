#!/usr/bin/env python3
"""Day-1 AlphaFold Server audit over ALL 5 samples (model_0..4) + PAE, all 29 jobs.

Every number is computed directly from the mmCIF / full_data JSON files.

Definitions
-----------
* Ca2+ ligands: protein heavy atoms with element O, N or S at distance < 3.2 A from the CA ion.
* Canonical tag site: motif IF.D.FE (covers IFIDGFE / IFSDGFE / IFHDAFE) in chain B.
  pos-7 = the motif's terminal E; pos-5 = two residues before it (G in GxE, A in AxE).
  If the motif is absent (scrambles / reversed tags) the canonical site is undefined and any
  tag ligand makes the sample NON_CANONICAL.
* Classes (per sample):
    NO_CA          no Ca ion in the job
    A_ONLY         only socket (chain A) ligands
    B_ONLY         only tag (chain B) ligands
    NO_LIGAND      Ca present but no ligand < 3.2 A
    FULL_BRIDGE    socket ligands + tag pos-5 backbone O + tag pos-7 E:OE1/OE2
    HALF_BRIDGE    socket ligands + exactly one of (tag pos-5 O, tag pos-7 E:OE1/OE2)
    NON_CANONICAL  socket ligands + tag ligands, but neither canonical ligand
                   (e.g. B:D8 side chain in P2_SCR3)
  any_bridge = FULL_BRIDGE + HALF_BRIDGE.
* Residue pLDDT = mean B_iso over all heavy atoms of the residue (matches the earlier
  day-1 report values, e.g. XM2 W20 42.1).
* Inter-chain backbone H-bonds: backbone N...O <= 3.3 A, both directions, exactly as
  scripts/analyse_interchain_hbonds.py (the task text said 3.5 A, but the repo script
  uses 3.3 A; both are reported, 3.3 A is the comparable one).
* ipAE(S) for a set S of chain-B tokens = 0.5*(mean PAE[A,S] + mean PAE[S,A]).
* std = sample standard deviation (ddof=1).

Usage: python3 audit_af3_day1_5samples_pae.py [unzipped_folds_dir] [out_dir]
"""
import csv, glob, json, os, re, sys
import numpy as np

ZIP_DIR = sys.argv[1] if len(sys.argv) > 1 else "/workspace/af3_5s_pae"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else "/workspace/thale-jellyroll-conjecture-170/audit/af3_server_day1"

AA3 = {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
ONE = dict(zip(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'], 'ARNDCQEGHILKMFPSTWYV'))
TRP_RING = {'CG','CD1','CD2','NE1','CE2','CE3','CZ2','CZ3','CH2'}
CA_CUT = 3.2
HB_CUT = 3.3
HB_CUT_ALT = 3.5
CONTACT_CUT = 4.5


def parse_cif(path):
    cols, at = [], []
    for l in open(path):
        if l.startswith('_atom_site.'):
            cols.append(l.strip().split('.')[1]); continue
        if l.startswith(('ATOM', 'HETATM')) and cols:
            r = dict(zip(cols, l.split()))
            at.append(dict(atom=r['label_atom_id'], el=r['type_symbol'], comp=r['label_comp_id'],
                           chain=r['label_asym_id'], seq=r['label_seq_id'],
                           xyz=np.array([float(r['Cartn_x']), float(r['Cartn_y']), float(r['Cartn_z'])]),
                           b=float(r['B_iso_or_equiv'])))
    return at


def xyz(atoms):
    return np.array([a['xyz'] for a in atoms]) if atoms else np.zeros((0, 3))


def min_dist(a, b):
    if not a or not b:
        return None
    return float(np.min(np.linalg.norm(xyz(a)[:, None, :] - xyz(b)[None, :, :], axis=-1)))


def res_plddt(at, ch, seq):
    v = [a['b'] for a in at if a['chain'] == ch and a['seq'] == str(seq) and a['comp'] in AA3]
    return float(np.mean(v)) if v else None


def chain_seq(at, ch):
    seen = {}
    for a in at:
        if a['chain'] == ch and a['comp'] in AA3:
            seen[int(a['seq'])] = ONE[a['comp']]
    return ''.join(seen[k] for k in sorted(seen))


def hbonds(at, cut):
    prot = [a for a in at if a['comp'] in AA3]
    hb = []
    for c1, c2 in (('A', 'B'), ('B', 'A')):
        Ns = [a for a in prot if a['chain'] == c1 and a['atom'] == 'N']
        Os = [a for a in prot if a['chain'] == c2 and a['atom'] == 'O']
        for n in Ns:
            for o in Os:
                d = float(np.linalg.norm(n['xyz'] - o['xyz']))
                if d <= cut:
                    hb.append((c1, int(n['seq']), c2, int(o['seq']), d))
    return hb


def ca_class(at, motif):
    ions = [a for a in at if a['comp'] == 'CA' and a['el'] == 'CA']
    if not ions:
        return dict(cls='NO_CA', ca_plddt=None, ligA='', ligB='', n_ca=0)
    assert len(ions) == 1, f'{len(ions)} Ca ions'
    ion = ions[0]
    ligA, ligB = [], []
    for a in at:
        if a['comp'] not in AA3 or a['el'] not in ('O', 'N', 'S'):
            continue
        d = float(np.linalg.norm(a['xyz'] - ion['xyz']))
        if d < CA_CUT:
            (ligA if a['chain'] == 'A' else ligB).append((int(a['seq']), a['comp'], a['atom'], d))
    ligA.sort(key=lambda t: t[3]); ligB.sort(key=lambda t: t[3])
    if ligA and not ligB:
        cls = 'A_ONLY'
    elif ligB and not ligA:
        cls = 'B_ONLY'
    elif not ligA and not ligB:
        cls = 'NO_LIGAND'
    else:
        has_o = has_e = False
        if motif is not None:
            p5, p7 = motif + 5, motif + 7  # 1-based residue numbers
            has_o = any(s == p5 and atom == 'O' for s, c, atom, d in ligB)
            has_e = any(s == p7 and c == 'GLU' and atom in ('OE1', 'OE2') for s, c, atom, d in ligB)
        cls = 'FULL_BRIDGE' if (has_o and has_e) else 'HALF_BRIDGE' if (has_o or has_e) else 'NON_CANONICAL'
    fmt = lambda L: ';'.join(f"{s}:{ONE.get(c, c)}:{atom}:{d:.2f}" for s, c, atom, d in L)
    return dict(cls=cls, ca_plddt=ion['b'], ligA=fmt(ligA), ligB=fmt(ligB), n_ca=1)


def ipae(pae, idxA, idxS):
    if len(idxS) == 0:
        return None
    ab = pae[np.ix_(idxA, idxS)].mean()
    ba = pae[np.ix_(idxS, idxA)].mean()
    return float(0.5 * (ab + ba))


def ms(v):
    v = [x for x in v if x is not None]
    if not v:
        return None, None
    return float(np.mean(v)), (float(np.std(v, ddof=1)) if len(v) > 1 else 0.0)


def r2(x, n=2):
    return '' if x is None else f"{x:.{n}f}"


def main():
    jobs = sorted(d for d in os.listdir(ZIP_DIR) if d.startswith('c170_') and os.path.isdir(os.path.join(ZIP_DIR, d)))
    rows, per_sample = [], []
    for job in jobs:
        d = os.path.join(ZIP_DIR, job)
        samples = []
        for k in range(5):
            cif = glob.glob(f"{d}/*_model_{k}.cif")[0]
            fd = json.load(open(glob.glob(f"{d}/*_full_data_{k}.json")[0]))
            sc = json.load(open(glob.glob(f"{d}/*_summary_confidences_{k}.json")[0]))
            at = parse_cif(cif)
            seqA, seqB = chain_seq(at, 'A'), chain_seq(at, 'B')
            m = re.search(r'IF.D.FE', seqB)
            motif = m.start() if m else None  # 0-based
            s = dict(job=job, sample=k, ranking_score=sc['ranking_score'], iptm=sc.get('iptm'),
                     seqA=seqA, seqB=seqB, motif=motif)
            s.update(ca_class(at, motif))
            hb = hbonds(at, HB_CUT)
            s['n_hb'] = len(hb)
            s['n_hb_35'] = len(hbonds(at, HB_CUT_ALT))
            s['hb_pairs'] = ';'.join(f"{c1}{i}-{c2}{j}" for c1, i, c2, j, _ in hb)
            b20 = [a for a in at if a['chain'] == 'B' and a['seq'] == '20' and a['comp'] == 'TRP']
            s['has_w20'] = bool(b20)
            if b20:
                A_at = [a for a in at if a['chain'] == 'A' and a['comp'] in AA3]
                D = np.linalg.norm(xyz(b20)[:, None, :] - xyz(A_at)[None, :, :], axis=-1)
                s['w20_contacts'] = int(len({int(A_at[j]['seq']) for j in np.where(D < CONTACT_CUT)[1]}))
                s['w20_plddt'] = res_plddt(at, 'B', 20)
                a6 = [a for a in at if a['chain'] == 'A' and a['seq'] == '6' and a['comp'] == 'TRP']
                if a6:
                    s['w6_plddt'] = res_plddt(at, 'A', 6)
                    s['w6_w20_ring'] = min_dist([a for a in a6 if a['atom'] in TRP_RING],
                                                [a for a in b20 if a['atom'] in TRP_RING])
                else:
                    s['w6_plddt'] = s['w6_w20_ring'] = None
            c1 = [a for a in at if a['chain'] == 'A' and a['seq'] == '1' and a['atom'] == 'SG' and a['comp'] == 'CYS']
            ss = None
            for other in ('31', '33'):
                c2 = [a for a in at if a['chain'] == 'A' and a['seq'] == other and a['atom'] == 'SG' and a['comp'] == 'CYS']
                if c1 and c2:
                    ss = (f"C1-C{other}", float(np.linalg.norm(c1[0]['xyz'] - c2[0]['xyz'])))
            s['ss'] = ss
            pae = np.array(fd['pae'], dtype=float)
            tc = np.array(fd['token_chain_ids']); tr = np.array(fd['token_res_ids'], dtype=int)
            assert pae.shape == (len(tc), len(tc))
            idxA = np.where(tc == 'A')[0]; idxB = np.where(tc == 'B')[0]
            s['ipae_whole'] = ipae(pae, idxA, idxB)
            if motif is not None:
                core_res = list(range(motif + 1, motif + 8))
                s['core_label'] = f"{seqB[motif:motif+7]}@{motif+1}-{motif+7}"
                s['ipae_core'] = ipae(pae, idxA, idxB[np.isin(tr[idxB], core_res)])
                s['core_is_min_window'] = False
            else:
                best = None
                for st in range(1, len(seqB) - 7 + 2):
                    win = list(range(st, st + 7))
                    v = ipae(pae, idxA, idxB[np.isin(tr[idxB], win)])
                    if best is None or v < best[0]:
                        best = (v, st)
                s['ipae_core'] = best[0]
                s['core_label'] = f"minwin:{seqB[best[1]-1:best[1]+6]}@{best[1]}-{best[1]+6}"
                s['core_is_min_window'] = True
            if len(seqB) == 25 and seqB[6:13] == 'IFSDGFE':
                s['ipae_p3core'] = ipae(pae, idxA, idxB[np.isin(tr[idxB], list(range(7, 14)))])
                s['ipae_tail'] = ipae(pae, idxA, idxB[np.isin(tr[idxB], list(range(14, 26)))])
                s['plddt_p3core'] = float(np.mean([res_plddt(at, 'B', r) for r in range(7, 14)]))
                s['plddt_tail'] = float(np.mean([res_plddt(at, 'B', r) for r in range(14, 26)]))
            else:
                s['ipae_p3core'] = s['ipae_tail'] = s['plddt_p3core'] = s['plddt_tail'] = None
            s['tag_plddt'] = float(np.mean([res_plddt(at, 'B', r) for r in range(1, len(seqB) + 1)]))
            samples.append(s)
            per_sample.append(s)

        s0 = samples[0]
        row = dict(job=job, socket_len=len(s0['seqA']), tag_seq=s0['seqB'], tag_len=len(s0['seqB']),
                   motif=s0['core_label'] if not s0['core_is_min_window'] else 'none',
                   best_sample_by_ranking=max(range(5), key=lambda k: samples[k]['ranking_score']))
        cls = [s['cls'] for s in samples]
        row['ca_classes_0to4'] = ','.join(cls)
        row['full_bridge_count'] = f"{cls.count('FULL_BRIDGE')}/5"
        row['half_bridge_count'] = f"{cls.count('HALF_BRIDGE')}/5"
        row['noncanonical_count'] = f"{cls.count('NON_CANONICAL')}/5"
        row['any_bridge_count'] = f"{cls.count('FULL_BRIDGE') + cls.count('HALF_BRIDGE')}/5"
        row['a_only_count'] = f"{cls.count('A_ONLY')}/5"
        row['b_only_count'] = f"{cls.count('B_ONLY')}/5"
        mu, sd = ms([s['ca_plddt'] for s in samples])
        row['ca_plddt_mean'] = r2(mu); row['ca_plddt_std'] = r2(sd)
        row['ca_plddt_0to4'] = ','.join(r2(s['ca_plddt']) for s in samples)
        row['ca_ligB_0to4'] = ' | '.join(s['ligB'] or '-' for s in samples)
        row['ca_ligA_0to4'] = ' | '.join(s['ligA'] or '-' for s in samples)
        row['hb_3.3_0to4'] = ','.join(str(s['n_hb']) for s in samples)
        mu, sd = ms([s['n_hb'] for s in samples]); row['hb_3.3_mean'] = r2(mu); row['hb_3.3_std'] = r2(sd)
        row['hb_3.5_0to4'] = ','.join(str(s['n_hb_35']) for s in samples)
        row['iptm_0to4'] = ','.join(r2(s['iptm']) for s in samples)
        row['tag_plddt_mean'] = r2(ms([s['tag_plddt'] for s in samples])[0], 1)
        for key in ('ipae_whole', 'ipae_core'):
            mu, sd = ms([s[key] for s in samples])
            row[key + '_mean'] = r2(mu); row[key + '_std'] = r2(sd)
            row[key + '_0to4'] = ','.join(r2(s[key]) for s in samples)
        row['core_window_0to4'] = ','.join(s['core_label'] for s in samples)
        for key in ('ipae_p3core', 'ipae_tail', 'plddt_p3core', 'plddt_tail'):
            mu, sd = ms([s[key] for s in samples])
            row[key + '_mean'] = r2(mu); row[key + '_std'] = r2(sd)
            row[key + '_0to4'] = ','.join(r2(s[key]) for s in samples)
        if s0['ss']:
            row['disulfide'] = s0['ss'][0]
            row['disulfide_0to4'] = ','.join(r2(s['ss'][1]) for s in samples)
        if s0['has_w20']:
            c = [s['w20_contacts'] for s in samples]
            row['w20_contacts_0to4'] = ','.join(map(str, c))
            row['w20_contacts_min_med_max'] = f"{min(c)}/{np.median(c):g}/{max(c)}"
            mu, sd = ms([s['w20_plddt'] for s in samples]); row['w20_plddt_mean'] = r2(mu, 1); row['w20_plddt_std'] = r2(sd, 1)
            row['w20_plddt_0to4'] = ','.join(r2(s['w20_plddt'], 1) for s in samples)
            if s0['w6_plddt'] is not None:
                mu, sd = ms([s['w6_plddt'] for s in samples]); row['w6_plddt_mean'] = r2(mu, 1)
                rr = [s['w6_w20_ring'] for s in samples]
                row['w6_w20_ring_min_0to4'] = ','.join(r2(x) for x in rr)
                row['w6_w20_ring_min_over5'] = r2(min(rr))
        rows.append(row)

    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, 'af3_day1_5samples_pae.tsv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, '') for k in cols})
    pcols = ['job', 'sample', 'ranking_score', 'iptm', 'cls', 'ca_plddt', 'ligA', 'ligB', 'n_hb', 'n_hb_35', 'hb_pairs',
             'ipae_whole', 'core_label', 'ipae_core', 'ipae_p3core', 'ipae_tail', 'plddt_p3core', 'plddt_tail', 'tag_plddt',
             'w20_contacts', 'w20_plddt', 'w6_plddt', 'w6_w20_ring', 'ss']
    with open(os.path.join(OUT_DIR, 'af3_day1_5samples_pae_per_sample.tsv'), 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(pcols)
        for s in per_sample:
            out = []
            for c in pcols:
                v = s.get(c)
                if c == 'ss':
                    v = '' if v is None else f"{v[0]}:{v[1]:.2f}"
                elif isinstance(v, float):
                    v = f"{v:.3f}" if c.startswith('ipae') or c == 'ranking_score' else f"{v:.2f}"
                out.append('' if v is None else v)
            w.writerow(out)
    print(f"{len(rows)} jobs, {len(per_sample)} samples written to {OUT_DIR}")


if __name__ == '__main__':
    main()
