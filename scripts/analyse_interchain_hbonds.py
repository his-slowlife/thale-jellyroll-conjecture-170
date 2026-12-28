import sys, glob, json, os
import numpy as np

def parse(cif):
    at=[]
    for l in open(cif):
        if not l.startswith(('ATOM','HETATM')): continue
        p=l.split()
        at.append(dict(atom=p[3], comp=p[5], chain=p[6], seq=p[8], x=float(p[10]),y=float(p[11]),z=float(p[12]),b=float(p[14])))
    return at

AA3={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
ONE=dict(zip(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'],'ARNDCQEGHILKMFPSTWYV'))

def analyse(job, d):
    confs=sorted(glob.glob(f'{d}/*summary_confidences_*.json'))
    best=max(confs, key=lambda s: json.load(open(s))['ranking_score'])
    idx=best.rsplit('_',1)[1].split('.')[0]
    cif=glob.glob(f'{d}/*model_{idx}.cif')[0]
    at=parse(cif)
    prot=[a for a in at if a['comp'] in AA3]
    chains=sorted({a['chain'] for a in prot})
    A,B=chains[0],chains[1]
    def bb(ch,name):
        return [(int(a['seq']),np.array([a['x'],a['y'],a['z']]),a['comp'],a['b']) for a in prot if a['chain']==ch and a['atom']==name]
    hb=[]
    for ch1,ch2 in ((A,B),(B,A)):
        Ns=bb(ch1,'N'); Os=bb(ch2,'O')
        for ni,nv,nc,_ in Ns:
            for oi,ov,oc,_ in Os:
                dist=np.linalg.norm(nv-ov)
                if dist<=3.3:
                    hb.append((ch1,ni,ONE.get(nc,'X'),ch2,oi,ONE.get(oc,'X'),round(float(dist),2)))
    tag_plddt=[b for _,_,_,b in bb(B,'CA')]
    tagseq=''.join(ONE.get(c,'X') for _,_,c,_ in bb(B,'CA'))
    sock_res=sorted({(h[1] if h[0]==A else h[4]) for h in hb})
    tag_res=sorted({(h[1] if h[0]==B else h[4]) for h in hb})
    # orientation: correlation between paired indices
    pairs=[]
    for h in hb:
        s = h[1] if h[0]==A else h[4]
        t = h[1] if h[0]==B else h[4]
        pairs.append((s,t))
    ori='-'
    if len(pairs)>=3:
        s=np.array([p[0] for p in pairs]); t=np.array([p[1] for p in pairs])
        if s.std()>0 and t.std()>0:
            r=float(np.corrcoef(s,t)[0,1]); ori=('parallel' if r>0.3 else 'antiparallel' if r<-0.3 else 'mixed')+f' (r={r:.2f})'
    return dict(job=job, model=os.path.basename(cif), n_hb=len(hb), socket_res=sock_res, tag_res=tag_res,
                tag_len=len(tagseq), tag_seq=tagseq, orientation=ori,
                tag_plddt_mean=round(float(np.mean(tag_plddt)),1), hb=hb)

if __name__=='__main__':
    for job in sys.argv[1:]:
        r=analyse(job, job)
        print('='*70)
        print(f"{r['job']}  [{r['model']}]  таг {r['tag_seq']} (pLDDT {r['tag_plddt_mean']})")
        print(f"  межцепочечных H-связей остова: {r['n_hb']}   ориентация: {r['orientation']}")
        print(f"  остатки розетки: {r['socket_res']}")
        print(f"  остатки тага:    {r['tag_res']}")
        for h in r['hb']: print('   ', h)
