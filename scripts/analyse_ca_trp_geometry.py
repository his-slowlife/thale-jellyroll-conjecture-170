import sys, glob, json, os
import numpy as np
AA3={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
ONE=dict(zip(sorted(AA3),'ACDEFGHIKLMNPQRSTVWY'))
def parse(cif):
    at=[]
    for l in open(cif):
        if not l.startswith(('ATOM','HETATM')): continue
        p=l.split()
        at.append(dict(atom=p[3],comp=p[5],ch=p[6],seq=int(p[15]),xyz=np.array([float(p[10]),float(p[11]),float(p[12])]),b=float(p[14])))
    return at
def best_cif(d):
    confs=sorted(glob.glob(f'{d}/*summary_confidences_*.json'))
    b=max(confs,key=lambda s: json.load(open(s))['ranking_score'])
    i=b.rsplit('_',1)[1].split('.')[0]
    return glob.glob(f'{d}/*model_{i}.cif')[0]
def report(d):
    at=parse(best_cif(d))
    ca=[a for a in at if a['comp']=='CA' and a['atom']=='CA' and a['ch'] not in {x['ch'] for x in at if x['comp'] in AA3}]
    if not ca:
        ca=[a for a in at if a['comp']=='CA' and a['atom']=='CA']
        prot_ch={x['ch'] for x in at if x['comp'] in AA3}
        ca=[a for a in ca if a['ch'] not in prot_ch]
    out={'job':d,'ca':None,'lig_tag':[],'lig_sock':[]}
    chs=sorted({a['ch'] for a in at if a['comp'] in AA3}); A,B=chs[0],chs[1]
    if ca:
        c=ca[0]; out['ca']=c['b']
        for a in at:
            if a is c or a['comp']=='CA': continue
            if a['atom'][0] not in 'ON': continue
            dist=np.linalg.norm(a['xyz']-c['xyz'])
            if dist<=3.2:
                tag=f"{a['ch']}:{ONE.get(a['comp'],a['comp'])}{a['seq']}:{a['atom']} {dist:.2f}"
                (out['lig_tag'] if a['ch']==B else out['lig_sock']).append(tag)
    # Trp of tag chain
    trps=[a for a in at if a['ch']==B and a['comp']=='TRP' and a['atom']=='CZ2']
    tw=[]
    for w in trps:
        n=sum(1 for a in at if a['ch']==A and np.linalg.norm(a['xyz']-w['xyz'])<=6.0)
        tw.append(f"W{w['seq']} pLDDT {w['b']:.1f} контактов {n}")
    out['trp']=tw
    return out
for d in sys.argv[1:]:
    r=report(d)
    print(f"--- {r['job']}  CA pLDDT {r['ca']}")
    print(f"    лиганды от тага:    {r['lig_tag'] or 'НЕТ'}")
    print(f"    лиганды от розетки: {r['lig_sock'] or 'НЕТ'}")
    if r['trp']: print(f"    Trp тага: {r['trp']}")
