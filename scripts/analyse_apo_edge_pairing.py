import sys,glob,json,math
d=sys.argv[1]; A,B=int(sys.argv[2]),int(sys.argv[3])
best=None
for f in glob.glob(d+'*summary_confidences_*.json'):
    s=json.load(open(f))
    if best is None or s['ranking_score']>best[0]: best=(s['ranking_score'],f)
cif=best[1].replace('summary_confidences','model').replace('.json','.cif')
N={};O={}
for line in open(cif):
    if line.startswith('ATOM'):
        p=line.split()
        try: seq=int(p[15])
        except: continue
        ch=p[6]
        if p[3]=='N': N[(ch,seq)]=(float(p[10]),float(p[11]),float(p[12]))
        if p[3]=='O': O[(ch,seq)]=(float(p[10]),float(p[11]),float(p[12]))
intra=[];inter=[]
for k,v in N.items():
    for k2,v2 in O.items():
        if k[0]==k2[0] and abs(k[1]-k2[1])<3: continue
        if math.dist(v,v2)<=3.3:
            rec=(k[0],k[1],k2[0],k2[1],round(math.dist(v,v2),2))
            if A<=k[1]<=B and k[0]=='A' or A<=k2[1]<=B and k2[0]=='A':
                (intra if k[0]==k2[0] else inter).append(rec)
print(cif.split('/')[-1])
print('  внутрицепочечные на крае A%d-%d:'%(A,B), sorted(set(intra)))
print('  межцепочечные на крае:', sorted(set(inter)))
