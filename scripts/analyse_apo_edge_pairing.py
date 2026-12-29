import sys,glob,json,math,collections
d=sys.argv[1]; best=None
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
        if p[3]=='N': N[seq]=(float(p[10]),float(p[11]),float(p[12]))
        if p[3]=='O': O[seq]=(float(p[10]),float(p[11]),float(p[12]))
pairs=[]
for i in N:
    for j in O:
        if abs(i-j)<3: continue
        if math.dist(N[i],O[j])<=3.3: pairs.append((i,j,round(math.dist(N[i],O[j]),2)))
A,B=int(sys.argv[2]),int(sys.argv[3])
edge=[p for p in pairs if A<=p[0]<=B or A<=p[1]<=B]
print(cif.split('/')[-1])
print('  H-связи остова с остатками 184-196:', sorted(edge))
