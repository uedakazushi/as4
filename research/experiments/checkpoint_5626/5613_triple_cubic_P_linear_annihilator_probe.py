from pathlib import Path
exec(Path('work/5595_triple_cubic_PL_modular_probe.py').read_text().split('mons=sorted')[0])
targets=[P*vv for vv in v];mons=sorted({ex[:12]for q in sources+targets for ex in q.monoms()});wh={ex:i for i,ex in enumerate(mons)};p=1009;at=3
for_r=[]
def ev(q):
 row=[0]*len(mons)
 for ex,c in q.to_dict().items():row[wh[ex[:12]]]=(row[wh[ex[:12]]]+int(c.numerator)*pow(int(c.denominator),-1,p)*pow(at,int(ex[12]),p))%p
 return row
A=nmod_mat([ev(q)for q in sources],p);B=nmod_mat([ev(q)for q in sources+targets],p);print('SOURCE_RANK',A.rank(),'AUGMENTED_ALL12_PV',B.rank(),'seconds',time.monotonic()-st,flush=True)
