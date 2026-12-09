from pathlib import Path
exec(Path('work/5595_triple_cubic_PL_modular_probe.py').read_text().split('mons=sorted')[0])
p=1009;at=3;src3=[q*vv for q in Q for vv in v];dst3=[P];ms=sorted({ex[:12]for q in src3+dst3 for ex in q.monoms()});wh={ex:i for i,ex in enumerate(ms)}
def ev(q):
 r=[0]*len(ms)
 for ex,c in q.to_dict().items():r[wh[ex[:12]]]=(r[wh[ex[:12]]]+int(c.numerator)*pow(int(c.denominator),-1,p)*pow(at,int(ex[12]),p))%p
 return r
rows=[ev(q)for q in src3];print('DEGREE3_P_IN_Q_DISCOVERY',nmod_mat(rows,p).rank(),nmod_mat(rows+[ev(P)],p).rank(),time.monotonic()-st,flush=True)
