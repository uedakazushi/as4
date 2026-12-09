import sys,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
r=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in r['kernel']]);d=native_pfaffians(N[:,[0,3,4,5,6,7,10,11]],(t,),());ctx=d['context'];gen=ctx.gens();P=d['SS'];sources=[p for ix,p in d['sources']];targets=[P*gen[j]for j in range(8)];p=1000000007

def ev(q):
 out={}
 for mon,c in q.to_dict().items():out[mon[:8]]=(out.get(mon[:8],0)+int(c.numerator)*pow(int(c.denominator)%p,-1,p)*pow(3,mon[8],p))%p
 return{m:c for m,c in out.items()if c}
ss=[ev(q)for q in sources];ts=[ev(q)for q in targets];mons=sorted({m for q in ss+ts for m in q});mi={m:j for j,m in enumerate(mons)}
def row(q):
 a=[0]*len(mons)
 for m,c in q.items():a[mi[m]]=c
 return a
E,rank=nmod_mat([row(q)for q in ss],p).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(q)for q in ts];coef=nmod_mat([[rr[j]for j in cc]+[0]*(E.nrows()-rank)for rr in TT],p);R=nmod_mat(TT,p)-coef*E;members=[not any(R[k,j]for j in range(R.ncols()))for k in range(8)];print('BZERO_FIXED_t3_DEGREE4_P_LINEAR_MEMBERS',members,'RANK',rank,flush=True);Path('work/2362_Bzero_degree4_probe.json').write_text(json.dumps({'scope':'GF_ONLY','rank':rank,'members':members},indent=2)+'\n')
