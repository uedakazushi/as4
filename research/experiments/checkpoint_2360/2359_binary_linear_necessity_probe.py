import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,fmpq
from scalar_quarter_native_pfaffians import native_pfaffians
rec=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);d=native_pfaffians(N,(t,),());ctx=d['context'];P=d['SS'];v=s.symbols('v:12');lin=json.load(open('work/2357_binary_constructed_family_linear_relations.json'))['blocks'];targets=[]
for block in lin:
 expr=sum((s.sympify(c,locals={'t':t})*v[j]for j,c in zip(block['indices'],block['relations'][0])),s.Integer(0));q=ctx.from_dict({tuple(map(int,mon)):fmpq(int(c.p),int(c.q))for mon,c in s.Poly(expr,*v,t,domain=s.QQ).terms()});targets.append(P*q)
sources=[p for ix,p in d['sources']];prime=1000000007;tt=3
def ev(poly):
 out={}
 for mon,c in poly.to_dict().items():out[mon[:12]]=(out.get(mon[:12],0)+int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(tt,mon[12],prime))%prime
 return{m:c for m,c in out.items()if c}
ss=[ev(p)for p in sources];ts=[ev(p)for p in targets];mons=sorted({m for p in ss+ts for m in p});mi={m:j for j,m in enumerate(mons)}
def row(p):
 out=[0]*len(mons)
 for m,c in p.items():out[mi[m]]=c
 return out
E,rank=nmod_mat([row(p)for p in ss],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];rr=[row(p)for p in ts];coef=nmod_mat([[r[j]for j in piv]+[0]*(E.nrows()-rank)for r in rr],prime);REM=nmod_mat(rr,prime)-coef*E;members=[not any(REM[k,j]for j in range(REM.ncols()))for k in range(3)];print('FIXED_T3_DEGREE4_P_TIMES_THREE_LINEAR_TARGETS',members,'RANK',rank,flush=True);Path('work/2359_binary_linear_necessity_probe.json').write_text(json.dumps({'scope':'GF_FIXED_POINT_DISCOVERY_ONLY','t':tt,'rank':rank,'members':members},indent=2)+'\n')
