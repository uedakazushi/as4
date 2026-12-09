import sys,json,itertools,re,time,os
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,fmpq
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
D=int(os.environ.get('BINARY_POLY_COEFFICIENT_DEGREE','3'));prime=1009;start=time.monotonic();rec=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);native=native_pfaffians(N,(t,),());ctx=native['context'];gens=ctx.gens();P=native['SS'];v=s.symbols('v:12');T=t*t;A=T*T-25*T+36;B=T*T-23*T+40;DD=3*v[1]+2*v[8];ell=-v[1]+2*v[8];LL=4*v[2]+4*(T-6)*v[9]+t*(T-6)*DD;qq=[LL*v[2],LL*v[9],16*A*v[9]**2+8*t*B*v[9]*DD+(T-1)*(T*T-20*T+28)*DD**2,2*A*ell**2-(T-4)*((T*T-8*T+10)*DD**2+4*t*(T-8)*v[9]*DD)]
def nativeq(expr):return ctx.from_dict({tuple(map(int,mon)):fmpq(int(c.p),int(c.q))for mon,c in s.Poly(s.expand(expr),*v,t,domain=s.QQ).terms()})
base_targets=[P*nativeq(q)for q in qq];G=int(os.environ.get('BINARY_PARAM_MULTIPLIER_DEGREE','1'));targets=[q*gens[12]**(2*k)for q in base_targets for k in range(G+1)];fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3];raw={}
for ix,pp in native['sources']:
 if not pp:continue
 weight=sum(fw[j]for j in ix)%6
 for j in range(12):
  char=(weight+vc[j])%6
  if char%3!=1:continue
  q=pp*gens[j];q=q/next(iter(q.to_dict().values()));key=str(q)
  if key not in raw:raw[key]=(q,char,ix,j)
base=list(raw.values());sources=[];labels=[]
for n,(q,char,ix,j)in enumerate(base):
 parity=0 if char==1 else 1
 for power in range(parity,D+1,2):sources.append(q*gens[12]**power);labels.append([n,power])
mons=sorted({m for p in sources+targets for m in p.to_dict()});mi={m:j for j,m in enumerate(mons)};source_dicts=[p.to_dict()for p in sources]
print('POLYNOMIAL_MODULE_MATRIX','D',D,'BASE',len(base),'ROWS',len(sources),'COLS',len(mons),'MEMORY_MB',len(sources)*len(mons)*8/1e6,'SECONDS',time.monotonic()-start,flush=True)
def row(dd):
 out=[0]*len(mons)
 for mon,c in dd.items():out[mi[mon]]=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
 return out
M=nmod_mat([row(dd)for dd in source_dicts],prime);print('MATRIX_BUILT',time.monotonic()-start,flush=True);E,rank=M.rref();del M;piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(p.to_dict())for p in targets];coef=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);REM=nmod_mat(TT,prime)-coef*E;members=[not any(REM[k,j]for j in range(REM.ncols()))for k in range(len(targets))];print('POLY_MODULE_GF_RESULT','D',D,'RANK',rank,'MEMBERS',members,'SECONDS',time.monotonic()-start,flush=True)
S=nmod_mat([[int(REM[a*(G+1)+k,j])for k in range(G+1)]for a in range(4)for j in range(REM.ncols())],prime);ZZ,kk=S.nullspace();multipliers=[[int(ZZ[j,k])for j in range(G+1)]for k in range(kk)];print('COMMON_PARAMETER_MULTIPLIERS',multipliers,'SECONDS',time.monotonic()-start,flush=True)
report={'scope':'GF_DISCOVERY_ONLY_NO_QQ_IDENTITY','degree_bound':D,'prime':prime,'base_sources':len(base),'source_rows':len(sources),'monomial_columns':len(mons),'rank_mod_prime':rank,'targets_members_mod_prime':members,'multiplier_degree':G,'common_multipliers_mod_prime':multipliers,'elapsed_seconds':time.monotonic()-start};Path('work/2353_binary_polynomial_module_D'+str(D)+'.json').write_text(json.dumps(report,indent=2)+'\n')
