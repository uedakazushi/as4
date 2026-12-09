import sys,json,itertools,re,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,nmod_mpoly_ctx
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_nonreduced_211_cas import replay
rec=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json'));tt=3;TT=tt*tt;A=TT*TT-25*TT+36;B=TT*TT-23*TT+40;Delta=(TT-4)*(4*TT-7);prime=1000000007;chosen=None
for j in range(60):
 prime=int(s.nextprime(prime));hs=s.sqrt_mod(Delta,prime,all_roots=True)
 for eta in hs:
  mu=(-tt*B+6*int(eta))*pow(4*A%prime,-1,prime)%prime;S=(TT-4)*(TT*TT-8*TT+10+4*tt*(TT-8)*mu)*pow(2*A%prime,-1,prime)%prime;rs=s.sqrt_mod(S,prime,all_roots=True)
  if rs and S:chosen=(prime,int(eta),mu,int(rs[0]));break
 if chosen:break
assert chosen;prime,eta,mu,rr=chosen;fieldbasis=[1,mu,rr,mu*rr%prime];T=s.Symbol('T');t=s.Symbol('t',real=True)
def md(q):
 q=s.Rational(q);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
def fn(label,coeff):
 par=[1,0,1,0]if label in rec['odd_labels']else[0,1,0,1];return sum(md(s.sympify(c,locals={'T':T}).subs(T,TT))*pow(tt,power,prime)*bb for c,power,bb in zip(coeff,par,fieldbasis))%prime
Fs={j:fn('v'+str(j),rec['old_coefficients']['v'+str(j)])for j in [0,4,7]};Gs={j:fn('v'+str(j)+'Z',rec['natural_coefficients']['v'+str(j)+'Z'])for j in [3,5,6,10]};ff=fn('Z3',rec['natural_coefficients']['Z3scaled']);assert ff and Gs[10]
Bval={1:(1-rr)*pow(4,-1,prime)%prime,2:-(TT-6)*(mu+tt*pow(4,-1,prime))%prime,8:(3*rr+1)*pow(8,-1,prime)%prime,9:mu};remaining=[0,3,4,5,6,7,10,11];loc={j:i for i,j in enumerate(remaining)};ctx=nmod_mpoly_ctx.get(tuple('x'+str(i)for i in range(8)),prime,ordering='lex');xx=ctx.gens();C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for row,(i,j)in zip(rec['kernel_record']['kernel'],PAIRS):
 q=ctx.constant(0)
 for k,co in enumerate(row):
  co=md(s.sympify(co,locals={'t':t}).subs(t,tt))
  if co:q+=co*(xx[loc[k]]if k in loc else ctx.constant(Bval[k]))
 C[i][j]=q;C[j][i]=-q
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
sources=[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)));targets=[xx[loc[j]]-Fs[j]*xx[loc[11]]for j in [0,4,7]]+[xx[loc[j]]-(Gs[j]*pow(Gs[10],-1,prime)%prime)*xx[loc[10]]for j in [3,5,6]]+[xx[loc[11]]*xx[loc[10]]-Gs[10],xx[loc[11]]**3-ff];targets=[P*q for q in targets[:6]];mons=sorted({m for q in sources+targets for m in q.to_dict()});mi={m:j for j,m in enumerate(mons)}
def row(q):
 out=[0]*len(mons)
 for m,c in q.to_dict().items():out[mi[m]]=int(c)
 return out
E,rank=nmod_mat([row(q)for q in sources],prime).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];ttrows=[row(q)for q in targets];coef=nmod_mat([[r[j]for j in cc]+[0]*(E.nrows()-rank)for r in ttrows],prime);rem=nmod_mat(ttrows,prime)-coef*E;members=[not any(rem[k,j]for j in range(rem.ncols()))for k in range(len(targets))];print('B_FIXED_FIELD',chosen,'PFAFFIAN_ROWSPACE',rank,len(mons),'TARGET_MEMBERS',members,flush=True)
fmt=lambda q:re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',str(q).replace('**','^'));source='ring r='+str(prime)+',('+','.join('x'+str(i)for i in range(8))+',h),dp;ideal I='+','.join(fmt(q)for q in sources)+';ideal G=std(I);print("UNSATURATED_DIM_LENGTH");print(dim(G));print(vdim(G));ideal J=I+ideal(h*('+fmt(P)+')-1);ideal H=std(J);print("SATURATED_DIM_LENGTH");print(dim(H));print(vdim(H));print("FIXED_B_PFAFFIAN_PROBE_DISCOVERY_PASS");quit;\n'
try:
 out=replay(source,'binary_fixed_B_Plinear_probe','scalar_quarter_Kronecker_samples_discovery','FIXED_B_PFAFFIAN_PROBE_DISCOVERY_PASS',timeout=20,return_stdout=True);print(out['stdout'],flush=True)
except Exception as e:out={'scope':'UNRESOLVED','reason':str(e)[-3000:]};print(out,flush=True)
Path('work/2365_binary_fixed_B_Plinear_probe.json').write_text(json.dumps({'scope':'FINITEFIELD_DISCOVERY_ONLY','embedding':chosen,'rank':rank,'members':members,'CAS':out},indent=2)+'\n')
