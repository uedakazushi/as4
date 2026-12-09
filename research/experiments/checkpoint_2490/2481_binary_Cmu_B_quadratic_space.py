"""GF fixed-matrix discovery at the exceptional B-witness factor A=0."""
import json,time,itertools,sys
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mpoly_ctx,nmod_mat
data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());parameter=s.Symbol('t');polys=[[s.Poly(s.sympify(c,locals={'t':parameter}),parameter,domain=s.QQ)for c in row]for row in data['kernel_record']['kernel']]
from scalar_quarter_fixed_projection_kernel import PAIRS
p=1009;fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3];start=time.monotonic();results=[]
for name,tp in [('control_t3',3),('exception_Cmu',226)]:
 T=tp*tp%p;A=(T*T-25*T+36)%p;B=(T*T-23*T+40)%p;cx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)),p,ordering='lex');v=cx.gens();C=[[cx.constant(0)for j in range(12)]for i in range(12)]
 for row,(i,j)in zip(polys,PAIRS):
  q=cx.constant(0)
  for k,poly in enumerate(row):
   co=sum(int(a.p)*pow(int(a.q),-1,p)*pow(tp,int(m[0]),p)for m,a in poly.terms())%p
   if co:q+=v[k]*co
  C[i][j]=q;C[j][i]=-q
 from functools import lru_cache
 @lru_cache(None)
 def pf(ix):
  if not ix:return cx.constant(1)
  out=cx.constant(0)
  for j in range(1,len(ix)):
   term=C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]);out=out-term if j%2==0 else out+term
  return out
 P=pf(tuple(range(6)));D=3*v[1]+2*v[8];ell=2*v[8]-v[1];LB=4*v[2]+v[9]*(4*(T-6)%p)+D*(tp*(T-6)%p)
 quad=[LB*v[2],LB*v[9],v[9]**2*(16*A%p)+v[9]*D*(8*tp*B%p)+D**2*((T-1)*(T*T-20*T+28)%p),ell**2*(2*A%p)-D**2*((T-4)*(T*T-8*T+10)%p)-v[9]*D*(4*tp*(T-4)*(T-8)%p)]
 bmons=[(i,j)for i,j in itertools.combinations_with_replacement([1,2,8,9],2)];target=[P*q for q in quad]+[P*v[i]*v[j]for i,j in bmons];sources=[]
 for ix in itertools.combinations(range(12),8):
  q=pf(ix)
  if not q:continue
  char=sum(fw[j]for j in ix)%3
  for j in range(12):
   if(char+vc[j])%3==1:sources.append(q*v[j])
 dd=[q.to_dict()for q in sources];td=[q.to_dict()for q in target];mons=sorted({m for q in dd+td for m in q});mi={m:j for j,m in enumerate(mons)}
 def row(q):
  out=[0]*len(mons)
  for m,c in q.items():out[mi[m]]=int(c)
  return out
 E,rank=nmod_mat([row(q)for q in dd],p).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];tt=[row(q)for q in td];coef=nmod_mat([[q[j]for j in cc]+[0]*(E.nrows()-rank)for q in tt],p);rem=nmod_mat(tt,p)-coef*E;members=[not any(rem[k,j]for j in range(rem.ncols()))for k in range(4)]
 if name=='control_t3':assert all(members)
 NN,nul=nmod_mat([[int(rem[4+k,j])for k in range(10)]for j in range(rem.ncols())],p).nullspace();vectors=[[int(NN[k,j])for k in range(10)]for j in range(nul)]
 print('GF_ONLY_PURE_B_QUADRATIC_SPACE',name,'DIM',nul,'BASIS',vectors,flush=True)
 rec={'case':name,'parameter_mod_p':tp,'T_mod_p':T,'source_polynomials':len(sources),'monomials':len(mons),'rank':rank,'P_times_B_quadrics_members':members,'pure_B_quadratic_monomials':bmons,'pure_B_quadratic_kernel_dimension':nul,'pure_B_quadratic_kernel_vectors':vectors};results.append(rec);print('GF_ONLY_B_NECESSITY_FIXED_MATRIX',rec,'SECONDS',time.monotonic()-start,flush=True)
Path('work/2481_binary_Cmu_B_quadratic_space.json').write_text(json.dumps({'scope':'GF DISCOVERY ONLY, no characteristiczero necessity or candidate classification','prime':p,'results':results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')

S0=[pf(ix)for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3==2];target0=P*LB;dic=[q.to_dict()for q in S0+[target0]];mon0=sorted({m for q in dic for m in q});lookup0={m:j for j,m in enumerate(mon0)}
def row0(q):
 out=[0]*len(mon0)
 for m,c in q.items():out[lookup0[m]]=int(c)
 return out
R0,rank0=nmod_mat([row0(q)for q in dic[:-1]],p).rref();col0=[next(j for j in range(R0.ncols())if R0[k,j])for k in range(rank0)];tr0=row0(dic[-1]);rem0=nmod_mat([tr0],p)-nmod_mat([[tr0[j]for j in col0]+[0]*(len(S0)-rank0)],p)*R0;member0=all(not c for row in rem0.tolist()for c in row);print('GF_ONLY_DIRECT_P_LB_MEMBER',member0,'RANK',rank0,'MONOMS',len(mon0),flush=True)
Path('work/2481_binary_Cmu_direct_PLB_probe.json').write_text(json.dumps({'scope':'GFONLYfixedCmuoriginal165Pfconstantspan P*LB membership','prime':p,'t':tp,'rank':rank0,'monomials':len(mon0),'P_LB_member':member0},indent=2)+'\n')
