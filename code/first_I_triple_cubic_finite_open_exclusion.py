"""Exact original-candidate exclusion on a finite open triple-cubic curve.

The large witness is checked by every original polynomial coefficient.
Rational interpolation and modular reconstruction are proposal mechanisms;
neither is used as a proof step by this verifier.
"""
from pathlib import Path
import json,time,itertools,functools,math
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_triple_cubic_t3_exclusion import fresh_triple_curve_cyclic_kernel

def build_triple_tau_original_model(root):
 root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qd=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));V=ctx.gens()[:12];t=ctx.gens()[12];z=ctx.constant(0);o=ctx.constant(1);images=list(V)+[ctx.constant(3),ctx.constant(3),t]
 def poly(s):return fmpq_mpoly(s,old).compose(*images)
 N=[[poly(c)for c in row]for row in family['global_kernel_numerator']];C=[[z]*12 for _ in range(12)]
 for row,(i,j)in enumerate(itertools.combinations(range(12),2)):C[i][j]=sum((N[row][k]*V[k]for k in range(12)),z);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return o
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
 Q=[poly(s)for s in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];P=pf(tuple(range(6)));sources=[q*V[i]*V[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];assert len(sources)==1665
 weights=[0,1,0,1,1,0,1,0,1,0,0,1];tc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('tau',));removed=[]
 def descend(q):
  items=[(ex[:12],int(ex[12])+sum(weights[j]*int(ex[j])for j in range(12)),co)for ex,co in q.to_dict().items()]
  if not items:removed.append(0);return tc.constant(0)
  assert len({k%2 for ex,k,co in items})==1;low=min(k for ex,k,co in items);removed.append(low);dd={}
  for ex,k,co in items:dd[ex+((k-low)//2,)]=dd.get(ex+((k-low)//2,),0)+co
  return tc.from_dict(dd)
 normalized_sources=[descend(q)for q in sources];normalized_P=descend(P);normalized_Q=[descend(q)for q in Q]
 for j in range(12):assert descend(P*V[j])==normalized_P*tc.gen(j)
 return locals()

def verify_triple_tau_linear_identities(model,literal):
 st=time.monotonic();normalized_sources,pp,tc=[model[n]for n in ['normalized_sources','normalized_P','tc']];D=fmpq_poly([fmpq(c)for c in literal['D_coefficients']]);assert D.degree()==75;cols=literal['selected_source_columns'];assert len(cols)==len(set(cols))==1122 and all(0<=j<1665 for j in cols);nums=[[fmpq_poly([fmpq(c)for c in cs])for cs in row]for row in literal['numerators']];assert len(nums)==1122 and all(len(row)==6 for row in nums);assert max(p.degree()for row in nums for p in row)==81
 NL=[]
 for i,row in enumerate(literal['linear_forms']):
  assert len(row)==12;out=[]
  for j,v in enumerate(row):
   n=fmpq_poly([fmpq(c)for c in v['n']]);d=fmpq_poly([fmpq(c)for c in v['d']]);q,r=divmod(D,d);assert not r
   if j<6:assert n==d*int(i==j)
   out.append(q*n)
  NL.append(out)
 assert len(NL)==6
 mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;where={ex:i for i,ex in enumerate(mons)};R=[[fmpq_poly([])for j in range(6)]for i in range(1365)]
 def vec(q):
  out={}
  for ex,c in q.to_dict().items():out.setdefault(where[ex[:12]],{})[int(ex[12])]=c
  return {i:fmpq_poly([c.get(k,0)for k in range(max(c)+1)])for i,c in out.items()}
 for j,k in enumerate(cols):
  for i,co in vec(normalized_sources[k]).items():
   for a in range(6):R[i][a]+=co*nums[j][a]
 for k in range(12):
  for i,co in vec(pp*tc.gen(k)).items():
   for a in range(6):R[i][a]-=co*NL[a][k]
 assert all(not p for row in R for p in row)
 return D,{'all1365_polynomial_rows_times_six_targets_zero':True,'selected_original_columns':1122,'D_degree':75,'max_numerator_degree':81,'seconds':time.monotonic()-st}

def verify_triple_tau_cubic_identity(model,literal):
 tauvar=S.Symbol('tau');F=GaussianMultivariateFunctionField(tauvar);fc=F.context;fz,fo=F.zero,F.one
 def pol(cs):return fc.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)if fmpq(c)})
 def func(c):return GaussianMultivariateFraction(F,pol(c['n']),fc.constant(0),pol(c['d']),True)
 L=[[func(c)for c in row]for row in literal['linear_forms']];zero=(0,)*6;Z=[{tuple(int(i==j)for i in range(6)):fo}for j in range(6)];linear=[{tuple(int(k==j)for k in range(6)):-L[i][j+6]for j in range(6)if L[i][j+6]}for i in range(6)]+Z;cache={}
 def add(out,term):
  for ex,c in term.items():
   v=out.get(ex,fz)+c
   if v:out[ex]=v
   elif ex in out:del out[ex]
  return out
 def mul(a,b):
  out={}
  for x,c in a.items():
   for y,d in b.items():
    e=tuple(xx+yy for xx,yy in zip(x,y));out[e]=out.get(e,fz)+c*d
  return {ex:c for ex,c in out.items()if c}
 def mono(indices):
  if indices not in cache:
   out={zero:fo}
   for i in indices:out=mul(out,linear[i])
   cache[indices]=out
  return cache[indices]
 def restricted(q):
  groups={}
  for ex,c in q.to_dict().items():
   inds=tuple(i for i in range(12)for _ in range(int(ex[i])));groups.setdefault(inds,{})[(int(ex[12]),)]=c
  out={}
  for inds,co in groups.items():
   cc=GaussianMultivariateFraction(F,fc.from_dict(co),fc.constant(0),fc.constant(1),False);add(out,{ex:cc*v for ex,v in mono(inds).items()})
  return out
 qs=[restricted(q)for q in model['normalized_Q']];pp=restricted(model['normalized_P']);columns=[mul(q,Z[j])for q in qs for j in range(6)];mons=sorted({ex for q in columns+[pp]for ex in q});assert len(mons)==56
 co=[GaussianMultivariateFraction(F,fmpq_mpoly(v['n'],fc),fc.constant(0),fmpq_mpoly(v['d'],fc),True)for v in literal['cubic_coefficients']];assert len(co)==90 and all(not c.imag for c in co)
 assert all(sum((columns[j].get(ex,fz)*co[j]for j in range(90)),fz)==pp.get(ex,fz)for ex in mons)
 def uni(p):return fmpq_poly([p.to_dict().get((j,),0)for j in range(max(0,int(p.degrees()[0]))+1)])
 dens=[uni(v.den)for row in L for v in row]+[uni(v.den)for v in co]
 return dens,{'all56_cubic_coefficient_rows_zero':True,'columns':90,'linear_conditions_leading_block':'I6'}

def verify_triple_cubic_finite_open_exclusion(root,literal):
 st=time.monotonic();kernel=fresh_triple_curve_cyclic_kernel(root);model=build_triple_tau_original_model(root);D,large=verify_triple_tau_linear_identities(model,literal);dens,small=verify_triple_tau_cubic_identity(model,literal);E=D
 for d in dens+[fmpq_poly([0,1]),fmpq_poly([-4,1])]:E=(E//E.gcd(d))*d
 E//=E.gcd(E.derivative());den=math.lcm(*(int(c.denominator)for c in E.coeffs()));E*=den;content=math.gcd(*(int(c)for c in E.coeffs()));E/=content
 if E.leading_coefficient()<0:E=-E
 assert E and E(9)and E.gcd(E.derivative()).degree()==0
 return {'status':'PASS_ORIGINAL_TRIPLE_CUBIC_FINITE_OPEN_ALL_CLOSED_CANDIDATE_EXCLUSION','full_cyclic_kernel':kernel,'large_original_memberships':large,'cubic_identity':small,'exception_polynomial_coefficients':list(map(str,E.coeffs())),'exception_polynomial_degree':E.degree(),'exception_polynomial_squarefree':True,'exception_polynomial_nonzero_at_tau9':True,'scope':'x³=y³=27,xy=9,tau=t²,E(tau)!=0; all original Punit/rank6 candidates empty; both Nak signs','all_triple_curve_closed_values_excluded':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
