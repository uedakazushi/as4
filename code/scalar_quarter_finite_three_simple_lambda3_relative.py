"""Exact low-block Schur and monomial S3 coordinates for the lambda111 model."""
import json,os
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1]
# Verifiers share one immutable model and five necessary quadrics. Keep that
# exact derivation within a process; retain the model to prevent id reuse.
_derivations=[]
def derive(D,Qfive):
 trace=lambda name:print('RELATIVE_TRACE',name,flush=True)if os.environ.get('AS4_RELATIVE_TRACE')else None
 trace('start');Qfive=tuple(Qfive)
 for oldD,oldQ,result in _derivations:
  if D is oldD and Qfive==oldQ:return result
 v=D['symbols'];C=D['matrix'];X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];A=C.extract(X,X);AI=DM.from_Matrix(A).convert_to(s.QQ.frac_field(v[0],v[1],v[6])).inv().to_Matrix();assert(A*AI-s.eye(6)).applyfunc(s.cancel)==s.zeros(6);assert s.factor(A.det())==v[0]**2*v[1]**2*v[6]**2/4
 def pf(ids):
  if not ids:return s.Integer(1)
  return sum(((-1)**(j+1)*A[ids[0],ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),s.Integer(0))
 assert s.expand(pf(tuple(range(6)))-v[0]*v[1]*v[6]/2)==0
 trace('inverse_done');CY=C.extract(Y,Y);target=C.extract(Y,X)*AI*C.extract(X,Y);high=[v[11],v[12],v[14]];pairs=[(j,k)for j in range(6)for k in range(j+1,6)];lin=s.Matrix([[s.diff(CY[j,k],q)for q in high]for j,k in pairs]);rr=lin.T.rref()[1];assert len(rr)==3;const=CY.subs(dict.fromkeys(high,0));rhs=s.Matrix([target[j,k]-const[j,k]for j,k in pairs]);sol=(lin[list(rr),:].inv()*rhs[list(rr),:]).applyfunc(s.cancel);su=dict(zip(high,sol));J=[]
 for j,k in pairs:
  p=s.cancel(CY[j,k].subs(su)-target[j,k]);num,den=p.as_numer_denom()
  if num!=0:J.append(D['ring'].from_expr(num))
 trace('J_done');assert len(J)==12;data=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_monomial_S3.json').read_text());x=s.symbols('x:12');R,*rv=ring(list(x),s.QQ);loc={str(q):q for q in x};free=data['free_original_indices'];V=[R.from_expr(s.sympify(p,locals=loc))for p in data['old_free_coordinates']];coords=[s.sympify(p,locals={str(q):q for q in v})for p in data['new_coordinates']];M=s.Matrix([[s.diff(p,v[j])for j in free]for p in coords]);assert str(M.det())==data['determinant'];assert(M*s.Matrix([p.as_expr()for p in V])-s.Matrix(x)).applyfunc(s.expand)==s.zeros(12,1);images=dict(zip(free,V))
 def transform(p):
  answer=R.zero
  for mon,co in p.terms():
   term=R(co)
   for j,e in enumerate(mon):
    if e:term*=images[j]**e
   answer+=term
  return answer
 trace('coordinates_done');Jnew=[transform(p)for p in J];H=8*rv[0]*rv[1]*rv[2];high_numerators={}
 for q,p in su.items():
  num=s.cancel(p*8*v[0]*v[1]*v[6]);assert num.as_numer_denom()[1]==1;high_numerators[int(str(q)[1:])]=transform(D['ring'].from_expr(num))
 def cleared_substitution(p):
  # Every source monomial contains at most one eliminated high variable.
  # Compute H*p(substitution) termwise, without multivariate factorization.
  answer=R.zero
  for mon,co in p.terms():
   high_degree=sum(mon[j]for j in high_numerators);assert high_degree<=1
   term=R(co)*H**(1-high_degree)
   for j,e in enumerate(mon):
    if e:term*=(high_numerators[j]if j in high_numerators else images[j])**e
   answer+=term
  return answer
 # Pnum=16*v0*v1*v6*PfSS=2*H*PfSS; Qnum=H*Qfive.
 trace('high_numerators_done');P=2*cleared_substitution(D['pfaffian']);Qnum=[cleared_substitution(p)for p in Qfive]
 trace('P_Q_done');Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0)
 for action in data['actions']:
  G=s.zeros(4);G[3,3]=1
  for j,k in enumerate(action['permutation']):G[k,j]=1
  T=left*s.kronecker_product(G,G)*Z;assert Z*T==s.kronecker_product(G,G)*Z;CN=T*C*T.T;cv=[s.expand(CN[j,k])for j,k in D['free_pairs']];new=s.Matrix(coords).subs(dict(zip(v,cv)),simultaneous=True).subs({v[j]:images[j].as_expr()for j in free},simultaneous=True).applyfunc(s.expand)
  assert all(p==action['signs'][j]*x[action['maps'][j]]for j,p in enumerate(new))
 trace('actions_done');O=[images[2]+images[7],images[10]-images[8]/2,images[5]-images[4]/2];result={'ring':R,'variables':rv,'symbols':x,'constraints':Jnew+Qnum,'Pnum':P,'O':O,'actions':data['actions'],'high_solutions':su,'low_block_indices':X,'remaining_indices':Y};_derivations.append((D,Qfive,result));return result
