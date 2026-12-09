"""Complete open second shared-vertex chart, including full monomial isomorphisms.
The determinant boundary and x5=0 remain separate unfinished strata.
Proof written; independent audit pending; novelty unsearched.
"""
from pathlib import Path
from itertools import permutations
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_double_simple_nonzero_complete import flag_regularity
from verify_cy_rankthree_secant_jordan_regular import UnitLinear

def elimination(D,initial,lam,retain=(),extra_units=()):
 base={k:s.sympify(v) for k,v in initial.items()};trace=[]
 def unit(v):
  if not v:return False
  for p in s.together(v).as_numer_denom():
   for f,e in s.factor_list(p)[1]:
    if not any(not s.cancel(f/a).free_symbols for a in [lam,lam+1]+list(extra_units)):return False
  return True
 def clean(es):return [e for e in dict.fromkeys(s.factor(s.cancel(v)) for v in es) if e!=0]
 eqs=clean([v.subs(base,simultaneous=True) for v in dict.fromkeys(D)])
 while True:
  choices=[]
  for eq in eqs:
   for v in eq.free_symbols-{lam}-set(retain):
    p=s.Poly(s.together(eq).as_numer_denom()[0],v)
    if p.degree()==1 and unit(p.LC()):choices.append((s.count_ops(p.TC()),str(v),v,s.cancel(-p.TC()/p.LC()),eq,p.LC()))
  if not choices:break
  _,_,v,val,eq,lc=min(choices,key=lambda q:q[:2]);assert unit(lc)
  trace.append({'variable':str(v),'equation':str(eq),'unit_pivot':str(lc),'value':str(val)})
  base={k:s.cancel(f.subs(v,val)) for k,f in base.items()};base[v]=val;eqs=clean([e.subs(v,val) for e in eqs])
 return base,eqs,trace

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();p=s.symbols('p');ini={x[0]:1,x[1]:1,x[3]:0,x[4]:0,x[5]:1}
 base,eqs,trace=elimination(D,ini,lam,[x[i] for i in [10,2,6,7]],[x[2]-1]);print('ELIMINATION COMPLETE',flush=True)
 # The two linear-vector consequences force x6=x7=0 when x10 !=0.
 q=x[10];iv=s.symbols('inverse');nums=[s.together(v).as_numer_denom()[0] for v in eqs];vs=sorted(set().union(*(v.free_symbols for v in nums)),key=str)
 gg=s.groebner(nums,*vs,order='grevlex',domain=s.QQ)
 for target in [q*(x[6]-x[7]),q*(x[2]*x[6]-x[7])]:assert gg.reduce(target)[1]==0
 eq0=[v.subs({x[6]:0,x[7]:0}) for v in nums]+[iv*q*lam*(lam+1)*(x[2]-1)-1];vv=sorted(set().union(*(v.free_symbols for v in eq0)),key=str);bad=s.groebner(eq0,*vv,order='grevlex',domain=s.QQ);assert list(bad)==[1]
 small,rest,tr2=elimination(s.Matrix(eqs),{q:0},lam,[x[2]],[x[2]-1]);assert rest==[] and small[x[6]]==small[x[7]]==0
 resolved={k:s.cancel(v.subs(small,simultaneous=True)) for k,v in base.items()};resolved.update(small)
 vals={**dict.fromkeys(x,0),x[0]:1,x[1]:1,x[2]:p,x[5]:1,x[9]:(lam*lam-1)/16,x[14]:lam*lam/(16*(p-1)),x[19]:-lam/(16*(p-1)),x[20]:p/(16*(p-1)),g:s.Rational(1,8)}
 assert all(s.cancel(v.subs(vals,simultaneous=True))==0 for v in D)
 assert all(s.cancel(resolved.get(k,k).subs(x[2],p)-v)==0 for k,v in vals.items())
 print('COVERAGE COMPLETE',flush=True)
 RR=R.subs(vals,simultaneous=True).applyfunc(s.cancel);field=s.QQ.frac_field(lam,p);allowed=[lam,lam+1,p-1];P=s.eye(4)[:,[1,2,0,3]];regular=flag_regularity(s.kronecker_product(P.T,P.T)*RR,field,allowed,'a2');regular['ring']='QQ(lambda,p), localized only at lambda,lambda+1,p-1';linear=UnitLinear(field,allowed)
 for pair in regular['Frobenius_pairings']:assert linear.isunit(field.from_sympy(s.factor(s.sympify(pair['determinant']))))
 print('REGULARITY COMPLETE',flush=True)
 lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;B0=B.subs(vals);actions=[];shared=[1,3,4,6,7,10,12,13,16,17,18,19]
 for perm in permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km;AA=S*A*S.T;scale=s.factor(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale);BP=(S*B0*K.T/scale).applyfunc(s.cancel);sol=s.solve(list(B-BP),x,dict=True)[0]
  if {i for i in shared if sol[x[i]]!=0}!={1,19}:continue
  beta=sol[x[1]];b0=sol[x[0]];b5=sol[x[5]];assert s.cancel(sol[x[0]]*sol[x[2]]/beta**2-p)==0
  z=s.symbols('z');T=s.diag(1,z*beta/b0,z,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;normalized=(ST*BP*KT.T/s.det(T)).applyfunc(s.cancel);target=B0.subs(lam,lp);normalizer=s.groebner([z*z-b0*b5],z,domain=field)
  assert all(normalizer.reduce(s.together(v).as_numer_denom()[0])[1]==0 for v in normalized-target)
  assert s.cancel((K*(C+J/8)*K.T/scale)[0,5]-s.Rational(1,8))==0
  actions.append({'permutation':list(perm),'lambda_prime':str(lp),'p_prime':str(p),'beta':str(beta),'b0':str(b0),'b5':str(b5),'permuted_coefficients':{str(k):str(v) for k,v in sol.items() if v!=0},'normalizing_matrix':'diag(1,z*beta/b0,z,beta), z^2=b0*b5; requires b0 nonzero'})
 assert len(actions)==4
 # The ad permutation works for p=0 too, proving the reciprocal identification
 # throughout. At p=0, bc and adbc cannot normalize x0 to1.
 counts={}
 for pp,ll,expected in [(None,None,4),(None,1,8),(0,None,2),(0,1,4)]:
  ss={}
  if pp is not None:ss[p]=pp
  if ll is not None:ss[lam]=ll
  fixing=[a for a in actions if s.cancel((s.sympify(a['lambda_prime'])-lam).subs(ss))==0 and s.cancel(s.sympify(a['b0']).subs(ss))!=0]
  assert 2*len(fixing)==expected;counts[str((pp,ll))]={'components':expected,'identity_component':'Gm','permutations':[a['permutation'] for a in fixing]}
 # Explicit overlap with F^1_(1/lambda) in the preceding classification.
 P=s.eye(4)[:,[0,2,1,3]];T=s.diag(1,1/lam,1/lam,1/lam);PP=s.kronecker_product(T*P,T*P);S=lu*PP*U;K=lk*PP*Km;AA=S*A*S.T;scale=s.factor(2*AA[0,5]);actual=(S*B0.subs(p,0)*K.T/scale).applyfunc(s.cancel)
 first={**dict.fromkeys(x,0),x[1]:1,x[2]:1,x[5]:1,x[9]:(lam*lam-1)/16,x[19]:lam/16,x[20]:-s.Rational(1,16)};target=B.subs(first).subs(lam,1/lam);assert (actual-target).applyfunc(s.cancel)==s.zeros(6)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Full x0*x1*x5 !=0, x3=x4=0, x0*x2-x1^2 !=0 chart and its monomial orbit. Determinant boundary and x5=0 not covered.','normal_coefficients':{str(k):str(v) for k,v in vals.items()},'parameter_domain':'lambda !=0,-1; p !=1','complete_elimination':trace,'remaining_equations':list(map(str,eqs)),'nonzero_x10_exclusion':{'vector_consequences':['x10*(x6-x7)','x10*(x2*x6-x7)'],'saturated_after_x6_x7_zero':list(map(str,bad))},'zero_x10_elimination':tr2,'regularity':regular,'full_isomorphism_condition':'p_prime=p and lambda_prime in {lambda,1/lambda}','all_permutation_actions':actions,'full_automorphisms':'scalar*diag(1,z*beta/b0,z,beta)*P_sigma, lambda fixed, b0 nonzero, z^2=b0*b5','automorphism_components':counts,'overlap':'H(lambda,0) is isomorphic to preceding F^1_(1/lambda), hence F^1_lambda; no other overlap with the first shared chart','limitations':['Determinant boundary, x5=0 and other nonzero shared charts remain open.','Independent audit, novelty search, CI(2,3),CI(2,4) and global classification incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_second_shared_open_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: complete second shared open chart, regularity and full isomorphisms')
if __name__=='__main__':main()
