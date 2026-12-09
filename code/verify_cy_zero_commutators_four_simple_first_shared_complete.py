"""Complete first nonzero shared-vertex chart, with all boundary strata.
Scope: x1 != 0 and x0=x3=x4=0, and its full monomial orbit.
Proof written; independent audit pending; novelty unsearched.
"""
from pathlib import Path
from itertools import permutations
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_double_simple_nonzero_complete import flag_regularity
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import FractionField,hilbert

def elimination(D,initial,lam,retain=()):
 base={k:s.sympify(v) for k,v in initial.items()};trace=[]
 def unit(v):
  if not v:return False
  for p in s.together(v).as_numer_denom():
   for f,e in s.factor_list(p)[1]:
    if not any(not s.cancel(f/a).free_symbols for a in [lam,lam+1]):return False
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
 lam,x,g,U,Km,A,B,C,J,D,R=setup();c,e,f,r=s.symbols('c e f r');zero=dict.fromkeys(x,0)
 universal={**zero,x[1]:1,x[2]:e,x[5]:f,x[9]:r,x[11]:-c,x[15]:c,x[19]:lam/16-c*c,x[20]:-e/16,g:s.Rational(1,8)}
 constraints=[(lam-1)*c,c*e,c*r,16*f*r-lam*lam+1]
 G=s.groebner(constraints,e,r,f,c,lam)
 def red(v):
  n,d=s.cancel(v).as_numer_denom();return s.factor(G.reduce(n)[1]/d)
 assert all(red(v)==0 for v in D.subs(universal))
 # All four torus-normalized x2,x5 support cases, retaining every other
 # mixed coefficient. Every elimination pivot is a unit in QQ[lambda]_(lambda(lambda+1)).
 coverage={};branches={}
 for ee,ff in [(0,0),(0,1),(1,0),(1,1)]:
  tag=str(ee)+str(ff);ini={x[0]:0,x[1]:1,x[3]:0,x[4]:0,x[2]:ee,x[5]:ff}
  retained={"00":[15,6,7,8,9],"01":[15,17,6],"10":[15,6,7,8,9],"11":[15,6,7]}[tag]
  base,eqs,trace=elimination(D,ini,lam,[x[i] for i in retained]);branches[tag]=(base,eqs)
  coverage[tag]={'initial':{str(k):str(v) for k,v in ini.items()},'eliminations':trace,'resolved_coefficients':{str(k):str(v) for k,v in base.items()},'remaining_equations':list(map(str,eqs))}
 # Explicit candidate covering sets. Equality D=0 is checked independently.
 cases={}
 def add(tag,name,extra):
  base=branches[tag][0];vals={k:s.sympify(v).subs(extra,simultaneous=True) for k,v in base.items()};vals.update(extra)
  for _ in range(4):vals={k:s.cancel(s.sympify(v).subs(vals,simultaneous=True)) for k,v in vals.items()}
  assert all(s.cancel(v.subs(vals,simultaneous=True))==0 for v in D)
  cases[name]=vals
 for sign in [-1,1]:
  cc=s.Rational(sign,4)
  add('00','bad00_'+str(sign),{x[15]:cc,x[9]:0})
  add('01','bad01_'+str(sign),{x[15]:cc,x[6]:0,x[17]:0})
  add('10','bad10a_'+str(sign),{x[15]:cc,x[8]:-lam*cc,x[9]:x[6]**2})
  add('10','bad10b_'+str(sign),{x[15]:cc,x[8]:-(lam+1)*cc,x[9]:0,x[6]:0})
 add('00','good00_c0',{lam:1,x[15]:0,x[6]:0,x[7]:0,x[8]:0})
 add('00','good00_r0',{lam:1,x[9]:0,x[6]:0,x[7]:0,x[8]:0})
 add('01','good01_l1',{lam:1,x[6]:0,x[17]:0})
 add('01','good01_c0',{x[15]:0,x[6]:0,x[17]:0})
 add('10','good10',{lam:1,x[15]:0,x[6]:0,x[7]:0,x[8]:0})
 add('11','good11',{x[15]:0,x[6]:0,x[7]:0})
 # Saturated exclusions proving the branch reasoning, including special lambda.
 # In 11, a nonzero c is impossible. In 10, away from c=+-1/4, c=0.
 saturation={};iv=s.symbols('inverse')
 for tag,extra,unitpoly,expected in [
  ('11',[],lam*(lam+1)*x[15],1),
  ('10',[],lam*(lam+1)*(16*x[15]**2-1),x[15]),
  ('00',[],lam*(lam+1)*(16*x[15]**2-1),lam-1),
  ('01',[],lam*(lam+1)*x[15],(lam-1)*(16*x[15]**2-1))]:
  eqs=branches[tag][1];polys=[s.together(v).as_numer_denom()[0] for v in eqs]+extra+[iv*unitpoly-1];vs=sorted(set().union(*(p.free_symbols for p in polys)),key=str);gg=s.groebner(polys,*vs,order='grevlex',domain=s.QQ)
  assert gg.reduce(s.sympify(expected))[1]==0
  more={'11':[],'10':[lam-1,x[6],x[7],x[8]],'00':[x[6],x[7],x[8],x[15]*x[9]],'01':[x[6],x[17]]}[tag]
  assert all(gg.reduce(v)[1]==0 for v in more)
  saturation[tag]={'localized_at':str(unitpoly),'consequence':str(expected),'additional_consequences':list(map(str,more)),'groebner_basis':list(map(str,gg))}
 for tag,sub,consequences in [
  ('01',{x[15]:0},[x[6],x[17]]),('11',{x[15]:0},[x[6],x[7]]),
  *[('00',{x[15]:s.Rational(sign,4)},[x[9]]) for sign in [-1,1]],
  *[('10',{x[15]:s.Rational(sign,4)},[x[9]-x[6]**2,x[6]*(lam*s.Rational(sign,4)+x[8]),(lam*s.Rational(sign,4)+x[8])*((lam+1)*s.Rational(sign,4)+x[8])]) for sign in [-1,1]]]:
  eqs=[s.together(v.subs(sub)).as_numer_denom()[0] for v in branches[tag][1]]+[iv*lam*(lam+1)-1]
  vs=sorted(set().union(*(v.free_symbols for v in eqs)),key=str);gg=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ)
  assert all(gg.reduce(v)[1]==0 for v in consequences)
 bad={};regular={}
 for name,vals in cases.items():
  RR=R.subs(vals,simultaneous=True).applyfunc(s.cancel);vs=sorted(set().union(*(v.free_symbols for v in RR)),key=str)
  if name.startswith('bad'):
   K=FractionField(vs);rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,rep=hilbert(rels,K,3);assert dims[3]>20;bad[name]={'dimension_A3':dims[3],'rank_report':rep}
  else:
   K=s.QQ.frac_field(*(vs or [s.symbols('unused')]));allowed=[lam,lam+1,4*x[15]-1,4*x[15]+1];P=s.eye(4)[:,[1,3,0,2]]
   report=flag_regularity(s.kronecker_product(P.T,P.T)*RR,K,allowed,'acbd');report['ring']='QQ(parameters), localized only at lambda,lambda+1,4c-1,4c+1 as applicable'
   linear=UnitLinear(K,allowed)
   for q in report['Frobenius_pairings']:assert linear.isunit(K.from_sympy(s.factor(s.sympify(q['determinant']))))
   regular[name]=report;print('REGULAR',name,flush=True)
 # Full monomial isomorphisms. The two nonzero shared coefficients occupy
 # precisely x1 and x19; only these four permutations preserve their support.
 lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;B0=B.subs(universal);actions=[]
 shared=[1,3,4,6,7,10,12,13,16,17,18,19];perms=[]
 for perm in permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km;AA=S*A*S.T;scale=s.factor(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale);BP=(S*B0*K.T/scale).applyfunc(red);sol=s.solve(list(B-BP),x,dict=True)[0]
  support={i for i in shared if sol[x[i]]!=0}
  if support!={1,19}:continue
  perms.append(perm);cp=sol[x[15]];beta=sol[x[1]]
  assert red(sol[x[19]]*beta-(lp/16-cp*cp))==0
  assert red(sol[x[5]]*sol[x[9]]-(lp*lp-1)/16)==0
  assert red(sol[x[11]]+cp)==0 and red(sol[x[8]])==0
  gp=(K*(C+J/8)*K.T/scale)[0,5];assert s.cancel(gp-s.Rational(1,8))==0
  t1,t2=s.symbols('t1 t2');T=s.diag(1,t1,t2,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;normalized=(ST*BP*KT.T/(t1*t2*beta)).applyfunc(s.cancel)
  if perm in [(0,1,2,3),(3,1,2,0)]:
   ep=s.cancel(sol[x[2]]*t2/(t1*beta));fp=s.cancel(sol[x[5]]*beta/(t1*t2));rp=s.cancel(sol[x[9]]*t1*t2/beta)
   target=B0.subs({lam:lp,c:cp,e:ep,f:fp,r:rp},simultaneous=True)
   # Reduce coefficients as polynomials in the torus variables.
   for v in normalized-target:
    n,d=s.cancel(v).as_numer_denom();assert all(red(a)==0 for a in s.Poly(n,t1,t2).coeffs())
  else:
   assert sol[x[0]]!=0 and sol[x[14]]!=0
   fp=s.cancel(sol[x[5]]*beta/(t1*t2));rp=s.cancel(sol[x[9]]*t1*t2/beta)
   target=B0.subs({lam:lp,c:cp,e:0,f:fp,r:rp},simultaneous=True)
   for v in normalized.subs(e,0)-target:
    n,d=s.cancel(v).as_numer_denom();assert all(red(a)==0 for a in s.Poly(n,t1,t2).coeffs())
  actions.append({'permutation':list(perm),'lambda_prime':str(lp),'c_prime':str(cp),'beta':str(beta),'permuted_coefficients':{str(k):str(v) for k,v in sol.items() if v!=0}})
 assert set(perms)=={(0,1,2,3),(0,2,1,3),(3,1,2,0),(3,2,1,0)}
 aut_counts={}
 for name,params,ee,ff,rr,dim,count in [
  ('L_nonzero',{lam:1},0,0,0,3,2),('L_zero',{lam:1,c:0},0,0,0,3,4),
  ('M',{lam:1},0,1,0,2,2),('F0_general',{c:0},0,1,1,2,2),
  ('F0_one',{lam:1,c:0},0,1,0,2,4),('F1_general',{c:0},1,1,1,1,2),
  ('F1_one',{lam:1,c:0},1,1,0,1,4),('G0',{lam:1,c:0},0,0,1,2,4),
  ('G1',{lam:1,c:0},1,0,1,1,4),('K',{lam:1,c:0},1,0,0,2,2)]:
  fixing=[]
  for action in actions:
   if ee and tuple(action['permutation']) in [(0,2,1,3),(3,2,1,0)]:continue
   if s.cancel((s.sympify(action['lambda_prime'])-lam).subs(params))==0 and s.cancel((s.sympify(action['c_prime'])-c).subs(params))==0:fixing.append(action['permutation'])
  weights=[]
  if ee:weights.append((-1,1))
  if ff:weights.append((-1,-1))
  if rr:weights.append((1,1))
  rank=s.Matrix(weights).rank() if weights else 0;index=2 if rank==2 else 1
  assert 3-rank==dim and len(fixing)*index==count
  aut_counts[name]={'identity_dimension':dim,'components':count,'fixing_permutations':fixing,'torus_weight_matrix':weights,'torsion_index':index}
 # s=lambda/16-c^2 never vanishes on the stated regular parameter space.
 inverse=s.symbols('inverse_allowed');gg=s.groebner(constraints+[lam-16*c*c,inverse*lam*(lam+1)*(16*c*c-1)-1],inverse,e,r,f,c,lam);assert list(gg)==[1]
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Full x1 != 0, x0=x3=x4=0 chart and its monomial orbit; all other mixed coefficients initially retained. Other nonzero shared-vertex charts remain open.','universal_coefficients':{str(k):str(v) for k,v in universal.items()},'constraints':list(map(str,constraints)),'regularity_domain':'lambda != 0,-1; c != +-1/4','coverage':coverage,'saturated_consequences':saturation,'candidate_coefficients':{name:{str(k):str(v) for k,v in vals.items()} for name,vals in cases.items()},'excluded_boundaries':bad,'universal_Koszul_flags':regular,'full_permutation_actions':actions,'normal_form_summary':['L_c: lambda=1,e=f=r=0,c != +-1/4; c~ -c','M_c: lambda=1,e=r=0,f=1,c !=0,+-1/4; c~ -c','F_epsilon(lambda): c=0,e=epsilon,f=1,r=(lambda^2-1)/16; lambda~1/lambda; epsilon=0,1','G_epsilon: lambda=1,c=f=0,e=epsilon,r=1; epsilon=0,1','K: lambda=1,c=f=r=0,e=1'],'automorphism_component_counts':aut_counts,'automorphisms':'all scalar*diag(1,t1,t2,beta)*P_sigma with parameter-fixing sigma, e=0 required for bc or adbc, and x2_sigma*t2/(t1*beta)=e, x5_sigma*beta/(t1*t2)=f, x9_sigma*t1*t2/beta=r','limitations':['Other shared-vertex-nonzero charts, CI(2,3),CI(2,4), and global classification remain incomplete.','Independent audit and novelty search pending.']}
 Path('certificates/cy_zero_commutators_four_simple_first_shared_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: first nonzero shared chart, complete boundary coverage, all regularity, full monomial isomorphisms')
if __name__=='__main__':main()
