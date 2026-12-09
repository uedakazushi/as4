"""Nine complete normal-form strata for alpha tangent conic-plus-line cubics."""
from pathlib import Path
from functools import lru_cache
import json
import sympy as sp
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,MON3,coeff,directional,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

A,B,C,D,E,F=sp.symbols('A B C D E F');PARAMS=(A,B,C,D,E,F)
F0=x*x*z+x*y*y

def unipotent(u):
 return sp.Matrix([[1,0,0],[u,1,0],[-u*u,-2*u,1]])

def shift_vector(values,u):
 A,B,C,_,_,_=map(sp.sympify,values)
 return sp.Matrix([2*B*u-4*C*u*u,A*u+3*B*u*u/2-2*C*u**3,A*u*u+B*u**3-C*u**4])

def action(values,u,t=1):
 A,B,C,D,E,F=map(sp.sympify,values);u,t=map(sp.sympify,(u,t))
 out=[A+5*B*u-10*C*u*u,B-4*C*u,C,
      D+E*u-F*u*u-A*B*u**3+(A*C-sp.Rational(5,4)*B*B)*u**4+3*B*C*u**5-2*C*C*u**6,
      E-2*F*u-3*A*B*u*u+(4*A*C-5*B*B)*u**3+15*B*C*u**4-12*C*C*u**5,
      F+3*A*B*u+(sp.Rational(15,2)*B*B-6*A*C)*u*u-30*B*C*u**3+30*C*C*u**4]
 return tuple(sp.expand(p*t**(1 if i<3 else 2)) for i,p in enumerate(out))

def main():
 root=Path(__file__).resolve().parents[1]
 rules={(1,0):{(0,1):1,(0,0):-1},(2,0):{(0,2):1,(0,1):2,(0,0):-1},
        (2,1):{(1,2):1,(0,2):-2,(0,1):-2,(0,0):1,(1,1):-1}}
 @lru_cache(None)
 def red(w):
  for i in range(len(w)-1):
   if w[i:i+2] in rules:return first(w,i)
  return {w:1}
 def first(w,i):
  out={}
  for mid,c in rules[w[i:i+2]].items():
   for term,d in red(w[:i]+mid+w[i+2:]).items():out[term]=out.get(term,0)+c*d
  return {w:c for w,c in out.items() if c}
 overlap=first((2,1,0),0);assert overlap==first((2,1,0),1)
 assert degree_four_matrix(quotient_relations(F0,1)).rank()==66
 assert degree_four_matrix(quotient_relations(F0,0)).rank()==57
 # Leading stabilizer: line x=0 and tangency point [0:0:1] are intrinsic.
 r,s,u,v,w,kap,iv=sp.symbols('r s u v w kap iv');MM=sp.Matrix([[r,0,0],[u,s,0],[v,w,1]])
 eq=list(coeff(kap*F0.subs(dict(zip(X,MM*X)),simultaneous=True)-F0,MON3))+[kap*MM.det()-1,iv*r*s*kap-1]
 gb=sp.groebner(eq,iv,kap,r,s,v,w,u,order='lex')
 assert list(gb)==[iv-1,kap-1,r-1,s-1,u*u+v,2*u+w]
 # Universal normalized Ga action, with the exact compensating translation.
 Q=A*x*z+B*y*z+C*z*z;R=D*x+E*y+F*z;M=unipotent(u);sub=dict(zip(X,M*X))
 assert sp.expand(F0.subs(sub,simultaneous=True)-F0)==0 and M.det()==1
 qt=sp.expand(Q.subs(sub,simultaneous=True));rt=sp.expand(R.subs(sub,simultaneous=True));shift=shift_vector(PARAMS,u)
 qn=sp.expand(qt+directional(F0,shift));rn=sp.expand(rt+directional(qt,shift)+directional(directional(F0,shift),shift)/2)
 expected=list(coeff(qn,[x*z,y*z,z*z]))+list(coeff(rn,list(X)))
 assert all(sp.expand(p-q)==0 for p,q in zip(expected,action(PARAMS,u)))
 tau,vv=sp.symbols('tau vv')
 full=sp.Poly(sp.expand((F0+a*Q+a*a*R).subs({a:tau*a,**dict(zip(X,M*(X+tau*a*shift)))},simultaneous=True)),a)
 assert sp.expand(full.nth(1)-tau*qn)==0 and sp.expand(full.nth(2)-tau*tau*rn)==0
 assert all(sp.expand(p-q)==0 for p,q in zip(action(action(PARAMS,u),vv),action(PARAMS,u+vv)))
 assert all(sp.expand(p-q)==0 for p,q in zip(action(action(PARAMS,u),0,tau),action(action(PARAMS,0,tau),u)))
 # The two main slices and the lower strata: all formulas valid on their stated opens.
 out=action(PARAMS,B/(4*C),1/C)
 assert sp.cancel(out[1])==0 and sp.cancel(out[2]-1)==0
 out=action((A,B,0,D,E,F),-A/(5*B),1/B)
 assert sp.cancel(out[0])==0 and sp.cancel(out[1]-1)==0
 out=action((A,0,0,D,E,F),E/(2*F),1/A)
 assert sp.cancel(out[0]-1)==0 and sp.cancel(out[4])==0
 out=action((A,0,0,D,E,0),-D/E,1/A)
 assert sp.cancel(out[0]-1)==0 and sp.cancel(out[3])==0
 families=[('I',(A,0,1,D,E,F),1,'t-1,u'),('II',(0,1,0,D,E,F),1,'t-1,u'),
           ('III',(1,0,0,D,0,F),F,'t-1,u'),('IV',(1,0,0,0,E,0),E,'t-1,u'),
           ('V',(1,0,0,D,0,0),1,'t-1'),('VI',(0,0,0,D,0,1),1,'t^2-1,u'),
           ('VII',(0,0,0,0,1,0),1,'t^2-1,u'),('VIII',(0,0,0,1,0,0),1,'t^2-1'),
           ('IX',(0,0,0,0,0,0),1,'none')]
 reports=[]
 for name,values,unit,expected in families:
  eq=[sp.expand(p-q) for p,q in zip(action(values,u,tau),values)]+[iv*tau*unit-1]
  variables=(iv,u,tau,A,D,E,F);GB=sp.groebner(eq,*variables,order='lex')
  constraints=[] if expected=='none' else [tau-1] if expected=='t-1' else [tau*tau-1] if expected=='t^2-1' else [tau-1,u] if expected=='t-1,u' else [tau*tau-1,u]
  assert all(GB.reduce(c)[1]==0 for c in constraints)
  # Conversely the constraints annihilate all coefficient equations, uniformly in free parameters.
  for e in eq[:-1]:
   p=sp.expand(e.subs(u,0)) if u in constraints else e
   if tau-1 in constraints:p=p.subs(tau,1)
   elif tau*tau-1 in constraints:p=sp.rem(p,tau*tau-1,tau)
   assert sp.expand(p)==0
  reports.append({'family':name,'coefficients':list(map(str,values)),'required_unit':str(unit),'stabilizer_equations':expected,
                  'saturated_Groebner_basis':[str(g) for g in GB]})
 # Nontrivial additive lift in family V, including its a-row correction.
 sh=shift_vector((1,0,0,D,0,0),u);P=sp.eye(4);P[1:,1:]=M.T;P[0,1:]=(M*sh).T
 Pv=P.subs(u,vv)
 assert (P*Pv-P.subs(u,u+vv)).applyfunc(sp.expand)==sp.zeros(4)
 report={'status':'PASS','scope':'All tangent conic-plus-line leading cubics, nine disjoint normal-form strata; independent audit pending.',
         'leading_pair':'gamma=1, F=x^2*z+x*y^2','gamma0_degree4_rank':57,'gamma1_degree4_rank':66,
         'leading_stabilizer':[str(p) for p in gb],'PBW_overlap':{str(w):c for w,c in overlap.items()},
         'normalized_Ga_action':list(map(str,action(PARAMS,u))),'compensating_translation':list(map(str,shift)),
         'Ga_group_law':True,'weighted_Gm_commutes':True,'full_actual_lift':True,
         'nine_strata':reports,'additive_lift_family_V':[[str(c) for c in row] for row in P.tolist()]}
 (root/'certificates/cy_alpha_tangent_conic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha tangent conic; normalized Ga action, nine complete slices, full saturated stabilizers and actual lifts')
if __name__=='__main__':main()
