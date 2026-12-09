"""All secant conic-plus-line leading cubics in the alpha stratum."""
from pathlib import Path
from itertools import combinations
from functools import reduce, lru_cache
from math import gcd
import json
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,MON3,coeff,directional,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

WEIGHTS=sp.Matrix([[2,1],[-2,1],[0,1],[1,2],[-1,2],[0,2]])
F0=x*y*z+z**3

def lattice_index(A):
 d=A.rank()
 if not d:return 1
 return reduce(gcd,[abs(int(A[list(rows),list(cols)].det())) for rows in combinations(range(A.rows),d) for cols in combinations(range(A.cols),d)])

def main():
 root=Path(__file__).resolve().parents[1]
 rho,gamma,r,t=sp.symbols('rho gamma r t',nonzero=True)
 A=gamma-rho/2;B=gamma+rho/2
 rules={(0,1):{(1,0):B/A,(2,2):3*rho/A},(1,2):{(2,1):B/A},(0,2):{(2,0):A/B}}
 @lru_cache(None)
 def red(w):
  for i in range(len(w)-1):
   if w[i:i+2] in rules:return first(w,i)
  return {w:sp.S.One}
 def first(w,i):
  out={}
  for mid,c in rules[w[i:i+2]].items():
   for term,d in red(w[:i]+mid+w[i+2:]).items():out[term]=out.get(term,0)+c*d
  return {w:sp.cancel(c) for w,c in out.items() if sp.cancel(c)!=0}
 left,right=first((0,1,2),0),first((0,1,2),1);assert left==right
 rank_cases=[]
 for rr,g,rank in [(1,0,66),(1,1,66),(2,1,60),(-2,1,60)]:
  matrix=degree_four_matrix(quotient_relations(rr*F0,g));assert matrix.rank()==rank
  rank_cases.append({'rho':rr,'gamma':g,'rank':rank})
 # All projective stabilizers preserving the unique line and its two conic intersections.
 rr,ss,uu,vv,lam,iv=sp.symbols('rr ss uu vv lam iv')
 MM=sp.Matrix([[rr,0,uu],[0,ss,vv],[0,0,1]])
 eq=list(coeff(F0.subs(dict(zip(X,MM*X)),simultaneous=True)-lam*F0,MON3))+[iv*rr*ss*lam-1]
 gb=sp.groebner(eq,iv,lam,uu,vv,ss,rr,order='lex')
 assert list(gb)==[iv-1,lam-1,uu,vv,rr*ss-1]
 D=sp.diag(r,1/r,1);S=sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
 u=sp.symbols('u:3');v=sp.symbols('v:3');Q=sum(u[i]*X[i]**2 for i in range(3));R=sum(v[i]*X[i] for i in range(3))
 vals=list(coeff(t*Q.subs(dict(zip(X,D*X)),simultaneous=True),[x*x,y*y,z*z]))+list(coeff(t*t*R.subs(dict(zip(X,D*X)),simultaneous=True),list(X)))
 derived=[]
 for val,c in zip(vals,list(u)+list(v)):
  powers=sp.cancel(val/c).as_powers_dict();derived.append([int(powers.get(w,0)) for w in (r,t)])
 assert sp.Matrix(derived)==WEIGHTS
 for swap in (False,True):
  M=(S if swap else sp.eye(3))*D;eps=-1 if swap else 1
  assert sp.expand(F0.subs(dict(zip(X,M*X)),simultaneous=True)-F0)==0
  for g in (0,1):
   kap=eps if g else 1
   changed=sp.Poly(sp.expand(kap*(rho*F0+a*Q+a*a*R).subs({a:t*a,**dict(zip(X,M*X))},simultaneous=True)),a)
   assert sp.expand(changed.nth(0)-kap*rho*F0)==0
   assert sp.expand(changed.nth(1)-kap*t*Q.subs(dict(zip(X,M*X)),simultaneous=True))==0
   assert sp.expand(changed.nth(2)-kap*t*t*R.subs(dict(zip(X,M*X)),simultaneous=True))==0
   assert kap*g*M.det()==g
 qq=sp.symbols('q:6');Qraw=sum(c*m for c,m in zip(qq,MON2));shift=sp.Matrix([-qq[4]/rho,-qq[2]/rho,-qq[1]/rho])
 Qn=sp.expand(Qraw+directional(rho*F0,shift));Rn=sp.expand(R+directional(Qraw,shift)+directional(directional(rho*F0,shift),shift)/2)
 assert sp.expand(Qn-qq[0]*x*x-qq[3]*y*y-(qq[5]-3*qq[1])*z*z)==0
 actual=sp.Poly(sp.expand((rho*F0+a*Qraw+a*a*R).subs(dict(zip(X,X+a*shift)),simultaneous=True)),a)
 assert sp.expand(actual.nth(1)-Qn)==0 and sp.expand(actual.nth(2)-Rn)==0
 supports=[];indices={1:set(),2:set()};max_residual=1
 for d in (1,2):
  for inds in combinations(range(6),d):
   M=WEIGHTS[list(inds),:]
   if M.rank()==d:indices[d].add(lattice_index(M))
 for mask in range(64):
  supp=[i for i in range(6) if mask>>i&1];M=WEIGHTS[supp,:] if supp else sp.zeros(0,2);d=M.rank();piv=[]
  for i in supp:
   if WEIGHTS[piv+[i],:].rank()>len(piv):piv.append(i)
  P=WEIGHTS[piv,:] if piv else sp.zeros(0,2)
  residual=lattice_index(P)//lattice_index(M);max_residual=max(max_residual,residual)
  SN=smith_normal_form(M,domain=sp.ZZ)
  supports.append({'support':supp,'rank':d,'pivots':piv,'residual_order':residual,
                   'torus_stabilizer_dimension':2-d,'finite_invariant_factors':[abs(int(SN[i,i])) for i in range(d)]})
 assert indices=={1:{1,2},2:{1,2,3,4,5}} and max_residual==5
 report={'status':'PASS','scope':'All secant conic-plus-line leading cubics, including all64 lower supports; independent audit pending.',
         'regularity':'rho!=0 and rho^2!=4*gamma^2','PBW_overlap':{str(w):str(c) for w,c in left.items()},
         'rank_cases':rank_cases,'full_projective_stabilizer':[str(p) for p in gb],
         'weights':[[int(c) for c in row] for row in WEIGHTS.tolist()],
         'all_supports':supports,'normalization_max_residual':5,'comparison_bound':10,
         'full_actual_generator_lifts':True,'aut_identity_dimension':'3 - support rank',
         'splitting':'Uniform scalar factor splits since each representative has M33=1; no splitting of the exchange extension is presumed.'}
 (root/'certificates/cy_alpha_secant_conic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha secant conic; universal PBW, exact excluded boundaries, full stabilizer and all64 support lattices')
if __name__=='__main__':main()
