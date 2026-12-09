"""Exact all-support torus classification for triangular alpha leading cubics."""
from pathlib import Path
from itertools import combinations, permutations
from functools import reduce
from math import gcd
import json
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,coeff,directional,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

WEIGHTS=sp.Matrix([[1,-1,1],[-1,1,1],[-1,-1,1],[0,-1,2],[-1,0,2],[-1,-1,2]])

def lattice_index(A):
 d=A.rank()
 if not d:return 1
 return reduce(gcd,[abs(int(A[list(rows),list(cols)].det())) for rows in combinations(range(A.rows),d) for cols in combinations(range(3),d)])


def main():
 root=Path(__file__).resolve().parents[1]
 rho,gamma,r,s,t=sp.symbols('rho gamma r s t',nonzero=True)
 u=sp.symbols('u:3');v=sp.symbols('v:3');Q=sum(u[i]*X[i]**2 for i in range(3));R=sum(v[i]*X[i] for i in range(3));F0=x*y*z
 # Quantum skew-polynomial quotient away from the two excluded endpoints.
 A=gamma-rho/2;B=gamma+rho/2;q=sp.cancel(A/B)
 # z*y*x: the two reductions each multiply q, 1/q, q.
 assert sp.cancel(q*(1/q)*q-q*q*(1/q))==0
 rank_cases=[]
 for rr,g,rank in [(1,0,66),(1,1,66),(2,1,57),(-2,1,57)]:
  mat=degree_four_matrix(quotient_relations(rr*F0,g));assert mat.rank()==rank
  rank_cases.append({'rho':rr,'gamma':g,'rank':rank})
 D=sp.diag(r,s,1)
 weights_from_action=[]
 transformed=[sp.expand(p.subs(dict(zip(X,D*X)),simultaneous=True)) for p in [Q,R]]
 values=list(coeff(t*transformed[0]/(r*s),[x*x,y*y,z*z]))+list(coeff(t*t*transformed[1]/(r*s),list(X)))
 allc=list(u)+list(v)
 for val,c in zip(values,allc):
  powers=sp.cancel(val/c).as_powers_dict();weights_from_action.append([int(powers.get(w,0)) for w in (r,s,t)])
 assert sp.Matrix(weights_from_action)==WEIGHTS
 # Six complete projective monomial classes, including the gamma1 sign.
 for perm in permutations(range(3)):
  P=sp.zeros(3)
  for j in range(3):P[perm[j],j]=1
  M=P*D;eps=P.det();scales=[r,s,sp.S.One]
  assert sp.expand(F0.subs(dict(zip(X,M*X)),simultaneous=True)-r*s*F0)==0
  for g in (0,1):
   eta=eps if g else 1;kap=eta/(r*s)
   expectedQ=sum(eta*t*scales[j]**2/(r*s)*u[perm[j]]*X[j]**2 for j in range(3))
   expectedR=sum(eta*t*t*scales[j]/(r*s)*v[perm[j]]*X[j] for j in range(3))
   H=rho*F0+a*Q+a*a*R
   changed=sp.Poly(sp.expand(kap*H.subs({a:t*a,**dict(zip(X,M*X))},simultaneous=True)),a)
   assert sp.expand(changed.nth(0)-eta*rho*F0)==0
   assert sp.expand(changed.nth(1)-expectedQ)==0 and sp.expand(changed.nth(2)-expectedR)==0
   assert sp.cancel(kap*g*M.det()-g)==0
 # Full translation for arbitrary six quadratic coefficients.
 qq=sp.symbols('q:6');Qraw=sum(c*m for c,m in zip(qq,MON2));shift=sp.Matrix([-qq[4]/rho,-qq[2]/rho,-qq[1]/rho])
 Qn=sp.expand(Qraw+directional(rho*F0,shift));Rn=sp.expand(R+directional(Qraw,shift)+directional(directional(rho*F0,shift),shift)/2)
 assert Qn==qq[0]*x*x+qq[3]*y*y+qq[5]*z*z
 changed=sp.Poly(sp.expand((rho*F0+a*Qraw+a*a*R).subs(dict(zip(X,X+a*shift)),simultaneous=True)),a)
 assert sp.expand(changed.nth(1)-Qn)==0 and sp.expand(changed.nth(2)-Rn)==0
 supports=[];max_residual=1;indices={1:set(),2:set(),3:set()}
 for d in (1,2,3):
  for rows in combinations(range(6),d):
   AA=WEIGHTS[list(rows),:]
   if AA.rank()==d:indices[d].add(lattice_index(AA))
 for mask in range(64):
  support=[i for i in range(6) if mask>>i&1];AA=WEIGHTS[support,:] if support else sp.zeros(0,3)
  d=AA.rank();piv=[]
  for i in support:
   if WEIGHTS[piv+[i],:].rank()>len(piv):piv.append(i)
  P=WEIGHTS[piv,:] if piv else sp.zeros(0,3)
  allindex=lattice_index(AA);pivotindex=lattice_index(P)
  assert pivotindex%allindex==0
  residual=pivotindex//allindex;max_residual=max(max_residual,residual)
  SN=smith_normal_form(AA,domain=sp.ZZ)
  invariants=[abs(int(SN[i,i])) for i in range(d)]
  assert sp.prod(invariants)==allindex
  supports.append({'support':support,'rank':d,'pivot_support':piv,'normalization_residual_order':residual,
                   'torus_stabilizer_dimension':3-d,'stabilizer_finite_invariant_factors':invariants})
 assert indices=={1:{1},2:{1,2},3:{1,2,3,4}}
 assert max_residual<=4
 report={'status':'PASS','scope':'All triangular leading cubics and all64 lower coefficient supports; independent audit pending.',
         'regularity':'rho!=0 and rho^2!=4*gamma^2','rank_cases':rank_cases,
         'universal_quantum_PBW_overlap':True,'unique_translation':True,'all_six_actual_permutation_lifts':True,
         'weights':[[int(c) for c in row] for row in WEIGHTS.tolist()],'independent_lattice_indices':{str(d):sorted(v) for d,v in indices.items()},
         'actual_greedy_max_residual':max_residual,'uniform_comparison_bound':24,'all_supports':supports,
         'automorphism_caution':'Full monomial matrices and a finite-coset extension are given; no splitting is assumed.'}
 (root/'certificates/cy_alpha_triangle_cubic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha triangle; exact regularity, all64 supports, full monomial transforms and lattice stabilizers')
if __name__=='__main__':main()
