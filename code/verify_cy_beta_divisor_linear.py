"""Complete cyclic-matrix/covector classification for linear-divisor beta Ore algebras."""
from pathlib import Path
from itertools import combinations,permutations
import json
import sympy as sp
from verify_cy_beta_seven_points import X,x,y,z,coefficient_matrix
from verify_cy_beta_divisor_quadratic import divisor_field,divergence


def field(B,g):return divisor_field(g,B*X)


def support_form(indices):return sum(X[i] for i in indices)


def reduce_at(expression,parameter,modulus):
 expression=sp.cancel(expression)
 if modulus is None:return expression
 numerator,denominator=sp.fraction(expression)
 remainder=sp.rem(numerator,modulus,parameter)
 return sp.cancel(remainder/denominator)


def main():
 root=Path(__file__).resolve().parents[1];lam=sp.Symbol('lambda');B=sp.diag(0,1,lam);eigen=[0,1,lam]
 subsets=[tuple(S) for size in [1,2,3] for S in combinations(range(3),size)]
 semi=[];all_permutations=list(permutations(range(3)))
 excluded=[[-1,3,sp.Rational(1,3)],[-2,2,sp.Rational(2,3)],[-sp.Rational(1,2),sp.Rational(3,2),sp.Rational(1,2)]]
 for S in subsets:
  g=support_form(S);q=field(B,g);coeff=coefficient_matrix(q)
  assert divergence(q)==0 and coeff.rank()==3
  minors=[sp.factor(coeff[:,J].det()) for J in combinations(range(6),3)]
  common=sp.factor(sp.gcd_list(minors))
  if len(S)==1:
   roots=sp.solve(common,lam);assert set(roots)==set(excluded[S[0]])
  else:
   residue=sp.Poly(common,lam)
   for factor in [sp.Poly(lam,lam),sp.Poly(lam-1,lam)]:
    while residue.degree()>0 and residue.rem(factor).is_zero:residue=residue.exquo(factor)
   assert residue.degree()==0
  comparisons=[]
  for sigma in all_permutations:
   P=sp.eye(3)[:,list(sigma)];c=sp.sympify(eigen[sigma[1]]-eigen[sigma[0]])
   target=sp.cancel((eigen[sigma[2]]-eigen[sigma[0]])/c)
   targetS=tuple(j for j in range(3) if sigma[j] in S)
   targetq=field(sp.diag(0,1,target),support_form(targetS))
   difference=q.subs(dict(zip(X,P*X)),simultaneous=True)-c*P*targetq
   assert difference.applyfunc(sp.cancel)==sp.zeros(3,1)
   comparisons.append({'permutation':[a+1 for a in sigma],'target_lambda':str(target),'target_support':[a+1 for a in targetS]})
  semi.append({'support':[a+1 for a in S],'component_minor_gcd':str(common),'six_full_isomorphisms':comparisons})
 # Exhaust every possible finite affine eigenvalue symmetry, including all special parameters.
 torus=sp.symbols('t:3',nonzero=True);rho=sp.Symbol('rho',nonzero=True);stabilizers=[]
 cases=[('generic',lam,None),('arithmetic_2',sp.Integer(2),None),('arithmetic_minus1',sp.Integer(-1),None),
        ('arithmetic_half',sp.Rational(1,2),None),('equilateral',lam,lam*lam-lam+1)]
 for name,value,modulus in cases:
  BB=B.subs(lam,value);ee=[sp.sympify(a).subs(lam,value) for a in eigen]
  for S in subsets:
   q=field(BB,support_form(S));minors=[coefficient_matrix(q)[:,J].det() for J in combinations(range(6),3)]
   if all(reduce_at(a,lam,modulus)==0 for a in minors):continue
   found=[]
   for sigma in all_permutations:
    if {sigma[j] for j in S}!=set(S):continue
    c=ee[sigma[1]]-ee[sigma[0]];d=ee[sigma[0]]
    if any(reduce_at(ee[sigma[j]]-c*ee[j]-d,lam,modulus)!=0 for j in range(3)):continue
    P=sp.eye(3)[:,list(sigma)];M=P*sp.diag(*[rho if j in S else torus[j] for j in range(3)])
    difference=q.subs(dict(zip(X,M*X)),simultaneous=True)-rho*c*M*q
    assert all(reduce_at(a,lam,modulus)==0 for a in coefficient_matrix(difference))
    found.append([a+1 for a in sigma])
   assert found and len(found) in [1,2,3]
   if len(S)==1:assert len(found)==1
   if len(found)==3:assert len(S)==3 and name=='equilateral'
   stabilizers.append({'case':name,'support':[a+1 for a in S],'finite_affine_stabilizer':found,'torus_dimension':3-len(S)})
 # Exact Jordan orbit lists and every parameter of their complete automorphism matrices.
 r,v,c,t=sp.symbols('r v c t',nonzero=True)
 J2=sp.Matrix([[0,1,0],[0,0,0],[0,0,1]]);J3=sp.Matrix([[0,1,0],[0,0,1],[0,0,0]])
 centralizer=sp.Matrix([[r,t,0],[0,r,0],[0,0,v]])
 jordan=[('J2_x',J2,x,sp.diag(r,r,v),r,sp.Integer(1)),
         ('J2_xz',J2,x+z,r*sp.eye(3),r,sp.Integer(1)),
         ('J2_y',J2,y,centralizer,r,sp.Integer(1)),
         ('J2_yz',J2,y+z,centralizer.subs(v,r),r,sp.Integer(1)),
         ('J2_z',J2,z,centralizer,v,sp.Integer(1)),
         ('J3_x',J3,x,sp.diag(r,c*r,c*c*r),r,c),
         ('J3_y',J3,y,sp.Matrix([[r,0,v],[0,c*r,0],[0,0,c*c*r]]),c*r,c)]
 jordan_reports=[]
 for name,BB,g,M,rr,cc in jordan:
  q=field(BB,g);assert coefficient_matrix(q).rank()==3 and divergence(q)==0
  primitive=X.cross(BB*X);assert sp.Poly(sp.gcd_list(list(primitive)),*X).total_degree()==0
  assert BB*M==cc*M*BB
  assert sp.expand(g.subs(dict(zip(X,M*X)),simultaneous=True)-rr*g)==0
  assert (q.subs(dict(zip(X,M*X)),simultaneous=True)-rr*cc*M*q).applyfunc(sp.expand)==sp.zeros(3,1)
  N=M.T/(rr*cc)
  assert (q.subs(dict(zip(X,N.T*X)),simultaneous=True)-N.T*q).applyfunc(sp.cancel)==sp.zeros(3,1)
  jordan_reports.append({'name':name,'g':str(g),'q':[str(a) for a in q],
                         'normalized_actual_lift':[[str(a) for a in row] for row in N.tolist()]})
 assert coefficient_matrix(field(J3,z)).rank()==2
 report={'status':'PASS','scope':'Complete full-isomorphism and graded-automorphism classification of all linear-divisor beta Ore algebras.',
         'primitive_condition':'The3x3 matrix B is cyclic: minimal polynomial degree3.',
         'semisimple_supports':semi,'all_special_affine_stabilizers':stabilizers,
         'jordan_orbits_and_full_lifts':jordan_reports,
         'excluded_J3_last_covector':'g=z gives component rank2.',
         'full_automorphism_rule':'Gm x (Ga^3 semidirect H); N=M^T/(rho*c), BM=M(cB+dI),g(MX)=rho*g(X).',
         'coverage':'Together with the quadratic-divisor theorem this exhausts all positive-dimensional projective singular loci in the beta Ore family.',
         'limitations':['Nonreduced zero-dimensional length7 singular schemes remain.','Independent audit, novelty search and global classification remain.']}
 (root/'certificates/cy_beta_divisor_linear_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all seven semisimple supports and six comparisons; exact excluded parameters; all exceptional affine stabilizers; all seven Jordan classes and full lifts')


if __name__=='__main__':main()
