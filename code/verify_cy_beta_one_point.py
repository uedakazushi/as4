"""Known one-singularity foliation models, their beta Ore representatives, and exhaustive automorphism equations."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_beta_seven_points import X,x,y,z,coefficient_matrix
from verify_cy_beta_divisor_quadratic import curl,divergence


def primary_affine_forms():
 return [(x*x-y**3,x*y*y),(x*x-x*y-y**3,x*x+x*y*y),
         (x*y-x*x*y-y**3,x**3+x*y*y),(x*x+x*y*y,x+y*y-x*x*y)]


def homogenized_model(A,B):
 c1=sp.expand(z**3*A.subs({x:x/z,y:y/z},simultaneous=True))
 c2=sp.expand(z**3*B.subs({x:x/z,y:y/z},simultaneous=True))
 c3=sp.cancel(-(x*c1+y*c2)/z);C=sp.Matrix([c1,c2,c3])
 return C,-curl(C)


def main():
 root=Path(__file__).resolve().parents[1];reports=[];fields=[]
 for index,(A,B) in enumerate(primary_affine_forms(),1):
  C,q=homogenized_model(A,B);assert divergence(q)==0
  assert (X.cross(q)-4*C).applyfunc(sp.expand)==sp.zeros(3,1)
  rank=coefficient_matrix(q).rank();assert rank==(2 if index==1 else 3)
  assert sp.Poly(sp.gcd_list(list(C)),*X).total_degree()==0
  affine=[a.subs(z,1) for a in C];G=sp.groebner(affine,x,y)
  leading=[p.LM(order=G.order).exponents for p in G.polys]
  standard=[(i,j) for i in range(8) for j in range(8) if not any(i>=a and j>=b for a,b in leading)]
  assert len(standard)==7
  # Pure powers in the ideal prove that the affine support is just the origin.
  assert G.reduce(x**7)[1]==0 and G.reduce(y**7)[1]==0
  for coordinate,other in [(x,y),(y,x)]:
   infinity=sp.groebner([a.subs({z:0,coordinate:1},simultaneous=True) for a in C],other)
   assert list(infinity)==[1]
  linear=sp.Matrix(affine).jacobian([x,y]).subs({x:0,y:0}).rank()
  quadratic=sp.Matrix([[sp.Poly(a,x,y).coeff_monomial(m) for m in [x*x,x*y,y*y]] for a in affine]).rank()
  reports.append({'primary_model':index,'affine_form':[str(A),str(B)],'homogeneous_cubic_form':[str(a) for a in C],
                  'divergence_free_q':[str(a) for a in q],'component_rank':rank,'local_groebner_basis':[str(a) for a in G],
                  'standard_monomial_exponents':standard,'length':7,'no_infinite_singularities':True,
                  'linear_jet_rank':linear,'quadratic_jet_rank':quadratic})
  if index>1:fields.append(q)
 assert [(r['linear_jet_rank'],r['quadratic_jet_rank']) for r in reports[1:]]==[(0,2),(0,1),(1,3)]
 # All automorphisms fix [0:0:1]. Normalize its eigenvalue to1 and solve with invertibility retained.
 a,b,c,d,e,f,h,inv=sp.symbols('a b c d e f h inv');M=sp.Matrix([[a,b,0],[c,d,0],[e,f,1]])
 expected=[[inv-1,h-1,2*c+f,c*c+2*c+e,d-1,b,a-1],
           [inv-d,h-1,f,d*d-1,c,b,a-1],
           [inv-1,h-1,f,e,d-a*a,c,b,a**3-1]]
 automorphisms=[]
 for q,normal in zip(fields,expected):
  equations=list(coefficient_matrix(q.subs(dict(zip(X,M*X)),simultaneous=True)-h*M*q))
  equations.append(inv*(a*d-b*c)*h-1)
  variables=(inv,h,f,e,d,c,b,a)
  GB=sp.groebner(equations,*variables);target=sp.groebner(normal,*variables)
  assert list(GB)==list(target)
  automorphisms.append({'exact_localized_groebner_basis':[str(a) for a in GB],
                        'invertibility_equation':'inv*(a*d-b*c)*h-1','all_solutions_complete':True})
 alpha,beta=sp.symbols('alpha beta')
 def H2(t):return sp.Matrix([[1,t,-t*(t+2)],[0,1,-2*t],[0,0,1]])
 assert (H2(alpha)*H2(beta)-H2(alpha+beta)).applyfunc(sp.expand)==sp.zeros(3,3)
 sign=sp.diag(1,-1,1);shear=sp.eye(3);shear[0,2]=alpha
 assert sign*shear==shear*sign and sign**2==sp.eye(3)
 report={'status':'PASS','scope':'Complete three-class beta Ore classification for zero-dimensional singular schemes supported at one point.',
         'primary_source':{'authors':'Cerveau, Deserti, Garba Belko, Meziani','arxiv':'0902.0877v6',
                           'used':'Theorem1 for the four complex foliation orbits; Proposition2.1 checked against independently solved automorphism equations.'},
         'models':reports,'all_three_full_automorphism_equations':automorphisms,
         'full_groups':'Gm x (Ga^3 semidirect Hi), H2=Ga, H3=Ga x C2, H4=C3, with actual matrices in the proof.',
         'field_transfer':'Finite-generation embedding into C and Nullstellensatz descent of the polynomial conjugacy system; geometric support and component rank are base-change invariant.',
         'limitations':['Known foliation classification is explicitly credited; novelty of the Ore application is not claimed.','Nonreduced schemes with at least two support points, independent audit and global classification remain.']}
 (root/'certificates/cy_beta_one_point_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: four primary models; exactly three independent beta fields; length7 single support; local distinctions; complete localized Groebner solutions for every automorphism')


if __name__=='__main__':main()
