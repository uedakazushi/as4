"""Complete invariant-line two-point beta Ore models and their full affine conjugacy equations."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from verify_cy_beta_seven_points import X,x,y,z,coefficient_matrix
from verify_cy_beta_divisor_quadratic import divergence
from verify_cy_beta_three_collinear import homogeneous_field


def invariant_two_models():
 alpha,a=sp.symbols('alpha a')
 return {'A':sp.Matrix([x*y+1,x*y+y*y+1]),
         'B':sp.Matrix([alpha*x*x,(alpha+1)*x*y+1]),
         'C1':sp.Matrix([x,x*y+1]),'C2':sp.Matrix([y,x*y+1]),
         'C3':sp.Matrix([1,x*y]),'C4':sp.Matrix([1,x*y+1]),
         'Df':sp.Matrix([-x*x+a*x+1,x]),'D1':sp.Matrix([-x*x+y,1]),
         'D2':sp.Matrix([-x*x+1,1]),'D3':sp.Matrix([-x*x,1])}


def complete_isomorphism_ideals(models):
 r,t,u,v,h,iv,alpha,ap,a,aa=sp.symbols('r t u v h iv alpha ap a aa')
 w=sp.Matrix([x,y]);A=sp.diag(r,t)
 expected={'A':[h-r,t-r,u,v,r*r-1],'B':[h-r,u,v,r*t-1,ap-alpha],
           'C1':[h-1,r-1,t-1,u,v],'C2':[h-r,t-r*r,u,v,r**3-1],
           'C3':[h-r,u,v,r*r-1],'C4':[h-r,t-r,u,v,r*r-1],
           'Df':[h-r,t-1,u,r*r-1,a-r*aa],'D1':[h-r,t-r*r,u,v,r**3-1],
           'D2':[h-r,u,r*r-1,r*t-1],'D3':[h-r,u,r*t-1]}
 def equations(F,G):
  difference=F.subs(dict(zip(w,A*w+sp.Matrix([u,v]))),simultaneous=True)-h*A*G
  return [p for component in difference for p in sp.Poly(component,x,y).coeffs()]
 reports=[]
 for name,F in models.items():
  G=F.subs({alpha:ap,a:aa});parameters=(ap,alpha) if name=='B' else (aa,a) if name=='Df' else ()
  unit=alpha*(alpha+1)*(alpha-1)*(3*alpha+1)*ap*(ap+1)*(ap-1)*(3*ap+1) if name=='B' else 1
  invert=iv*r*t*h*unit-1;variables=(iv,h,u,v,t,r,*parameters)
  GB=sp.groebner(equations(F,G)+[invert],*variables)
  target=sp.groebner(expected[name]+[invert],*variables)
  assert list(GB)==list(target)
  reports.append({'model':name,'expected_complete_solution':[str(p) for p in expected[name]],
                  'exact_localized_groebner_basis':[str(p) for p in GB],'invertibility_equation':str(invert)})
 cross=[]
 for names in [['C1','C2','C3','C4'],['Df','D1','D2','D3']]:
  for name,other in combinations(names,2):
   GB=sp.groebner(equations(models[name],models[other])+[iv*r*t*h-1],iv,h,u,v,t,r,a)
   assert list(GB)==[1]
   cross.append([name,other])
 return reports,cross


def main():
 root=Path(__file__).resolve().parents[1];models=invariant_two_models();alpha,a=sp.symbols('alpha a')
 reports=[]
 for name,F in models.items():
  q=homogeneous_field(F);assert divergence(q)==0
  assert sp.expand(X.cross(q)[2].subs(z,0)-4*x*x*y)==0
  C=coefficient_matrix(q);minor_gcd=sp.factor(sp.gcd_list([C[:,J].det() for J in combinations(range(6),3)]))
  if name=='B':
   assert sp.cancel(minor_gcd/((alpha-1)*(3*alpha+1)))!=0
   assert sp.Poly(sp.cancel(minor_gcd/((alpha-1)*(3*alpha+1))),alpha).degree()==0
   assert C.subs(alpha,1).rank()==C.subs(alpha,-sp.Rational(1,3)).rank()==2
   unit=(1-(alpha+1)*x*y)*F[1]+(alpha+1)**2*y*y*F[0]/alpha
  elif name=='A':unit=(1-x*y)*F[0]+x*x*(F[1]-F[0])
  elif name=='C1':unit=F[1]-y*F[0]
  elif name=='C2':unit=F[1]-x*F[0]
  elif name in ['C3','C4']:unit=F[0]
  elif name=='Df':unit=F[0]-(-x+a)*F[1]
  else:unit=F[1]
  assert sp.cancel(unit-1)==0
  if name!='B':assert not sp.sympify(minor_gcd).free_symbols and minor_gcd!=0
  reports.append({'name':name,'affine_field':[str(p) for p in F],'divergence_free_q':[str(p) for p in q],
                  'component_minor_gcd':str(minor_gcd),'affine_unit_certificate':str(unit),
                  'infinite_singular_polynomial':'4*x^2*y'})
 isomorphisms,cross=complete_isomorphism_ideals(models)
 r,t,v=sp.symbols('r t v',nonzero=True);N=sp.Matrix([[1,0,0],[0,t/r,0],[0,v/r,1/r]])
 # The two distinct additive semidirect actions appearing in the table.
 E=sp.zeros(3);E[2,1]=1
 D=sp.diag(1,r**-2,r**-1)
 assert D*E*D.inv()==r*E
 reflection=sp.diag(1,1,-1);assert reflection*E*reflection==-E
 central_reflection=sp.diag(1,-1,-1);assert central_reflection*E*central_reflection==E
 report={'status':'PASS','scope':'Complete two-point beta classification under invariance of the line joining the two support points.',
         'models':reports,'all_ten_full_conjugacy_systems':isomorphisms,'all_within_leading_type_nonisomorphism_pairs':cross,
         'classification':'Eight isolated types plus B_alpha(alpha notin{0,-1,1,-1/3},unique) and D_a(a~-a).',
         'full_normalized_generator_matrix':[[str(p) for p in row] for row in N.tolist()],
         'full_automorphism_rule':'Gm x (Ga^3 semidirect H); H is given by the exact r,t,v conditions in the proof and the complete conjugacy ideals.',
         'limitations':['The joining line is explicitly assumed invariant; the non-invariant two-point stratum remains.','Independent audit, novelty search and global classification remain.']}
 (root/'certificates/cy_beta_two_points_invariant_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all ten normal forms; universal unit ideals/rank conditions; every complete localized conjugacy ideal; all twelve within-type exclusions and semidirect actions')


if __name__=='__main__':main()
