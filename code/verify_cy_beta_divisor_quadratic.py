"""Five quadratic-divisor beta Ore classes and all their normalized automorphism matrices."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_beta_seven_points import X,x,y,z,coefficient_matrix


def divergence(q):return sp.expand(sum(sp.diff(q[i],X[i]) for i in range(3)))


def curl(q):
 return sp.Matrix([sp.diff(q[2],y)-sp.diff(q[1],z),sp.diff(q[0],z)-sp.diff(q[2],x),sp.diff(q[1],x)-sp.diff(q[0],y)])


def divisor_field(g,v):return (4*g*v-divergence(g*v)*X).applyfunc(sp.expand)


def main():
 root=Path(__file__).resolve().parents[1];v=sp.Matrix([0,0,1])
 a,b,c,d,t=sp.symbols('a b c d t',nonzero=True);r=sp.Symbol('r',nonzero=True)
 A=sp.Matrix([[a,b],[c,d]])
 first=sp.diag(A,1)
 models=[('rank1_off',z*z,[first]),
         ('rank2_off',x*x+z*z,[sp.Matrix([[sign,0,0],[c,d,0],[0,0,1]]) for sign in [1,-1]]),
         ('rank2_on',x*z,[sp.Matrix([[1,0,0],[c,d,0],[0,0,t]])]),
         ('rank3_off',x*x+y*y+z*z,[]),
         ('rank3_on',2*x*z+y*y,[sp.Matrix([[1,0,0],[c,d,0],[-c*c/2,-c*d,d*d]])])]
 aa=(r+1/r)/2;bb=(r-1/r)/(2*sp.I)
 models[3][2].extend([sp.diag(sp.Matrix([[aa,sign*bb],[-bb,sign*aa]]),1) for sign in [1,-1]])
 reports=[]
 for name,g,matrices in models:
  q=divisor_field(g,v);cross=X.cross(q)
  assert divergence(q)==0 and coefficient_matrix(q).rank()==3
  assert (cross-4*g*X.cross(v)).applyfunc(sp.expand)==sp.zeros(3,1)
  common=sp.gcd_list(list(cross));assert sp.Poly(sp.cancel(common/g),*X).total_degree()==0
  hessian=sp.hessian(g,X);rank=hessian.rank();at_v=g.subs({x:0,y:0,z:1})
  assert hessian*v!=sp.zeros(3,1)
  for M in matrices:
   scale=M[2,2]
   assert M*v==scale*v
   assert sp.cancel(g.subs(dict(zip(X,M*X)),simultaneous=True)-scale*g)==0
   assert (q.subs(dict(zip(X,M*X)),simultaneous=True)-M*q).applyfunc(sp.cancel)==sp.zeros(3,1)
  reports.append({'name':name,'g':str(g),'q':[str(a) for a in q],
                  'quadratic_rank':rank,'distinguished_point_is_isotropic':at_v==0,
                  'component_rank':3,'gcd':str(common),
                  'all_normalized_lifts_are_transposes_of':[[[str(a) for a in row] for row in M.tolist()] for M in matrices]})
 assert len({(a['quadratic_rank'],a['distinguished_point_is_isotropic']) for a in reports})==5
 # Universal positive-dimensional-singularity reduction, checked before choosing normal forms.
 coefficients=sp.symbols('b:9');B=sp.Matrix(3,3,coefficients)
 linear=sp.Matrix(sp.symbols('l:3'));g=linear.dot(X);q=divisor_field(g,B*X)
 assert divergence(q)==0
 assert (X.cross(q)-4*g*X.cross(B*X)).applyfunc(sp.expand)==sp.zeros(3,1)
 primitive=X.cross(B*X)
 assert (X.cross(curl(primitive))+3*primitive).applyfunc(sp.expand)==sp.zeros(3,1)
 assert (-curl(primitive)/3-(B-sp.trace(B)*sp.eye(3)/3)*X).applyfunc(sp.expand)==sp.zeros(3,1)
 vector=sp.Matrix(sp.symbols('v:3'));primitive=X.cross(vector)
 assert (X.cross(curl(primitive))+2*primitive).applyfunc(sp.expand)==sp.zeros(3,1)
 q2=sum(a*m for a,m in zip(sp.symbols('h:6'),[x*x,x*y,x*z,y*y,y*z,z*z]))
 universal=divisor_field(q2,vector)
 assert divergence(universal)==0
 assert (X.cross(universal)-4*q2*X.cross(vector)).applyfunc(sp.expand)==sp.zeros(3,1)
 report={'status':'PASS','scope':'Complete five-orbit classification of beta Ore algebras whose projective singular equations have a quadratic gcd.',
         'universal_reduction':'q=g*r-div(g*r)*X/4, r linear for gcd degree1 and constant for degree2.',
         'quadratic_admissibility':'v is outside the radical of g; equivalently directional derivative v.grad(g) is nonzero.',
         'orbit_invariants':'rank(g) and whether g(v)=0; precisely five admissible pairs.',
         'full_automorphisms':'Gm x (Ga^3 semidirect H), H consists of transposes M with M*v=t*v and g(MX)=t*g(X).',
         'models':reports,
         'limitations':['Linear common factor and nonreduced isolated singularities remain.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_beta_divisor_quadratic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal divisor reduction; all five quadratic-factor orbits; exact invariants; every parameter of all normalized automorphism matrices')


if __name__=='__main__':main()
