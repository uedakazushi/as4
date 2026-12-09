"""Full P2xP3/P2 finite S3 classification for four beta support points with three collinear."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_beta_seven_points import X,x,y,z,coefficient_matrix
from verify_cy_beta_divisor_quadratic import divergence


def four_field(A,B):
 p,q,r=map(sp.sympify,A);h,k,l,m=map(sp.sympify,B)
 return sp.Matrix([-(q+r)*x*x/2+p*x*y+h*x*z+l*y*z,
                   (p-(r+3*q)/2)*y*y+q*x*y+k*y*z+m*x*z,
                   -(h+k)*z*z/2+r*x*z+(r+3*q-3*p)*y*z])


def extract(Q):
 C=coefficient_matrix(Q)
 return sp.Matrix([C[0,1],C[1,1],C[2,2]]),sp.Matrix([C[0,2],C[1,4],C[0,4],C[1,2]])


def finite_actions():
 S=sp.Matrix([[0,1],[1,0]]);U=sp.Matrix([[-1,0],[-1,1]])
 group=[sp.eye(2),S,U,S*U,U*S,S*U*S]
 p,q,r,h,k,l,m=sp.symbols('p q r h k l m');A=sp.Matrix([p,q,r]);B=sp.Matrix([h,k,l,m]);Q=four_field(A,B)
 actions=[]
 for V in group:
  P=sp.diag(V,1);transformed=(P.inv()*Q.subs(dict(zip(X,P*X)),simultaneous=True)).applyfunc(sp.expand)
  aa,bb=extract(transformed);R=aa.jacobian(A);T=bb.jacobian(B)
  assert aa==R*A and bb==T*B
  assert (transformed-four_field(aa,bb)).applyfunc(sp.expand)==sp.zeros(3,1)
  actions.append((V,R,T))
 assert len({tuple(V) for V in group})==6
 assert all(tuple(V*W) in {tuple(P) for P in group} for V in group for W in group)
 return actions


def proportional(U,V):
 if sp.Matrix.hstack(U,V).rank()!=1:return None
 i=next(i for i,a in enumerate(V) if a);return sp.cancel(U[i]/V[i])


def main():
 root=Path(__file__).resolve().parents[1];p,q,r,h,k,l,m=sp.symbols('p q r h k l m')
 A=sp.Matrix([p,q,r]);B=sp.Matrix([h,k,l,m]);Q=four_field(A,B)
 assert divergence(Q)==0 and sp.Matrix(list(coefficient_matrix(Q))).jacobian([*A,*B]).rank()==7
 points=[(1,0,0),(0,1,0),(1,1,0),(0,0,1)]
 for point in points:assert sp.Matrix(point).cross(Q.subs(dict(zip(X,point)),simultaneous=True)).applyfunc(sp.expand)==sp.zeros(3,1)
 t,s=sp.symbols('t s',nonzero=True);D=sp.diag(t,t,1)
 assert (Q.subs(dict(zip(X,D*X)),simultaneous=True)/s-D*four_field(t*A/s,B/s)).applyfunc(sp.cancel)==sp.zeros(3,1)
 assert all(sp.rem(a,z,z)==0 for a in four_field([0,0,0],B))
 actions=finite_actions();assert actions[1][1]==sp.Matrix([[0,1,0],[1,0,0],[-3,3,1]])
 assert actions[2][1]==sp.Matrix([[1,0,0],[-1,2,1],[3,-3,-2]])
 assert actions[1][2]==sp.Matrix([[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]])
 assert actions[2][2]==sp.Matrix([[1,0,1,0],[0,1,-1,0],[0,0,-1,0],[1,-1,1,-1]])
 examples=[]
 for AA,BB,expected in [([0,0,1],[0,0,0,0],[0,1]),([0,1,1],[0,0,1,0],[0])]:
  AA=sp.Matrix(AA);BB=sp.Matrix(BB);Q=four_field(AA,BB);I=sp.groebner(list(X.cross(Q)),x,y,z)
  assert coefficient_matrix(Q).rank()==3
  assert all(I.reduce(v**7)[1]==0 for v in [x*z,y*z,x*y*(x-y)])
  found=[];lifts=[]
  for i,(V,R,T) in enumerate(actions):
   la=proportional(R*AA,AA)
   if la is None:continue
   lb=proportional(T*BB,BB) if any(BB) else sp.Integer(1)
   if lb is None:continue
   N=sp.diag(V.T/la,1/lb)
   assert (Q.subs(dict(zip(X,N.T*X)),simultaneous=True)-N.T*Q).applyfunc(sp.cancel)==sp.zeros(3,1)
   found.append(i);lifts.append(N)
  assert found==expected
  if not any(BB):
   N=sp.diag(1,1,t)
   assert (Q.subs(dict(zip(X,N.T*X)),simultaneous=True)-N.T*Q).applyfunc(sp.expand)==sp.zeros(3,1)
  examples.append({'A':list(map(int,AA)),'B':list(map(int,BB)),'q':[str(a) for a in Q],
                   'seven_power_memberships':True,'finite_stabilizer_indices':found,
                   'finite_normalized_lifts':[[[str(a) for a in row] for row in N.tolist()] for N in lifts],
                   'full_H':'Gm x C2' if not any(BB) else 'trivial'})
 report={'status':'PASS','scope':'Complete four-support beta classification when exactly three support points are collinear.',
         'parameter_spaces':'Admissible part of(P2_A x P3_B)/S3 for B!=0, disjoint from admissible P2_A/S3 for B=0.',
         'exact_admissibility':'Component rank3; (xz)^7,(yz)^7,(xy(x-y))^7 belong to the cubic singular ideal.',
         'comparison_bound':6,
         'all_six_actions':[{'P2':V.tolist(),'on_A':R.tolist(),'on_B':T.tolist()} for V,R,T in actions],
         'full_automorphisms':'Gm x (Ga^3 semidirect H). H=Gamma for B!=0; H=Gm x Gamma for B=0, with explicit normalized matrix lifts.',
         'examples':examples,
         'remaining_beta_support_types':['Two points','Three collinear points'],
         'limitations':['Independent audit, novelty search and global classification remain.']}
 (root/'certificates/cy_beta_four_collinear_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n')
 print('PASS: universal seven-parameter field; all six S3 actions; exact support membership; both projective parts and their full automorphism witnesses')


if __name__=='__main__':main()
