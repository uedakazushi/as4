"""Universal checks for the nondegenerate tangent chart of six quadrics.

Coverage, the tangent normalization and birationality are proved in the
manuscript. No assertion about AS regularity is made by these identities.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s

def main():
 a=s.symbols('a');b=s.Matrix(s.symbols('b:3'));m=s.symbols('m:6');M=s.Matrix([[m[0],m[3],m[4]],[m[3],m[1],m[5]],[m[4],m[5],m[2]]]);B=b.dot(b);r=b.dot(M*b);f=b.cross(M*b);q0=a*a+(M*b).dot(M*b);q=a*b+f
 z=s.Matrix(s.symbols('z:6'));mu,lam=s.symbols('mu lam');Q=z[0]*z[5]-sum(z[i]**2 for i in range(1,5));t=s.trace(M);e2=(t*t-s.trace(M*M))/2;det=M.det();v=z[1:4,0]
 P=z[0]*z[4]-(v.T*M*v)[0]-t*z[4]**2+e2*z[4]*z[5]-det*z[5]**2
 qs=s.Matrix([q0,*q,r,B]);vals=dict(zip(z,qs));assert s.expand(Q.subs(vals,simultaneous=True))==0;assert s.expand(P.subs(vals,simultaneous=True))==0
 # The full quadratic syzygy space of b1,b2,b3 is the cross-product map.
 mons2=[s.prod(b[i] for i in ij) for ij in combinations_with_replacement(range(3),2)];mons3=[s.prod(b[i] for i in ijk) for ijk in combinations_with_replacement(range(3),3)]
 L=s.Matrix([[s.Poly(b[i]*q,*b).coeff_monomial(n) for i in range(3) for q in mons2] for n in mons3]);assert L.rank()==10
 nn=s.symbols('n:9');N=s.Matrix(3,3,nn);cross=b.cross(N*b);X=s.Matrix([[s.Poly(s.diff(cross[i],c),*b).coeff_monomial(q) for c in nn] for i in range(3) for q in mons2]);assert X.rank()==8 and L*X==s.zeros(10,9)
 assert s.expand(cross.dot(cross)-B*(N*b).dot(N*b)+b.dot(N*b)**2)==0
 w=s.Matrix(s.symbols('w:3'));K=s.Matrix([[0,-w[2],w[1]],[w[2],0,-w[0]],[-w[1],w[0],0]]);N=M+K;qq=a*b+b.cross(N*b);qq0=a*a+(N*b).dot(N*b);aa=a-w.dot(b)
 assert (qq-w*B-aa*b-f).applyfunc(s.expand)==s.zeros(3,1)
 assert s.expand(qq0-2*w.dot(qq)+w.dot(w)*B-aa*aa-(M*b).dot(M*b))==0
 pencil=s.hessian(mu*Q+lam*P,list(z))/2;block=pencil.extract([0,4,5],[0,4,5]);cubic=(mu*s.eye(3)+lam*M).det();assert s.expand(block.det()-cubic/4)==0
 assert pencil.extract([1,2,3],[1,2,3])==-mu*s.eye(3)-lam*M
 # Hence the full determinant is -1/4 times the square of the cubic.
 shift=s.symbols('h');Ms=M+shift*s.eye(3)
 assert s.expand(b.dot(Ms*b)-r-shift*B)==0
 assert s.expand((Ms*b).dot(Ms*b)-(M*b).dot(M*b)-2*shift*r-shift*shift*B)==0
 # A point of B=r=0 lifts to a base point: use the isotropic normal form.
 u,vv=s.symbols('u v');bb=s.Matrix([1,s.I,0]);mb=s.Matrix([u,s.I*u,vv]);aa=-s.I*vv
 assert aa*bb+bb.cross(mb)==s.zeros(3,1) and s.expand(aa*aa+mb.dot(mb))==0
 # A base-free degree-two example has everywhere degenerate induced metric;
 # it must not be inadvertently covered by the present hypothesis.
 x=s.Matrix(s.symbols('x:4'));yy=s.Matrix([x[0]**2,x[0]*x[1],x[1]**2,x[2]**2,x[2]*x[3],x[3]**2]);AQ=s.zeros(6)
 for i,j in [(0,2),(3,5)]:AQ[i,j]=AQ[j,i]=s.Rational(1,2)
 AQ[1,1]=AQ[4,4]=-1
 G=(yy.jacobian(x).T*AQ*yy.jacobian(x)).applyfunc(s.expand);assert G.rank()==2 and yy.jacobian(x).rank()==4
 report={'status':'PASS','scope':'All six-quadric systems with a rank6 relation and a nondegenerate three-dimensional projective differential image have the displayed symmetric-matrix normal form, CI(2,2) image and generic degree1.',
 'normal_form':list(map(str,qs)),'symmetric_matrix':str(M),'second_relation':str(P),'pencil_determinant':'-det(mu*I+lambda*M)^2/4',
 'syzygy_ranks':{'dot_map':10,'cross_map':8},'skew_removal':'universal identity, determinant-one source and target changes','basepoint_lift':'verified at b=(1,i,0), Mb=(u,iu,v), a=-iv',
 'excluded_hypothesis_example':{'quadrics':list(map(str,yy)),'affine_Jacobian_rank':4,'pulled_back_polar_form_rank':2},
 'limitations':['Systems whose differential image is everywhere degenerate remain outside this theorem.','The scalar symmetric matrix is excluded by linear independence. No diagonalizability assumption is made.','AS regularity, full isomorphism classification, independent audit and novelty search remain open.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_nondegenerate_chart_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: full syzygy kernel, universal symmetric-matrix chart, second quadric, squared pencil determinant and base-point identities',flush=True)
if __name__=='__main__':main()
