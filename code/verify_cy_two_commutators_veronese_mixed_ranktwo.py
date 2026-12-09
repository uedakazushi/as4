"""Complete q=ac+bd stratum and finish the CY exactly-two-commutator classification."""
from pathlib import Path
from itertools import combinations,product
import json
import sympy as s
from verify_cy_two_commutators_veronese_rank_positive import candidate,A,J,Km
from verify_cy_two_commutators_disjoint_segre import PBW_check
from verify_cy_rankthree_binary_sextic import frobenius_report
from verify_scalar_large_commutators import K

x,g,B,U,F,D=candidate('V_rank0_rank2')
E=U.row_join(Km);piv=list(E.T.rref()[1]);L=E[piv,:].inv()
Jc=J[1:5,1:5];M=A.inv()
R3=s.Matrix([[0,s.Rational(1,2),0],[-1,0,0],[0,0,1],[0,-s.Rational(1,2),0]])


def nv(BB):
 Y=BB[:3,1:5];return Y*Jc*R3,Y*s.Matrix([1,0,0,1])


def matrix_action(actual,eta):
 T=s.kronecker_product(actual,actual)
 return (L*(T*F*T.T)[piv,piv]*L.T/eta).applyfunc(s.cancel)


def sym2(P):
 a,b,c,d=list(P)
 return s.Matrix([[a*a,a*b,b*b],[2*a*c,a*d+b*c,2*b*d],[c*c,c*d,d*d]])


def normal(t,lower=(0,0,0)):
 t=s.sympify(t);beta=2*t/(3*t+1);gamma=2*t*(t-1)/(3*t+1)
 sub={v:s.Integer(0) for v in x};sub.update({x[11]:1,x[4]:t,x[8]:beta,x[0]:lower[0],x[3]:lower[1],x[6]:lower[2],g:gamma})
 return sub


def normal_relations(t,lower=(0,0,0)):
 sub=normal(t,lower);bb=sub[x[8]];gg=sub[g];Bn=B.subs(sub)
 graph=U[:,:3]+Km*Bn[:3,:].T*A.inv();qcol=U*Bn[:,0]+K[0]/4+gg*K[5]
 return s.Matrix.hstack(K[0],graph,t*K[1]-(2*bb-1)*K[4],qcol)


def iso_normal():
 sub={v:s.Integer(0) for v in x}
 sub.update({x[11]:1,x[1]:s.Rational(3,4),x[2]:-s.Rational(9,16),x[4]:s.Rational(1,3),x[5]:s.Rational(1,2),x[8]:s.Rational(1,3),g:-s.Rational(2,9)})
 return sub


def preserves(actual,FF):
 T=s.kronecker_product(actual,actual);eta=actual[:2,:2].det()**2
 assert (T*FF*T.T-eta*FF).applyfunc(s.cancel)==s.zeros(16)


def main():
 root=Path(__file__).resolve().parents[1]
 N,v=nv(B);assert s.trace(N)==x[11]
 cross=s.Matrix([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
 assert M*N-N.T*M==cross
 # Actual GL2 action generates every normalized leading isomorphism.
 z,r,ss=s.symbols('z r s',nonzero=True)
 for P in [s.diag(r,ss),s.Matrix([[1,z],[0,1]]),s.Matrix([[0,1],[1,0]])]:
  de=P.det();Q=de*P.inv().T;CF=matrix_action(s.diag(P,Q),de**2);Np,vp=nv(CF[:4,4:]);SP=sym2(P)
  assert (Np-SP*N*SP.inv()).applyfunc(s.cancel)==s.zeros(3)
  assert (vp-SP*v/de).applyfunc(s.cancel)==s.zeros(3,1)
  assert (CF[:3,4]-SP*B[:3,0]/de).applyfunc(s.cancel)==s.zeros(3,1)
 # Full symmetric Gram equations; this is equivalent to rank-one residual when gamma!=0.
 Y=B[:3,1:5];G=(Y*Jc*Y.T-g*A).applyfunc(s.expand)
 h,u=s.symbols('h u')
 noniso={x[11]:1,x[1]:-x[5]/2,x[10]:-x[7],x[4]:u+h/2,x[8]:(1+h/2-u)/2}
 Gn=G.subs(noniso).applyfunc(s.expand);vs=[x[2],x[5],x[7],x[9],u,g,h]
 gb=s.groebner(list(Gn),*vs,order='grevlex')
 for consequence in [h*x[5],h*x[7],h*(h-1)*x[2],h*(h+1)*x[9],
                     (g-2*h+2)*x[2],(g+2*h+2)*x[9],h*(u-3*g/4-s.Rational(1,2))]:
  assert gb.reduce(consequence)[1]==0
 # With nonzero gamma, the exceptional h=+/-1 cannot retain either off-diagonal coefficient.
 assert gb.reduce(h*g*x[2])[1]==0 and gb.reduce(h*g*x[9])[1]==0
 # Isotropic nonzero v: the complete six-equation Groebner basis is a single point.
 isotropic={x[11]:1,x[1]:1-x[5]/2,x[4]:1-2*x[8],x[10]:-x[7]}
 Gi=G.subs(isotropic);vi=[x[2],x[5],x[7],x[8],x[9],g]
 gbi=s.groebner(list(Gi),*vi,order='grevlex')
 expected=[x[2]+s.Rational(9,16),x[5]-s.Rational(1,2),x[7],x[8]-s.Rational(1,3),x[9],g+s.Rational(2,9)]
 assert list(gbi)==expected
 # v=0: exact self-adjoint square equation, then orthogonal eigenspace classification.
 zero_v={x[1]:-x[5]/2,x[4]:x[11]-2*x[8],x[10]:-x[7]}
 Nz=N.subs(zero_v);Gz=G.subs(zero_v)
 assert (Gz*M+2*Nz*Nz+g*s.eye(3)).applyfunc(s.expand)==s.zeros(3)
 # Normal parameter and its only nontrivial identification.
 t=s.Symbol('t');sub=normal(t);beta=sub[x[8]];gamma=sub[g]
 assert G.subs(sub).applyfunc(s.cancel)==s.zeros(3)
 invol=(1-t)/(3*t+1)
 assert s.cancel(normal(invol)[g]-gamma)==0 and s.cancel((1-invol)/(3*invol+1)-t)==0
 swap=s.Matrix([[0,1],[1,0]]);CF=matrix_action(s.diag(swap,-swap),1)
 assert s.cancel(CF[1,5].subs(sub)-invol)==0
 # Every lower translation is linear; compute its complete rank-drop locus.
 a,b,c,d=s.symbols('a b c d');W=s.Matrix([[a,c],[b,d]]);actual=s.eye(4);actual[:2,2:]=W
 CF=matrix_action(actual,1);shift=CF[:3,4]-B[:3,0];jac=shift.jacobian([a,b,c,d])
 assert CF[:4,5:]==B[:,1:] and CF[3,4]==x[11] and CF[4,9]==g
 jn=jac.subs(sub).applyfunc(s.factor)
 expected_j=s.Matrix([[(3-t)/2,0,0,0],[0,t+1,2*(t+1)/(3*t+1),0],[0,0,0,(5*t+1)/(3*t+1)]])
 assert (jn-expected_j).applyfunc(s.cancel)==s.zeros(3,4)
 ji=jac.subs(iso_normal());assert ji.rank()==3
 assert ji*s.Matrix([s.Rational(3,4),-1,1,0])==s.zeros(3,1)
 # All finite/special residual orbit actions on lower coefficients.
 low=s.Matrix(s.symbols('l:3'));SP=sym2(s.diag(r,ss))/(r*ss)
 assert SP*low==s.Matrix([r*low[0]/ss,low[1],ss*low[2]/r])
 assert sym2(swap)*low/swap.det()==s.Matrix([-low[2],-low[1],-low[0]])
 assert s.cancel(invol.subs(t,3)+s.Rational(1,5))==0
 # Universal PBW covers every diagonal member and all lower coefficients.
 lower=s.symbols('l:3');RR=normal_relations(t,lower);pbw=PBW_check(RR,[0,1,2,3])
 FF=F.subs(normal(t,lower));rp=list(RR.T.rref()[1])
 assert (FF-RR*RR[rp,:].inv()*FF[rp,:]).applyfunc(s.cancel)==s.zeros(16)
 Fi=F.subs(iso_normal());Ri=s.Matrix.hstack(*Fi.columnspace());pbi=PBW_check(Ri,[0,1,2,3]);duali=frobenius_report(Ri)
 # This minor proves nondegeneracy in degrees 1 and 3 at every gamma!=0.
 first_minor=s.factor(s.Matrix(4,64,list(F))[:,[27,11,7,6]].det());assert first_minor==g**4
 # Every displayed automorphism component, checked on the actual top tensor.
 P=s.diag(r,ss);Q=s.diag(ss,r)
 W=s.Matrix([[0,-(3*t+1)*z/2],[z,0]]);auto=s.diag(P,Q);auto[:2,2:]=P*W
 preserves(auto,F.subs(sub))
 # Scalar leading operator: GL2 times a central additive kernel.
 for P in [s.diag(r,ss),s.Matrix([[1,z],[0,1]]),swap]:
  preserves(s.diag(P,P.det()*P.inv().T),F.subs(normal(s.Rational(1,3))))
 auto=s.eye(4);auto[:2,2:]=s.Matrix([[0,z],[-z,0]]);preserves(auto,F.subs(normal(s.Rational(1,3))))
 # t=3, zero/nonzero residual quadratic coefficient.
 aa,zz=s.symbols('aa zz');W=s.Matrix([[aa,-5*zz],[zz,0]])
 auto=s.diag(s.diag(r,ss),s.diag(ss,r));auto[:2,2:]=s.diag(r,ss)*W
 preserves(auto,F.subs(normal(3)))
 auto=auto.subs(ss,r);preserves(auto,F.subs(normal(3,(1,0,0))))
 # t=-1: two additive directions; the interchange is present exactly at lower=0.
 W=s.Matrix([[0,aa],[zz,0]]);auto=s.diag(s.diag(r,ss),s.diag(ss,r));auto[:2,2:]=s.diag(r,ss)*W
 eta=s.Symbol('eta');preserves(auto,F.subs(normal(-1,(0,eta,0))))
 preserves(s.diag(swap,-swap),F.subs(normal(-1)))
 # Isotropic leading operator: two commuting additive directions.
 P=r*s.Matrix([[1,z],[0,1]]);Q=P.det()*P.inv().T;W=aa*s.Matrix([[s.Rational(3,4),1],[-1,0]])
 auto=s.diag(P,Q);auto[:2,2:]=P*W;preserves(auto,Fi)
 report={'status':'PASS','scope':'Complete q=ac+bd stratum; together with 143-147 all CY exactly-two-commutator algebras.',
  'gamma0_obstruction':'rank-one Gram yields an isotropic vector in ker(Y^T A^-1); modulo actual [a,b] this is an actual binary square.',
  'normal_family':{'beta':'2t/(3t+1)','gamma':'2t(t-1)/(3t+1)','excluded_t':['-1/3','0','1'],'involution':'(1-t)/(3t+1)'},
  'lower_normal_forms':{'ordinary':'lower=0, t outside {-1,3,-1/5}; only t~involution(t)',
    'gamma_6_over_5':'t=3, lower=(epsilon,0,0), epsilon=0 or1',
    'gamma_minus2':'t=-1, lower=(0,eta,0), eta~-eta',
    'isotropic_extra':'single additional class at gamma=-2/9, v nonzero isotropic'},
  'nonisotropic_Gram_Groebner_basis':list(map(str,gb)),'isotropic_Gram_Groebner_basis':list(map(str,gbi)),
  'translation_jacobian':[[str(z) for z in row] for row in jac.tolist()],
  'universal_PBW':pbw,'isotropic_PBW':pbi,'isotropic_dual':duali,'first_contraction_minor':str(first_minor),
  'automorphisms':{'ordinary':'Gm^2 x Ga','t_one_third':'GL2 x Ga','t3_lower0':'explicit diagonal two-torus with two additive shifts','t3_lower1':'Gm x Ga^2',
   't_minus1_lower_nonzero':'Gm^2 x Ga^2','t_minus1_lower0':'same identity component plus actual block interchange','isotropic_extra':'Gm x Ga^2'},
  'limitations':['Independent audit and novelty search remain pending.','The global classification, including CY commutator dimensions zero and one, remains incomplete.']}
 (root/'certificates/cy_two_commutators_veronese_mixed_ranktwo_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: q=ac+bd; all leading and lower orbits, every special value, universal PBW, Frobenius and full automorphism components')
if __name__=='__main__':main()
