"""Exclude the complete marked line-base projection in the zero-CY stratum.

All22 mixed coefficients are retained. The Schur equations force the external
binary quadric to have rank<=1. Its two ranks give a free quotient or an actual
square relation after a universally checked full rank-one normalization.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s
from verify_scalar_large_commutators import K as WEDGES,product_basis,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad

def main():
 a,b,c,d=Y;qs=[a*a,a*b,b*b,b*c,a*c-b*d,a*d];U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*WEDGES);A=s.zeros(6)
 for i,j,v in [(0,3,1),(1,4,-1),(2,5,-1)]:A[i,j]=A[j,i]=s.Rational(v,2)
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)]);sol,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(U*A*U.T)),1));sol=sol.subs(dict.fromkeys(free,0));C=s.zeros(6)
 for vv,(i,j) in zip(sol,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=vv
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1;C-=C[0,5]*J
 expected=s.zeros(6)
 for i,j in [(0,1),(0,4)]:expected[i,j]=expected[j,i]=s.Rational(1,8)
 assert C==expected
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(6) for kk in WEDGES]);lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(36)]);ker=s.Matrix.hstack(*lin.nullspace());assert ker.cols==22
 x=s.symbols('x:22');g=s.symbols('g');B=s.Matrix(6,6,ker*s.Matrix(x));D=(C+g*J-B.T*A.inv()*B).applyfunc(s.expand);R=U+Km*B.T*A.inv();v=B[:3,5];assert B[3:,5]==s.zeros(3,1)
 disc=v[1]**2-4*v[0]*v[2];assert s.expand(D[1,5]+D[4,5]-2*disc)==0
 # Full GL2 action: (a,b) -> T(a,b), (c,d) -> T^-transpose(c,d).
 t=s.symbols('t:4');T=s.Matrix(2,2,t);det=T.det();P=s.diag(T,T.inv().T);PP=s.kronecker_product(P,P);leftU=(U.T*U).inv()*U.T;leftK=(Km.T*Km).inv()*Km.T;S=(leftU*PP*U).applyfunc(s.cancel);K=(leftK*PP*Km).applyfunc(s.cancel)
 assert (PP*U-U*S).applyfunc(s.cancel)==s.zeros(16,6) and (PP*Km-Km*K).applyfunc(s.cancel)==s.zeros(16,6)
 assert (S*A*S.T-det*A).applyfunc(s.cancel)==s.zeros(6)
 transformed=(S*B*K.T/det).applyfunc(s.cancel);assert (transformed[:,5]-S*B[:,5]/det**2).applyfunc(s.cancel)==s.zeros(6,1)
 assert s.cancel(P.det())==1
 # Rank0: kill a,b and every defining relation becomes zero, so the
 # quotient is the free algebra k<c,d>, incompatible with polynomial growth.
 zero={x[18]:-x[21],x[16]:x[20],x[13]:-x[15]};assert B[:,5].subs(zero)==s.zeros(6,1)
 assert R.subs(zero)[[10,11,14,15],:]==s.zeros(4,6)
 # Rank1: transitivity on nonzero squares gives v=(1,0,0).
 norm={x[18]:-2-x[21],x[16]:x[20],x[13]:-x[15]};DD=D.subs(norm).applyfunc(s.expand)
 assert DD[:,5]==s.Matrix([g-2*x[11],-2*x[15],-2*x[20],-2*x[12],2*x[15],0])
 norm.update({x[12]:0,x[13]:0,x[15]:0,x[16]:0,x[20]:0,g:2*x[11]});DD=D.subs(norm).applyfunc(s.expand)
 z=x[21];uu=x[7];ww=x[10];p=x[11]
 assert s.expand(DD[1,3]+DD[3,4]+4*x[9])==0
 assert s.expand(DD[1,1]+4*(z+2)*uu)==0 and s.expand(DD[4,4]-4*z*ww)==0
 assert s.expand(DD[1,4]+2*(p-z*uu+(z+2)*ww))==0
 assert s.expand(DD[2,3]-2*(p*(z+1)-2*z*uu)-2*x[19]*x[9])==0
 e1=z*ww;e2=(z+2)*uu;e3=p-z*uu+(z+2)*ww;e4=p*(z+1)-2*z*uu
 combo=s.expand(e4-(z+1)*e3-(z-3)*e2+(z+3)*e1);assert combo==6*uu-2*ww
 assert s.expand(z*combo+2*e1-6*e2)==-12*uu
 small=s.groebner([e1,e2,e3,e4],p,uu,ww,z,domain=s.QQ);assert all(small.reduce(f)[1]==0 for f in [p,uu,ww])
 assert (R.subs(norm)[:,0]-tensor_quad(a*a)-2*p*Km[:,0]).applyfunc(s.expand)==s.zeros(16,1)
 assert R.subs(norm).subs(p,0)[:,0]==tensor_quad(a*a)
 report={'status':'PASS','scope':'Complete exclusion of the zero-commutator CY line-base projection U=<a²,ab,b²,bc,ac-bd,ad>, including every nondegenerate marked quadric relation.',
 'full_mixed_dimension':22,'full_mixed_matrix':str(B),'C0':str(C),'external_binary_quadric':list(map(str,v)),
 'rank_bound_identity':'D[1,5]+D[4,5]=2*(v1^2-4*v0*v2)',
 'full_normalizing_action':{'source':'diag(T,T^-transpose), T in GL2','SS_scale':str(det),'external_action':'Sym²(T)*v/det(T)^2'},
 'rank0_obstruction':'All relations vanish after killing a,b; quotient k<c,d> has exponential growth.',
 'rank1_normalization':{str(k):str(v) for k,v in norm.items()},'rank1_small_equations':list(map(str,[e1,e2,e3,e4])),
 'polynomial_certificates':['e4-(z+1)e3-(z-3)e2+(z+3)e1=6u-2w','z*(6u-2w)+2e1-6e2=-12u'],
 'forced_coefficients':['x9=0','x7=0','x10=0','x11=0'],'rank1_obstruction':'The actual relation column0 equals a², so the degree5 relation path contradicts AS4.',
 'limitations':['The five finite-base pencil projections and CI(2,3), CI(2,4) image cases remain.','Independent audit and full novelty search remain incomplete.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_line_base_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all22 mixed coefficients, universal GL2 covariance, exhaustive external ranks0/1, free quotient and forced actual square',flush=True)
if __name__=='__main__':main()
