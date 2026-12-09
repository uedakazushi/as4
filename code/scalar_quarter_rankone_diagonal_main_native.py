"""Native exact construction of the diagonal three-parameter candidate chart."""
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from apolar_native_quadratic_filtration import Matrix

def build_model():
    u,A,B=s.symbols('u A B',real=True);tau=u+1;Delta=tau**3+tau*(A+B)-A*B;C0=A*(B+1)+B*(tau*tau+tau+1)+tau*tau
    K=GaussianMultivariateFunctionField(u,A,B);DD=-K(C0)/K(Delta);val={0:K(A),1:K(B),2:K(tau),5:K.one,6:DD,10:K(B),11:K.one};original=reconstruct_unit_kernel([Y[0]**2,Y[1]**2,Y[0]*Y[2]-Y[0]*Y[3],Y[0]*Y[2]-Y[1]*Y[2],tau*Y[0]*Y[2]-Y[1]*Y[3],Y[2]*Y[3]],(u,),(u,));free=[1,2,3,4,10,11,13,14,20,30,31,38];field=s.QQ.frac_field(u);minor=DomainMatrix.from_Matrix(original['kernel'][free,:]).convert_to(field);assert s.factor(minor.det().as_expr())==-16384*u;NN=(original['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert NN[free,:]==s.eye(12);assert (NN*original['kernel'][free,:]-original['kernel']).applyfunc(s.cancel)==s.zeros(66,12);N=[[K(co) for co in row] for row in NN.tolist()];C=[[K.zero for j in range(12)] for i in range(12)]
    for row,(j,k) in zip(N,PAIRS):
     co=sum((co*val.get(n,K.zero) for n,co in enumerate(row)),K.zero);C[j][k]=co;C[k][j]=-co
    CM=Matrix(C,12,K);CSS=CM.extract(range(6),range(6))
    av,bv,tv=K(A),K(B),K(tau);one=K.one
    L=[[av,bv,tv,-(av+bv+tv*tv)/2,av/2,bv/2,tv/2],
       [one,-bv-DD*tv-one,DD,bv/2,one/2,-(bv+DD*tv+one)/2,DD/2],
       [tv,-bv,-one,-bv/2,-tv/2,bv/2,one/2],
       [tv,-bv,-one,-bv/2,-tv/2,bv/2,one/2],
       [tv/2,bv/2,-one/2,-bv/4,tv/4,bv/4,-one/4]]
    even=[0,1,5,6,11];odd=[2,3,4,7,8,9,10]
    assert CM.extract(even,even).is_zero() and CM.extract(odd,odd).is_zero()
    assert CM.extract(even,odd).equals(Matrix(L,7,K))

    def inverse(M):
     n=M.rows;det=K.one;left=[list(row) for row in M.data];right=[[K(int(i==j)) for j in range(n)] for i in range(n)]
     for j in range(n):
      row=next(k for k in range(j,n) if left[k][j]);det=-det if row!=j else det;left[j],left[row]=left[row],left[j];right[j],right[row]=right[row],right[j];pivot=left[j][j];det*=pivot;left[j]=[x/pivot for x in left[j]];right[j]=[x/pivot for x in right[j]]
      for k in range(n):
       if k==j:continue
       coef=left[k][j]
       if coef:left[k]=[a-coef*b for a,b in zip(left[k],left[j])];right[k]=[a-coef*b for a,b in zip(right[k],right[j])]
     out=Matrix(right,n,K);assert (M*out).equals(Matrix([[K(int(i==j)) for j in range(n)] for i in range(n)],n,K));return out,det
    SSI,ssdet=inverse(CSS);assert ssdet==(2*K(B)*K(A+tau*tau)*K(A*B+A+B+tau*tau)/K(Delta))**2
    T=CM.extract(range(12),range(6))*SSI;assert CM.equals(T*CSS*T.transpose());print('MAIN_NATIVE_FULL_RANK6_PASS',flush=True)
    a,b,c,d=Y;sf=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);frame=Matrix([[K(co) for co in row] for row in sf.tolist()],12,K);R=frame*T
    rels=[[(j,k,R.data[4*j+k][col]) for j,k in product(range(4),repeat=2) if R.data[4*j+k][col]] for col in range(6)]
    print('MAIN_NATIVE_RELATIONS_PASS',flush=True)

    return {'K':K,'u':u,'A':A,'B':B,'tau':tau,'Delta':Delta,'H':A*B+A+B+tau*tau,'CM':CM,'CSS':CSS,'frame':frame,'R':R,'relations':rels,'ssdet':ssdet}
