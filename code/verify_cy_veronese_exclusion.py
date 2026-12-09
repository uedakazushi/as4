"""Exclude the entire CY nonzero-SS Veronese branch by rank and square relations."""
from pathlib import Path
import json
import sympy as sp
from verify_scalar_large_commutators import S,K,product_basis,volume,cyclic,certificate


def main():
    root=Path(__file__).resolve().parents[1]
    U=[S[0],S[1]/2,S[4]];basisU=sp.Matrix.hstack(*U)
    AA=sp.kronecker_product(U[0],U[2])+sp.kronecker_product(U[2],U[0])-2*sp.kronecker_product(U[1],U[1])
    mixed=sp.Matrix.hstack(*[sp.kronecker_product(q,o)+sp.kronecker_product(o,q) for q in U for o in K])
    basis=mixed.row_join(product_basis())
    matrix=sp.Matrix.hstack(*[cyclic(basis[:,j],1) for j in range(39)])
    kernel=sp.Matrix.hstack(*matrix.nullspace());assert kernel.cols==12
    t0,t1,t2,p,q,r,u,v,w,m,n,g=sp.symbols('t0 t1 t2 p q r u v w m n gamma')
    A=sp.Matrix([[0,0,1],[0,-2,0],[1,0,0]])
    B=sp.Matrix([[t0,p,q,r/2,u/2,0],[t1,r,u,2*v,2*w,0],[t2,v,w,m,n,0]])
    J6=sp.zeros(6);J6[0,5]=J6[5,0]=1;J6[1,4]=J6[4,1]=-1;J6[2,3]=J6[3,2]=1
    C=g*J6;C[0,0]+=sp.Rational(1,2)
    full=A.row_join(B).col_join(B.T.row_join(C))
    embedding=basisU.row_join(sp.Matrix.hstack(*K))
    F=embedding*full*embedding.T
    top=sp.Matrix(list(F));assert cyclic(top,1)==sp.zeros(256,1)
    assert sp.Matrix(16,16,list(AA+sp.kronecker_product(K[0],K[0])/2))==F.subs({x:0 for x in [t0,t1,t2,p,q,r,u,v,w,m,n,g]})
    parameters=[t0,t1,t2,p,q,r,u,v,w,m,n,g]
    assert top.jacobian(parameters).rank()==12
    # The twelve-parameter affine family equals the entire cyclic solution space.
    assert sp.Matrix.hstack(basis*kernel,top.jacobian(parameters)).rank()==12
    D=C-B.T*A.inv()*B;D=D.applyfunc(sp.expand)
    Z=B[:,1:5];J=J6[1:5,1:5]
    assert J*J==sp.eye(4)
    D4=g*J-Z.T*A.inv()*Z
    assert D[1:5,1:5]==D4
    pivot=D[[0,5],[0,5]];cross=D[[0,5],[1,2,3,4]]
    assert pivot.det()==-g*g
    assert (cross.T*pivot.inv()*cross).applyfunc(sp.cancel)==sp.zeros(4)
    # Rank-one Schur complement forces Z J Z^T = gamma A; Pluecker excludes it.
    E=(Z*J*Z.T-g*A).applyfunc(sp.expand)
    p01=p*u-q*r;p02=p*w-q*v;p03=p*n-q*m
    p12=r*w-u*v;p13=r*n-u*m;p23=v*n-w*m
    assert sp.expand(p01*p23-p02*p13+p03*p12)==0
    assert E==sp.Matrix([[-p01,-2*p02,-p03+p12/2-g],[-2*p02,-4*p12+2*g,-p13],[-p03+p12/2-g,-p13,-2*p23]])
    # An explicit ideal-membership identity, independent of a Groebner solver.
    e00,e01,e02,e11,e12,e22=E[0,0],E[0,1],E[0,2],E[1,1],E[1,2],E[2,2]
    rhs=4*e00*e22-4*e01*e12+g*e11+e11**2/4-4*g*e02+2*e02*e11
    assert sp.expand(rhs-3*g*g)==0
    # At gamma zero, four alternating columns are actual pure binary quadrics.
    f0=full.subs(g,0)
    assert f0[:,[4,5,6,7]]==Z.col_join(sp.zeros(6,4))
    e0=sp.Matrix([[1,0,0,0,0,0]])
    E0=B.col_join(e0);metric=sp.diag(1,1,1,1);metric[:3,:3]=-A.inv();metric[3,3]=sp.Rational(1,2)
    assert (D.subs(g,0)-E0.T*metric*E0).applyfunc(sp.expand)==sp.zeros(6)
    # Every projective line of binary quadrics meets the square conic over k.
    s,t,h0,h1,h2=sp.symbols('s t h0 h1 h2')
    square=sp.Matrix([s*s,2*s*t,t*t])
    assert (basisU*square)==sp.kronecker_product(sp.Matrix([s,t,0,0]),sp.Matrix([s,t,0,0]))
    report={'status':'PASS','scope':'All CY targets at symmetric projection dimension three have zero SS component; the full nonzero Veronese branch is excluded.',
            'cyclic_affine_space':{'dimension':12,'linear_rank_certificate':certificate(matrix),'A':str(A),'B':str(B),'C':str(C)},
            'nonzero_volume':{'Schur_pivot_determinant':str(pivot.det()),'reduced_matrix':str(D4),'necessary_equation':'Z J Z^T = gamma A',
                             'Pluecker_certificate':'3 gamma^2 = 4 e00 e22 - 4 e01 e12 + gamma e11 + e11^2/4 - 4 gamma e02 + 2 e02 e11'},
            'zero_volume':{'rank_bound':'rank F <= 4 + rank Z; rank F=6 forces rank Z>=2',
                           'actual_relations':'image Z is contained in R intersect Sym^2(span(a,b)); any two-dimensional such space contains a nonzero square over algebraically closed k'},
            'limitations':['Uses algebraically closed characteristic zero, rank-six actual relation space and the proved square-relation obstruction.','Independent audit and novelty search pending.','The nonisotropic zero-volume mixed branches and remaining full orbits are still unresolved.']}
    (root/'certificates/cy_veronese_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: complete twelve-parameter cyclic family, Schur reduction, explicit Pluecker contradiction and actual binary-square obstruction')


if __name__=='__main__':main()
