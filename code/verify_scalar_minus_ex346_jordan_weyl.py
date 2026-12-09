"""Complementary Jordan specialization of the binary generalized Weyl family."""
import sympy as sp


def verify():
    a,b,h,k,u,t=sp.symbols('a b h k u t')
    F=sp.Matrix([[h,k],[k,a]]);G=sp.Matrix([[h,k],[k,b]])
    E=sp.Matrix([[0,1],[-1,0]])
    pure=h*(a+b)-2*k*k
    assert sp.expand(F.det()+G.det()-pure)==0
    for sign,K,H in [(1,F,G),(-1,G,F)]:
        P=(sign*t*t*E*K-2*u*t*sp.eye(2)-sign*E*H).det()
        assert sp.expand(P-K.det()*(t**4-1)-4*u*u*t*t + (t*t-1)*pure)==0
    S=sp.Matrix([[1,-k/h],[0,1]])
    assert S.T*F*S==sp.diag(h,a-k*k/h) and S.T*G*S==sp.diag(h,b-k*k/h)
    J=sp.diag(1,-1);D=sp.Matrix([[5,3*sp.I],[3,5*sp.I]])/4
    assert D.T*J*D==sp.eye(2)
    Z=-J*D
    assert Z[0,1]!=Z[1,0]
    H=sp.zeros(2).row_join(J).col_join(sp.eye(2).row_join(sp.zeros(2)))
    I=sp.zeros(2);N=I.row_join(Z).col_join(Z.T.row_join(I));N2=I.row_join(Z.T).col_join(Z.row_join(I))
    assert N.row_join(H).col_join(H.T.row_join(N2)).rank()==4


if __name__=='__main__':
    verify()
    print('PASS. Jordan intrinsic shear, both graph pencils, and canonical nonempty mixed Weyl chart.')
