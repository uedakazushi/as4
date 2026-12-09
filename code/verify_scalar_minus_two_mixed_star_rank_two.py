"""Schur tests when the extra square is present and the horizontal form has rank two."""
import sympy as sp


def main():
    c,alpha,p,q,h = sp.symbols("c alpha p q h",nonzero=True)
    b = sp.Matrix([p,q,h])
    B = sp.diag(1,1,0)
    L = sp.Matrix([[0,-h,q],[h,0,-p],[0,0,0]])
    D = sp.Matrix(3,3,lambda i,j:sp.Symbol("d"+str(min(i,j))+str(max(i,j))))
    P = B.adjugate()
    A = D-b*b.T/c
    N = (sp.eye(3)+c*A*P).row_join(-A*L.T).col_join(L.row_join(D-alpha*c*B))
    # Its first two columns have I2 in the first two rows. Rank exactly two
    # iff this exact 4x4 residual vanishes.
    S = (N[2:,2:]-N[2:,:2]*N[:2,2:]).applyfunc(sp.expand)
    assert S[3,1:]==sp.Matrix([[D[2,0],D[2,1],D[2,2]]])
    d = {D[2,0]:0,D[2,1]:0,D[2,2]:0}
    S = S.subs(d)
    assert sp.expand(S[0,0])==1-h**2
    for sign in (1,-1):
        out=S.subs(h,sign).applyfunc(sp.expand)
        z=D[0,0]+D[1,1]-alpha*c
        assert out==sp.diag(0,z,z,0)
    assert L*b==sp.zeros(3,1)
    print("PASS full rank-two horizontal square locus, both signs and all transverse coefficients")


if __name__=="__main__":
    main()
