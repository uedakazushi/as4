"""Native cyclic matrix and Schur identities for T=0+0+J_2(1)."""
from itertools import product

import sympy as sp


def verify():
    h,t = sp.symbols("h t")
    e = sp.Matrix(sp.symbols("e:4"))
    vals = sp.symbols("v:9")
    eps = sp.Matrix([[0,1],[-1,0]])
    jmat = sp.kronecker_product(eps,eps)
    tmat = sp.diag(0,0,1,1)
    tmat[2,3] = 1
    kmat = sp.diag(tmat[2:,2:],tmat[2:,2:])
    pairs = list(product(range(2),range(2,4)))+[(2,2)]
    sym = sp.Matrix(4,4,lambda i,j:vals[3*(i//2+j//2)+i%2+j%2])
    diag = (sym+h*jmat).row_join(e).col_join(e.T.row_join(sp.Matrix([[t]])))

    def s(a,b,c,d):
        ab,cd = tuple(sorted((a,b))),tuple(sorted((c,d)))
        return diag[pairs.index(ab),pairs.index(cd)] if ab in pairs and cd in pairs else 0

    def sign(q):
        if len(set(q))<4:
            return 0
        return (-1)**sum(q[i]>q[j] for i in range(4) for j in range(i+1,4))

    def tensor(*word):
        a,b,c,d = word
        return sp.expand(s(a,b,c,d)+s(a,d,b,c)-s(a,c,b,d)
                         +sum((-1)**i*tmat[word[i],f]*sign(word[:i]+(f,)+word[i+1:])
                              for i,f in product(range(4),repeat=2)))

    table = sp.zeros(11)
    table[0,9:11] = sp.Matrix([[-2,-2*h]])
    table[9:11,0] = table[0,9:11].T
    table[1:5,1:5],table[5:9,5:9] = sym+h*jmat,sym-h*jmat
    table[1:5,5:9],table[5:9,1:5] = kmat*jmat,jmat*kmat.T
    table[1:5,9],table[9,1:5] = e,e.T
    aux = (kmat-sp.eye(4))*e
    table[5:9,10],table[10,5:9] = aux,aux.T
    table[9,9] = t
    basis = [(-1,0,1)]+[(v,i,j) for v in (1,-1) for i,j in pairs[:4]]
    basis += [(1,2,2),(-1,2,3),(1,0,1),(1,2,3),(1,0,0),(1,1,1),(1,3,3)]
    for k,(v,a,b) in enumerate(basis):
        for l,(w,c,d) in enumerate(basis):
            entry = sp.expand(tensor(a,b,c,d)+v*tensor(b,a,c,d)
                              +w*tensor(a,b,d,c)+v*w*tensor(b,a,d,c))
            want = 4*table[k,l] if k<11 and l<11 else 0
            assert sp.expand(entry-want)==0

    z = sp.symbols("z")
    small = eps*(sp.Matrix([[0,0],[z,0]])-h*sp.eye(2))*eps.inv()*tmat[2:,2:].inv()
    assert small == -h*sp.eye(2)+(h-z)*(tmat[2:,2:]-sp.eye(2))
    x,y,b = sp.symbols("x y b",commutative=False)
    X,Y,Z = sp.symbols("X Y Z",commutative=False)
    M = sp.Matrix([[X,Y],[Z,-X]])
    Kt = sp.Matrix([[1,0],[1,1]])
    a = (M-h*sp.eye(2))*Kt*(M+h*sp.eye(2))-Kt
    assert sp.expand(a[0,1]-(X*Y-Y*X+Y**2))==0
    assert sp.expand(a[1,0]-(Z*X-X*Z-X**2-2*h*X-h**2-1))==0
    assert sp.expand(a[0,0]-(X**2-h**2+Y*X+h*Y+Y*Z-1))==0
    assert sp.expand(a[1,1]-(X**2-h**2+Z*Y-X*Y-h*Y-1))==0


if __name__ == "__main__":
    verify()
    print("PASS: native complementary Jordan table, four noncommutative blocks and triangular diagonal")
