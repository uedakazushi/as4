"""Check all structural block identities and native positive Ore examples."""

from itertools import combinations, product

import sympy as sp

from verify_semisimple_direct330_balanced_involution22 import J, kron


def zero(m):
    assert m.applyfunc(sp.simplify) == sp.zeros(*m.shape)


def check_schur():
    l = sp.Matrix(2,2,sp.symbols("l:4"))
    w = sp.Matrix(2,2,sp.symbols("w:4"))
    beta = sp.Symbol("b")
    primary = (beta*J).row_join(-l).col_join(l.T.row_join(-beta*J))
    project = (-w).row_join(sp.eye(2))
    zero(project*primary*project.T - (beta*(w.det()-1)*J + w*l-(w*l).T))
    i,j,k,m = sp.symbols("i j k m")
    z = sp.diag(1,0)
    mid = sp.Matrix([[i,j],[k,m]])
    block = mid.row_join(z).col_join(z.row_join(mid.T))
    triples = list(combinations(range(4),3))
    minors = {sp.expand(block[list(a),list(b)].det()) for a,b in product(triples,repeat=2)}
    for coef in (j,k,m):
        assert coef**2 in minors or -coef**2 in minors


def native(k,l,w,beta):
    u2 = sp.diag(1,0)
    zero(w*k*w.T-k)
    zero(beta*(w.det()-1)*J+w*l-(w*l).T)
    m = k.T*w.T
    y = (m+m.T)/2
    alpha = (m[0,1]-m[1,0])/2
    x = sp.Matrix([[beta,alpha],[alpha,0]])
    alternating = kron(x,J)+kron(J,y)
    top = {}

    def orbit(word, scalar):
        for _ in range(4):
            assert sp.simplify(top.setdefault(word,scalar)-scalar) == 0
            scalar *= -1 if word[-1] < 2 else 1
            word = (word[-1],)+word[:-1]

    for i,j,h,ell in product(range(2),repeat=4):
        orbit((i,h,j+2,ell+2), J[i,h]*k[j,ell]+u2[i,h]*l[j,ell])
        orbit((i,j+2,h,ell+2), alternating[2*i+j,2*h+ell])
        orbit((i,j,h,ell), J[i,j]*u2[h,ell]+u2[i,j]*J[h,ell])
        orbit((i+2,j+2,h+2,ell+2),l[i,j]*k[h,ell]+k[i,j]*l[h,ell])
    pairs = list(product(range(4),repeat=2))
    mat = sp.Matrix([[top.get(a+b,0) for b in pairs] for a in pairs])
    rel = sp.Matrix.hstack(*mat.columnspace())
    assert rel.cols == 6
    insert = kron(rel,sp.eye(4)).row_join(kron(sp.eye(4),rel))
    assert insert.rank() == 44
    mid_order = [(u,v) if side == 0 else (v,u) for u in (0,1) for side in (0,1) for v in (2,3)]
    n = m.row_join(k).col_join(k.T.row_join(m.T))
    fx = (beta*J).row_join(-l).col_join(l.T.row_join(-beta*J))
    target = fx.row_join(n).col_join((-n.T).row_join(sp.zeros(4)))
    native_odd = sp.Matrix([[top.get(a+b,0) for b in mid_order] for a in mid_order])
    zero(target-native_odd)
    assert not any(value for word,value in top.items() if word.count(1)>1)
    base = (0,2,3)
    base_pairs = list(product(base,repeat=2))
    fleft = sp.Matrix([[top.get((1,j)+p,0) for j in base] for p in base_pairs])
    fright = sp.Matrix([[top.get((1,)+p+(j,),0) for j in base] for p in base_pairs])
    assert fleft.rank() == fright.rank() == fleft.row_join(fright).rank() == 3


def main():
    check_schur()
    native(sp.eye(2),sp.diag(1,-1),sp.eye(2),3)
    native(sp.eye(2),sp.diag(1,-1),J,-2)
    native(sp.eye(2),sp.Matrix([[0,1],[1,0]]),sp.diag(1,-1),1)
    native(sp.eye(2)+J,sp.eye(2)-J,(sp.eye(2)+J)/sp.sqrt(2),1)
    print("PASS two-plane one-complement Ore families: obstruction, singular minors, signed quartics and all cubic-base contractions")


if __name__ == "__main__":
    main()
