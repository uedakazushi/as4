"""Coincident double binary axes cannot have a rank-six cyclic flattening."""
from itertools import combinations, product
import sympy as sp

from verify_scalar_minus_four_commutators import WORDS, mixed_tensor
from verify_scalar_minus_zero_four_nil_secant import reversal_orbit
from verify_scalar_minus_zero_four_central_binary import J, basis


def center_nondegenerate():
    h,z,r,s,p,q,l = sp.symbols("h z r s p q l")
    C = sp.Matrix([[0,0,0,0],[0,0,0,h],[0,0,0,h],[0,h,h,z]])
    L = sum((v*sp.kronecker_product(a,b) for v,(a,b) in
             zip((r,s,p,q),product(basis[:2],repeat=2))),sp.zeros(4))
    N = J*C
    assert N**2 == -2*h**2*sp.kronecker_product(basis[1],basis[1])
    assert set((L*N-N*L).applyfunc(sp.expand)) == {0,2*h*r}
    assert (L**2-N**2-l**2*sp.eye(4))[0,0] == r**2-l**2


def center_degenerate():
    odd = mixed_tensor(sp.diag(1,1,0,0))
    keys = sorted({reversal_orbit(w) for w in WORDS})
    hs = {k:sp.Symbol("h"+"".join("abcd"[i] for i in k)) for k in keys}
    top = {w:hs[reversal_orbit(w)]+odd[w] for w in WORDS}
    a,b,c,d = range(4)
    rel = [[(1,a,a)],[(1,c,c)],[(1,a,b),(-1,b,a)],[(1,a,b),(-1,c,d)],
           [(1,a,b),(-1,d,c)],[(1,b,b),(-1,d,d)]]
    pairs = list(product(range(4),repeat=2))
    eqs = [sum(co*top[i,j,k,l] for co,i,j in row) for row in rel for k,l in pairs]
    unknowns = list(hs.values())
    sol, = sp.linsolve(eqs,unknowns)
    subs = dict(zip(unknowns,sol))
    actual = {w:v.xreplace(subs) for w,v in top.items()}
    ids = [(a,b),(b,b),(a,c),(c,a),(a,d),(d,a),(b,c),(c,b),(b,d),(d,b)]
    M = sp.Matrix([[actual[i+j] for j in ids] for i in ids]).subs({sp.Symbol("hcddd"):0,sp.Symbol("hbdcd"):1})
    rows,cols = [0,1,4,8],[9,5,0,1]
    core = M.extract(rows,cols)
    assert core.det() == -1
    rr,cc = [2,3,6,7,5,9],[2,3,6,7,4,8]
    N = M.extract(rr,cc)-M.extract(rr,cols)*core.inv()*M.extract(rows,cc)
    top_ids,bottom_ids = [0,2],[1,3,4,5]
    left_ids,right_ids = [0,2,4,5],[1,3]
    A,B = N.extract(top_ids,left_ids),N.extract(bottom_ids,right_ids).T
    assert N.extract(top_ids,right_ids) == sp.zeros(2)
    x,e,f,j,u,v,k,h = sp.symbols("hacac hacad hacbc hacbd hadad hbcbc hadbd hbcbd")
    assert A==sp.Matrix([[x,f,e,j-2],[f-e,v-j-2,j-u+2,h-k]])
    assert B==sp.Matrix([[x,f,e,j+2],[f-e,v-j+2,j-u-2,h-k]])
    for J0,U0,common in ((2,0,False),(-2,0,False),(2,4,True),(-2,-4,True)):
        branch = {x:0,e:0,f:0,j:J0,u:U0,v:U0}
        if common:
            branch[h] = k
        residual = N.subs(branch)
        assert any(residual.extract(i,js).det() in (-64,64)
                   for i in combinations(range(6),3) for js in combinations(range(6),3))


if __name__=="__main__":
    center_nondegenerate()
    center_degenerate()
    print("PASS: coincident double axes impossible, both trace strata and all four exceptional centers")
