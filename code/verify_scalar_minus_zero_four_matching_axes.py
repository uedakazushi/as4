"""Native flattening, Schur blocks, and full-degree colons on coincident binary axes."""
from itertools import product

import sympy as sp

from verify_scalar_minus_four_commutators import mixed_tensor, WORDS
from verify_scalar_minus_zero_four_nil_secant import reversal_orbit


def native():
    a,b,c,d = range(4)
    odd = mixed_tensor(sp.diag(1,1,0,0))
    keys = sorted({reversal_orbit(w) for w in WORDS})
    unknowns = {k:sp.Symbol("h"+"".join("abcd"[i] for i in k)) for k in keys}
    top = {w:unknowns[reversal_orbit(w)]+odd[w] for w in WORDS}
    rel = [[(1,a,b)],[(1,b,a)],[(1,c,d)],[(1,d,c)],[(1,a,a),(-1,c,c)],[(1,b,b),(-1,d,d)]]
    pairs = list(product(range(4),repeat=2))
    eqs = [sum(co*top[i,j,k,l] for co,i,j in row) for row in rel for k,l in pairs]
    variables = list(unknowns.values())
    solution, = sp.linsolve(eqs,variables)
    subs = dict(zip(variables,solution))
    ids = [(a,a),(b,b),(a,c),(c,a),(b,d),(d,b),(a,d),(d,a),(b,c),(c,b)]
    M = sp.Matrix([[top[i+j].xreplace(subs) for j in ids] for i in ids])
    names = "cccc dddd accc bddd acac bdbd acbd adad bcbc acad acbc adbd bcbd"
    P,Q,m,n,D,E,J,u,v,f1,f2,f3,f4 = sp.symbols(" ".join("h"+k for k in names.split()))
    Ar,Br = P**2-m**2,Q**2-n**2
    pr,pc = [0,2,1,4],[0,3,1,5]
    core = M.extract(pr,pc)
    assert core == sp.diag(sp.Matrix([[P,m],[m,P]]),sp.Matrix([[Q,n],[n,Q]]))
    r,c = [3,5,6,8,7,9],[2,4,6,8,7,9]
    S = M.extract(r,c)-M.extract(r,pc)*core.inv()*M.extract(pr,c)
    Y = sp.Matrix([[f1,f2],[f3,f4]])
    for inds,sign in ((slice(2,4),2),(slice(4,6),-2)):
        assert S[inds,inds] == sp.Matrix([[u,J+sign],[J+sign,v]])
    assert S[2:4,4:6] == sp.zeros(2)
    assert S[2:4,:2] == Y.T and S[:2,4:6] == Y
    X, Z = (P*D-m**2)/Ar,(Q*E-n**2)/Br
    solved = sp.Matrix([
        [(P-D)*(1+X)-(J**2-4)*Q/Br, -(J-2)*X-(J+2)*Z],
        [-(J+2)*X-(J-2)*Z,(Q-E)*(1+Z)-(J**2-4)*P/Ar]])
    assert (S[:2,:2]-solved).applyfunc(sp.cancel) == sp.zeros(2)
    # With J=0,uv=4, the last two sectors have independent nonzero directions.
    matched = M[:6,:6].subs(J,0)
    assert matched[2,5] == 0 and matched[3,5] == 2 and matched[0,5] == 0
    assert matched.extract([0,2],[0,3]).det() == Ar
    assert matched.extract([1,4],[1,5]).det() == Br


def colons():
    dims = {0:[0,0,0,0,0]}
    for m in (1,2,4,8):
        dims[m] = [0,1,3,3,1]
    for m in (3,5,12):
        dims[m] = [0,2,5,4,1]
    for m in (7,13):
        dims[m] = [0,3,6,4,1]
    dims[15] = [0,4,6,4,1]
    table=[(1,0,0,2),(2,0,1,1),(4,0,2,8),(8,0,3,4),(5,4,0,3),(3,1,1,5),
           (12,4,3,5),(7,3,2,13),(13,12,0,7),(15,7,3,15)]
    for m,prev,letter,col in table:
        assert m == prev+(1<<letter) and not prev&(1<<letter)
        delta = [b-a for a,b in zip(dims[prev],dims[m])]
        assert [a-b for a,b in zip((1,4,6,4,1),delta[1:]+[0])] == dims[col]


if __name__=="__main__":
    native()
    colons()
    print("PASS: coincident squarefree axes, all characteristic-zero Schur rows and Koszul colon dimensions")
