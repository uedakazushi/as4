"""The double binary kernel and normal parameters for all scalar-minus nil two-blocks."""
from itertools import product

import sympy as sp

from verify_scalar_minus_four_commutators import WORDS, mixed_tensor
from verify_scalar_minus_zero_four_nil_secant import reversal_orbit


def double_kernel():
    nil = sp.zeros(4)
    nil[0, 2] = nil[1, 3] = 1
    odd = mixed_tensor(nil)
    keys = sorted({reversal_orbit(w) for w in WORDS})
    hs = {w:sp.Symbol("h"+"".join("abcd"[i] for i in w)) for w in keys}
    top = {w:hs[reversal_orbit(w)]+odd[w] for w in WORDS}
    a,b,c,d = range(4)
    rel = [[(1,c,c)],[(1,c,d),(-1,d,c)],[(1,a,c),(1,c,a)],[(1,b,d),(1,d,b)],
           [(1,a,d),(1,c,b)],[(1,b,c),(1,d,a)]]
    pairs = list(product(range(4),repeat=2))
    eqs = [sum(co*top[i,j,k,l] for co,i,j in row) for row in rel for k,l in pairs]
    variables = list(hs.values())
    solution, = sp.linsolve(eqs,variables)
    subs = dict(zip(variables,solution))
    ids = [(a,a),(a,b),(b,a),(b,b),(c,d),(d,d),(a,c),(a,d),(b,c),(b,d)]
    M = sp.Matrix([[top[i+j].xreplace(subs) for i in ids] for j in ids])
    piv = [4,5,7,9]
    g,h = sp.symbols("hcddd hbcbd")
    assert M.extract(piv,piv).det() == g**2*h**2
    radicals = sp.Matrix.vstack(M[6,:],M[7,:]-M[8,:])
    assert radicals[:,4:] == sp.zeros(2,6)
    A,B,C = sp.symbols("habac habcb hbbbc")
    block = radicals[:,:4]
    assert block == sp.Matrix([[0,A,-A,2],[2*A,2-B,-2-B,-2*C]])
    assert block[:,[0,3]].det() == -4*A
    assert (block[:,[2,3]].det()-block[:,[1,3]].det()).subs(A,0) == 8


def normal_parameters():
    P,Q,S,T,L,r,t = sp.symbols("P Q S T L r t",nonzero=True)
    new = [t*t*P,t*t*Q,t*S/r**2,t*r**2*T,t*L]
    def invariants(p,q,s,u,l):
        return q/p,s*u/p,l**2/p
    assert invariants(*new) == invariants(P,Q,S,T,L)
    a,b,c,d = range(4)
    v = sp.I
    mixed = {(d,a):2,(a,d):-2*v,(c,b):2*v,(b,c):-2,(a,b):L}
    swapped = {(i^1,j^1):co.xreplace({v:-v}) if isinstance(co,sp.Basic) else co
               for (i,j),co in mixed.items()}
    # Compare after the native relation ba=-i ab.
    swapped[a,b] = -v*swapped.pop((b,a))
    assert swapped == {k:-v*co for k,co in mixed.items()}


if __name__ == "__main__":
    double_kernel()
    normal_parameters()
    print("PASS: double W kernel excluded by native volume; nil-two-block normal moduli and involution")
