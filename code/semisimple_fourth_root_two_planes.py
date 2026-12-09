"""Cyclic source and its alternating pure block for (i,i,-i,-i)."""
from itertools import product
import sympy as S

from semisimple_direct321_rank_one_support import cyclic_orbits

ORBITS=cyclic_orbits((2,2),4,(1,3))
X=S.symbols("c:32")
assert len(ORBITS)==len(X)
COEFFICIENTS={"".join("abcd"[j] for j in word):X[i]*S.I**(ph//2)
              for i,o in enumerate(ORBITS) for word,ph in o[2]}
PURE=("aa","ab","ba","bb","cc","cd","dc","dd")
MIXED=("ac","ad","bc","bd","ca","da","cb","db")


def flatten(words):
    return S.Matrix([[COEFFICIENTS.get(p+q,0) for q in words] for p in words])


EVEN=flatten(PURE)
ODD=flatten(MIXED)
K=ODD[:4,:4]
H0=S.eye(2)
H1=S.Matrix([[0,1],[-1,0]])


def both_pure(H):
    U=S.Matrix([[1,0],[0,1],[0,S.I],[0,0]])
    V=U.conjugate()
    G=U*H*V.T
    replacements={X[0]:1,X[29]:1,**{X[j]:0 for j in (1,6,30,31)}}
    for i,j in product(range(4),repeat=2):
        entry=EVEN[i,j+4]
        var,=entry.free_symbols
        replacements[var]=G[i,j]/entry.coeff(var)
    f=EVEN.subs(replacements)
    assert f+f.T==S.zeros(8) and f.rank()==2
    return f,ODD.subs(replacements),replacements
