"""Cyclic Schur sources at the radical cubic zero, on the finite ratio chart."""
from itertools import product

import sympy as S
from sympy import I

from verify_scalar_quarter_onepoint_radical_cubic import g, h, words


def finite_ratio(t):
    G = {w:g(w) for w in words(3)}
    G["222"] = 0
    for x in "01":
        value = int(x=="0")
        G[x+"22"],G["2"+x+"2"],G["22"+x] = value,t*value,t**2*value
        for y in "01":
            G["2"+x+y] = t*G[x+y+"2"]
    for w in ("001","011","021"):
        G[w] = 0
    H = {w:h(w) for w in words(2)}
    H["02"] = 0

    def four(w):
        x,y = w[:2],w[2:]
        return (G["0"+x]*G["1"+y]-G["1"+x]*G["0"+y]
                +I*(G[x+"0"]*G[y+"1"]-G[x+"1"]*G[y+"0"])
                +G[x+"2"]*H[y]-H[x]*G[y+"2"])

    eqs = {}
    for w in words(4):
        if any(w[i:]+w[:i]<w for i in (1,2,3)):
            continue
        equation = S.expand(four(w[1:]+w[:1])-I*four(w))
        if equation!=0:
            eqs[w] = equation
    variables = dict(zip("012",S.symbols("b c d")))
    quadrics = [S.expand(sum(variables[x]*variables[y]*(G[z+x+y]+G[x+y+z])
                             for x,y in product("012",repeat=2))) for z in "01"]
    quadrics.append(S.expand(sum(variables[x]*variables[y]*G[x+y+"2"]
                                 for x,y in product("012",repeat=2))))
    return eqs,quadrics
