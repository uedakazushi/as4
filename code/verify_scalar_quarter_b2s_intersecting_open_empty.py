"""Recover the open common-parent graph, its original bordered Pfaffian, and the symmetric obstruction."""
from functools import cache
from math import prod

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from scalar_quarter_b2s_intersecting_open_graph import PIVOTS, graph
from scalar_quarter_b2s_intersecting_words import c,e,h,l,parent_data,phases,r


def check():
    source, parameters = graph()
    field = GaussianMultivariateFunctionField(r,e)
    values = {s:field.from_fraction_field(source,f) for s,f in parameters.items()}
    zero,one = field.zero,field.one

    @cache
    def terms(f):
        symbols = tuple(sorted(f.free_symbols,key=str))
        if not symbols:
            return symbols,[((),field(f))]
        return symbols,[(m,field(cf)) for m,cf in sp.Poly(f,*symbols,extension=sp.I).terms()]
    def evaluate(f, substitutions):
        symbols, encoded = terms(f)
        return sum((cf*prod(substitutions[s]**n for s,n in zip(symbols,m) if n)
                    for m,cf in encoded),zero)

    rows,words = parent_data("x")
    unknown = phases[4:]
    origin = dict.fromkeys(unknown,0)
    linear = {}
    for _,key in PIVOTS:
        row = rows[key]
        linear[key] = [evaluate(row.coeff(x),values) for x in unknown]+[
                       evaluate(row.subs(origin,simultaneous=True),values)]
    for n,key in PIVOTS:
        col = n-4
        pivot = linear[key][col]
        normalized = [q/pivot for q in linear[key]]
        linear[key] = normalized
        for other,line in linear.items():
            if other!=key and line[col]:
                linear[other] = [x-line[col]*y for x,y in zip(line,normalized)]
    phase_values = {phases[n]:-linear[key][-1] for n,key in PIVOTS}
    phase_values[phases[9]] = zero
    slopes = {phases[n]:-linear[key][5] for n,key in PIVOTS}
    slopes[phases[9]] = one

    @cache
    def word(s):
        f = words[s]
        return (evaluate(f,{**values,**phase_values}),
                sum((a*evaluate(f.coeff(z),values) for z,a in slopes.items() if a and f.coeff(z)),zero))

    @cache
    def expansion(s):
        result = {"":one}
        for a in s:
            terms = {"x":one,"y":values[h],"z":values[c],"w":values[l]} if a=="E" else {a:one}
            result = {u+v:x*y for u,x in result.items() for v,y in terms.items()}
        return result

    sym = {"ZSW":("zw","wz"),"YZS":("yz","zy"),"YWS":("yw","wy")}
    @cache
    def pair(a,b):
        if a in sym or b in sym:
            pairs = [pair(u,v) for u in sym.get(a,(a,)) for v in sym.get(b,(b,))]
            return [sum((p[j] for p in pairs),zero) for j in (0,1)]
        result = [zero,zero]
        for s,value in expansion(a+b).items():
            for j,f in enumerate(word(s)):
                result[j] += value*f
        return result

    @cache
    def pf(coords):
        if not coords:
            return [one]
        out = [zero]*(len(coords)//2+1)
        for k in range(1,len(coords)):
            a = pair(coords[0],coords[k])
            if any(a):
                for j,b in enumerate(pf(coords[1:k]+coords[k+1:])):
                    for m,v in enumerate(a):
                        if v and b:
                            out[j+m] += (-1)**(k+1)*v*b
        while len(out)>1 and not out[-1]:
            out.pop()
        return out

    border = pf(("EE","Ez","Ew","zw","wz","yz","zy","yw"))
    symmetric = pf(("EE","Ez","Ew","ZSW","YZS","YWS"))
    t = sp.Symbol("t")
    assert len(border)==2 and len(symmetric)==2
    assert border[1] == values[r]**3*values[t]**2
    assert symmetric[0]*border[1] == symmetric[1]*border[0]


if __name__=="__main__":
    check()
    print("PASS original open intersecting balanced parents force the symmetric Pfaffian to vanish at every finite ordinary ratio")
