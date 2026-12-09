"""Native nilpotent four-tensor and uniform coordinate colons for a squarefree W kernel."""
from functools import cache
from itertools import product

import sympy as sp

from verify_scalar_minus_four_commutators import WORDS, mixed_tensor


def reversal_orbit(w):
    turns = [w[i:] + w[:i] for i in range(4)]
    return min(turns + [v[::-1] for v in turns])


def native():
    nil = sp.zeros(4)
    nil[0, 2] = nil[1, 3] = 1
    odd = mixed_tensor(nil)
    keys = sorted({reversal_orbit(w) for w in WORDS})
    h = {k: sp.Symbol("h" + "".join("abcd"[i] for i in k)) for k in keys}
    top = {w: h[reversal_orbit(w)] + odd[w] for w in WORDS}
    a, b, c, d = range(4)
    rel = [[(c,d)], [(d,c)], [(a,c),(c,a)], [(b,d),(d,b)], [(a,d),(c,b)], [(b,c),(d,a)]]
    pairs = list(product(range(4), repeat=2))
    conditions = [sum(top[i,j,k,l] for i,j in row) for row in rel for k,l in pairs]
    parameters = list(h.values())
    solved, = sp.linsolve(conditions, parameters)
    sol = dict(zip(parameters, solved))
    words = ["aa","ab","ba","bb","cc","dd","ac","ad","bc","bd"]
    ids = [tuple("abcd".index(i) for i in w) for w in words]
    actual = {w: v.xreplace(sol) for w, v in top.items()}
    matrix = sp.Matrix([[actual[i+j] for j in ids] for i in ids])
    p = lambda key: sp.Symbol("h"+key)
    h1,h2,g1,g2,L = [p(s) for s in ("acac","bdbd","cccc","dddd","abab")]
    A,B,C = [p(s) for s in ("abac","abcb","bbbc")]
    cut = matrix.extract([7,8],[0,1,2,3])
    assert cut == sp.Matrix([[A,-B,-2,-C],[-A,-2,B,C]])
    assert sp.expand(cut[:,[1,2]].det()) == -B**2-4
    for j,var in ((0,A),(3,C)):
        m,n = cut[:,[j,1]].det(), cut[:,[j,2]].det()
        assert sp.expand(m+n) in (4*var,-4*var)
    # After A=C=0, B=2i; complex conjugation treats the other root.
    pars = {A:sp.S.Zero,B:2*sp.I,C:sp.S.Zero}
    n = matrix.xreplace(pars)
    piv = [4,5,6,9,7,2]
    other = [0,1,3]
    principal = n.extract(piv,piv)
    assert sp.factor(principal.det()) == -4*g1*g2*h1*h2
    Schur = n.extract(other,other)-n.extract(other,piv)*principal.inv()*n.extract(piv,other)
    must = {p("aaaa"):h1**2/g1+4/h2,p("bbbb"):h2**2/g2+4/h1,
            p("aaab"):0,p("abbb"):0,p("aabb"):0}
    solved_schur, = sp.solve(list(Schur),list(must),dict=True)
    assert set(solved_schur) == set(must) and all(sp.cancel(solved_schur[k]-v)==0 for k,v in must.items())
    assert Schur.xreplace(must).applyfunc(sp.expand) == sp.zeros(3)
    grammar = {w: sp.sympify(sp.sympify(v.xreplace(pars)).xreplace(must)) for w,v in actual.items()}
    assert set().union(*(x.free_symbols for x in grammar.values())) == {h1,h2,g1,g2,L}
    rowpairs = [(c,c),(d,d),(a,c),(b,d),(a,d),(a,b)]
    relations = [
       {(a,a):-h1,(c,c):g1},{(b,b):-h2,(d,d):g2},
       {(a,c):h1,(c,a):-h1,(b,b):2},{(b,d):h2,(d,b):-h2,(a,a):2},
       {(a,b):-2*sp.I,(b,a):-2},
       {(a,b):L,(a,d):-2*sp.I,(b,c):-2,(c,b):2*sp.I,(d,a):2}]
    assert [{v:grammar[u+v] for v in pairs if grammar[u+v]} for u in rowpairs] == relations
    return grammar, (h1,h2,g1,g2), L


def laurent_rank(rows, units):
    # Unit pivots certify the asserted rank at every closed parameter, including L=0.
    if not rows:
        return 0
    mat = [list(r) for r in rows]
    rank = 0
    def unit(v):
        if not v:
            return False
        num, den = sp.fraction(sp.factor(v))
        return not sp.cancel(num/sp.prod(k**num.as_powers_dict().get(k,0) for k in units)).free_symbols and not sp.cancel(
            den/sp.prod(k**den.as_powers_dict().get(k,0) for k in units)).free_symbols
    while len(mat) and len(mat[0]):
        piv = next(((i,j) for i,row in enumerate(mat) for j,val in enumerate(row) if unit(val)),None)
        if piv is None:
            assert not any(sp.cancel(val) for row in mat for val in row)
            break
        i,j = piv
        row = mat.pop(i)
        mat = [[sp.cancel(val - rr[j]*row[k]/row[j]) if rr[j] and row[k] else val
                for k,val in enumerate(rr) if k != j] for rr in mat]
        rank += 1
    return rank


def coordinate_colons(top, units):
    masks = (0,4,8,5,12,13,15)
    table = ((4,0,2,8),(8,0,3,4),(5,4,0,12),(12,4,3,5),(13,12,0,13),(15,13,1,15))
    @cache
    def term(w):
        return [top[w+t] for t in product(range(4),repeat=4-len(w))]
    @cache
    def ideal(mask,d):
        return [term(prefix+(i,)) for i in range(4) if mask&(1<<i)
                for prefix in product(range(4),repeat=d-1)]
    sizes = {m: [0]+[laurent_rank(ideal(m,d),units) for d in range(1,5)] for m in masks}
    for mask,prev,letter,colon in table:
        assert mask == prev+(1<<letter) and not prev&(1<<letter)
        extra = [term((i,letter)) for i in range(4) if colon&(1<<i)]
        assert laurent_rank(ideal(prev,2)+extra,units) == sizes[prev][2]
        delta = [b-a for a,b in zip(sizes[prev],sizes[mask])]
        assert [a-b for a,b in zip((1,4,6,4,1),delta[1:]+[0])] == sizes[colon]
    assert sizes[15] == [0,4,6,4,1]


if __name__ == "__main__":
    top, units, _ = native()
    ij = list(product(range(4), repeat=2))
    assert laurent_rank([[top[(i,j)+tail]+top[(j,i)+tail] for tail in ij] for i,j in ij], units) == 6
    coordinate_colons(top, units)
    print("PASS: native nil-two-block squarefree kernel, five parameters and uniform full-degree Koszul colons")
