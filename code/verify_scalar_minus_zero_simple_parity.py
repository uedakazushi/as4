"""Exhaust the bad rank-two complementary pair blocks of a four-eigenline parity tensor."""
from itertools import combinations,permutations,product

import sympy as sp
from sympy.polys.matrices import DomainMatrix


LETTERS=range(4)
PARTITIONS=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
NECKLACES=tuple((0,)+p for p in permutations((1,2,3)))
COEFFICIENTS=sp.symbols("a b c d e f")


def native_blocks():
    def entry(word):
        k=word.index(0)
        return COEFFICIENTS[NECKLACES.index(word[k:]+word[:k])]
    return [sp.Matrix([[entry(u+v) for v in (q,q[::-1])] for u in (p,p[::-1])])
            for p,q in PARTITIONS]


def branches(m):
    a,b,c,d=list(m)
    return {"orth+":(d-a,c+b), "orth-":(d+a,c-b),
            "left+":(c-sp.I*a,d-sp.I*b), "left-":(c+sp.I*a,d+sp.I*b),
            "right+":(b-sp.I*a,d-sp.I*c), "right-":(b+sp.I*a,d+sp.I*c),
            "row0":(a,b),"row1":(c,d),"col0":(a,c),"col1":(b,d)}


def check():
    blocks=native_blocks()
    options=[branches(m) for m in blocks]
    count=0
    for tags in product(*options):
        equations=[f for row,tag in zip(options,tags) for f in row[tag]]
        m,_=sp.linear_eq_to_matrix(equations,COEFFICIENTS)
        kernel=DomainMatrix.from_Matrix(m).convert_to(sp.QQ_I).nullspace().to_Matrix()
        if kernel.rows==0:
            continue
        coords=sp.symbols("c:"+str(kernel.rows))
        generic=kernel.T*sp.Matrix(coords)
        subst=dict(zip(COEFFICIENTS,generic))
        matrices=[p.subs(subst).applyfunc(sp.expand) for p in blocks]
        def cross_ok(p):
            a,b,c,d=list(p)
            return sp.expand(a-b+c-d)!=0 and sp.expand(a+b-c-d)!=0
        if not all(cross_ok(p) for p in matrices):
            continue
        if any(tag.startswith("orth") and sp.expand(p.det())==0 for tag,p in zip(tags,matrices)):
            continue
        count+=1
        monomial=set()
        for tag,m,(p,q) in zip(tags,matrices,PARTITIONS):
            if tag.startswith(("row","col")):
                for j in range(2):
                    if m[1-j,:]==sp.zeros(1,2):
                        monomial.add((p,p[::-1])[j])
                    if m[:,1-j]==sp.zeros(2,1):
                        monomial.add((q,q[::-1])[j])
        assert any(b==c for a,b in monomial for c,d in monomial),tags
    assert count==128
    for x in COEFFICIENTS:
        assert any(not m.has(x) for m in blocks)


if __name__=="__main__":
    check()
    print("PASS all 1000 complementary charts; every surviving bad chart forces a two-edge monomial chain")
