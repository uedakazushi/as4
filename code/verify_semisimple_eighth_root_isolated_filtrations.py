"""Certify Koszul Frobenius duals by full-degree coordinate colons at two order-eight points."""
from functools import cache
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_x_full22 import exact_hilbert_from_coefficients


def presentations(u):
    return [
        [[(0,2,1),(2,0,u),(3,3,-1)], [(1,1,1),(2,0,u**3-u),(3,3,1)],
         [(0,1,1),(2,3,-u)], [(1,0,1),(3,2,-u)], [(0,0,1),(2,2,u**2),(3,1,-u**3)],
         [(1,3,1),(2,2,1-u**2),(3,1,u**3)]],
        [[(0,3,1),(2,1,1)], [(1,2,1),(3,0,-1)], [(0,2,1),(2,0,u**3),(3,3,1)],
         [(1,1,1),(2,0,u**3+u),(3,3,-u**2)], [(0,0,1),(2,2,1),(3,1,-u**3)],
         [(1,3,1),(2,2,1+u**2),(3,1,u)]],
    ]


def check_filtration(relations, field, table):
    native = DomainMatrix({i:{4*a+b:field.convert(c) for a,b,c in row}
                           for i,row in enumerate(relations)}, (len(relations),16),field)
    assert native.rank() == 6
    dual = [[(j//4,j%4,c) for j,c in row.items()] for row in native.nullspace().to_dod().values()]
    dimensions, _ = exact_hilbert_from_coefficients(dual,field,5)
    assert dimensions == [1,4,6,4,1,0]
    all_words = list(product(range(4),repeat=4))
    index = {w:j for j,w in enumerate(all_words)}
    rows = [{index[ctx[:pos]+(a,b)+ctx[pos:]]:c for a,b,c in row}
            for row in dual for pos in range(3) for ctx in product(range(4),repeat=2)]
    kernel = DomainMatrix(dict(enumerate(rows)), (len(rows),256),field).nullspace()
    assert kernel.shape == (1,256)
    top = kernel.to_list()[0]

    @cache
    def contraction(prefix):
        return [top[index[prefix+tail]] for tail in product(range(4),repeat=4-len(prefix))]

    @cache
    def ideal(mask, degree):
        rows = [contraction(word+(j,)) for word in product(range(4),repeat=degree-1)
                for j in range(4) if mask & (1<<j)]
        width = 4**(4-degree)
        rref, pivots = DomainMatrix(rows,(len(rows),width),field).to_sparse().rref()
        return rref.extract(range(len(pivots)),range(width))

    @cache
    def sizes(mask):
        return [0,*(ideal(mask,d).shape[0] for d in range(1,5))]

    assert sizes(15) == [0,4,6,4,1]  # Perfect complementary pairings in all degrees.
    ideals = {0,*(entry[0] for entry in table)}
    assert 15 in ideals
    for mask, previous, letter, colon in table:
        assert previous in ideals and colon in ideals
        assert mask == previous+(1<<letter) and not previous & (1<<letter)
        target = ideal(previous,2)
        for j in range(4):
            if colon & (1<<j):
                new = DomainMatrix([contraction((j,letter))],(1,16),field).to_sparse()
                assert target.vstack(new).rank() == target.shape[0]
        quotient = [a-b for a,b in zip(sizes(mask),sizes(previous))]
        assert [n-y for n,y in zip(dimensions[:5],quotient[1:]+[0])] == sizes(colon)


if __name__ == "__main__":
    x = sp.Symbol("x")
    field = sp.QQ.algebraic_field(sp.CRootOf(x**4+1,0))
    p, q = presentations(field.unit)
    common = [(5,1,2,10),(10,8,1,5),(15,7,3,15)]
    check_filtration(p,field,common+[(1,0,0,8),(8,0,3,1),(2,0,1,4),(4,0,2,2),
                                     (7,5,1,14),(14,10,2,7)])
    check_filtration(q,field,common+[(1,0,0,2),(2,0,1,1),(4,0,2,8),(8,0,3,4),
                                     (7,5,1,11),(11,10,0,7)])
    print("PASS both isolated eighth-root presentations have Koszul Frobenius duals by nine exact colons")
