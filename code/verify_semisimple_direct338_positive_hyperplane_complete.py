"""Rebuild eight native tops and verify both monic Ore quotients in PBW coordinates."""

from functools import lru_cache
from itertools import product

import sympy as sp


def native(p, zeta, h):
    a = -p/zeta
    q = sp.Matrix([[0,1],[-p,0]])
    ht = sp.diag(p*h,h)
    kt = ht.inv()*q.T
    top = {}

    def orbit(word, scalar):
        for _ in range(4):
            assert sp.simplify(top.setdefault(word, scalar) - scalar) == 0
            scalar *= 1 if word[-1] == 3 else -1
            word = (word[-1],)+word[:-1]

    orbit((3,3,3,3), 1)
    orbit((0,2,2,2), 1)
    orbit((1,2,1,2), 1)
    orbit((1,1,2,2), -zeta)
    orbit((0,0,0,2), a)
    for i,j in product(range(2), repeat=2):
        orbit((i,j,3,3), q[i,j])
        orbit((i,3,j,3), kt[i,j])
    for i,j,k,ell in product(range(2), repeat=4):
        scalar = q[i,j]*q[k,ell]
        if (i,j,k,ell) in ((1,1,0,0),(0,0,1,1)):
            scalar -= zeta*a
        orbit((i,j,k,ell), scalar)
    pairs = list(product(range(4), repeat=2))
    flatten = sp.Matrix([[top.get(u+v, 0) for v in pairs] for u in pairs])
    rel = sp.zeros(16,6)
    rel[15,0],rel[1,0],rel[4,0] = 1,1,-p
    rel[12,1],rel[3,1] = 1,-p*h
    rel[13,2],rel[7,2] = 1,-h
    rel[8,3],rel[2,3],rel[5,3] = 1,-1,zeta
    rel[9,4],rel[6,4] = 1,-zeta
    rel[10,5],rel[0,5] = 1,a
    assert flatten.rank() == rel.row_join(flatten).rank() == 6
    insert = sp.kronecker_product(rel,sp.eye(4)).row_join(sp.kronecker_product(sp.eye(4),rel))
    assert insert.rank() == 44


def ore(p, zeta, h):
    rules = {(1,0): [(1/p,(0,1)),(1/p,(2,))], (2,0): [(p,(0,2))], (2,1): [(-p,(1,2))]}

    def add(*items):
        result = {}
        for item in items:
            for word, value in item.items():
                result[word] = result.get(word, 0) + value
        return {k: sp.expand(v) for k,v in result.items() if sp.expand(v) != 0}

    def scale(c, item):
        return {k: c*v for k, v in item.items()}

    @lru_cache(maxsize=None)
    def reduce(word):
        for i in range(len(word)-1):
            pair = word[i:i+2]
            if pair in rules:
                return add(*(scale(co,reduce(word[:i]+rep+word[i+2:])) for co,rep in rules[pair]))
        return {word: sp.S.One}

    def mul(a,b):
        return add(*(scale(c*d,reduce(u+v)) for u,c in a.items() for v,d in b.items()))

    unit = {():1}
    gens = tuple({(i,):1} for i in range(3))
    x,y,g = gens
    sig = (x,scale(zeta,y),scale(zeta,g))
    rho = (scale(p*h,x),scale(h,y),g)
    der = (scale(-zeta,mul(y,y)),{},scale(zeta+p,mul(y,mul(y,y))))

    def transform(word, images, diff=None):
        mapped, deriv = unit, {}
        for i in word:
            if diff is not None:
                deriv = add(mul(mapped,diff[i]),mul(deriv,gens[i]))
            mapped = mul(mapped,images[i])
        return mapped if diff is None else deriv

    def apply(elem, images, diff=None):
        return add(*(scale(co,transform(word,images,diff)) for word,co in elem.items()))

    def eq(left,right):
        assert not add(left,scale(-1,right))

    for word, expansion in rules.items():
        for imgs, diff in ((sig,None),(rho,None),(sig,der)):
            eq(transform(word,imgs,diff),add(*(scale(co,transform(v,imgs,diff)) for co,v in expansion)))
    x2 = mul(x,x)
    for i,b in enumerate(gens):
        eq(add(apply(der[i],sig),apply(sig[i],sig,der)),{})
        eq(apply(der[i],sig,der),{})
        eq(mul(x2,b),mul(apply(sig[i],sig),x2))
        eq(mul(g,b),mul(apply(rho[i],rho),g))
    eq(apply(x2,sig),x2)
    eq(apply(x2,sig,der),{})
    eq(apply(g,rho),g)
    eq(mul(y,x2),scale(-1,mul(x2,y)))
    eq(mul(x,mul(y,y)),scale(-1,mul(mul(y,y),x)))


def main():
    for p,zeta in product((sp.I,-sp.I),repeat=2):
        for h in (sp.sqrt(1/p),-sp.sqrt(1/p)):
            native(p,zeta,h)
            ore(p,zeta,h)
    print("PASS complete positive hyperplane: eight signed native tops, exact six relations, cubic ranks and both Ore quotients")


if __name__ == "__main__":
    main()
