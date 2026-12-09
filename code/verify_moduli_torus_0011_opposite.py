"""Both marked planes have opposite Nakayama eigenvalues: ranks and four phase charts."""
from itertools import permutations

import sympy as sp

from semisimple_eighth_root_support import normalized, source
from verify_moduli_cy_external_components import check_tangent
from verify_semisimple_eighth_root_odd import WORDS


def negative_determinant():
    a = sp.Symbol('a',nonzero=True)
    i = sp.I
    relations = sp.zeros(16,6)
    terms = [((0,1,1),(1,0,i)),((2,2,1),(3,3,1)),
             ((2,0,1),(1,3,1)),((2,1,1),(0,3,-i*a)),
             ((3,0,1),(1,2,i)),((3,1,1),(0,2,-a))]
    for col,row in enumerate(terms):
        for u,v,coef in row:
            relations[4*u+v,col] = coef
    check_tangent("E",relations,{a:2},(44,45,14,1,15),field=sp.QQ_I)


def positive_determinant():
    masks = [(255,),(1720,1721,1976,1977,2040,3771,4027,16120,16376,46350),(751,)]
    allowed = []
    for words,section in zip(WORDS,masks):
        for mask in section:
            active = [w for j,w in enumerate(words.split()) if mask >> j & 1]
            if any(all(sum(p[ord(c)-97] for c in w) == 2 for w in active)
                   for p in set(permutations((0,0,1,1)))):
                allowed.append(mask)
    assert allowed == [1720,1976,46350]
    orbits = source(7,1)[0]
    active,basis = normalized(orbits,46350)
    assert basis == [1,2,3]
    primitive = sp.Symbol('xi')
    field = sp.QQ.alg_field_from_poly(sp.Poly(primitive**8+1,primitive),'xi')
    xi = field.unit
    u = xi**2
    r,t = (u+u**-1)*xi**3,u**3
    assert r*r == 2*u**3 and t*t == -u**2
    coeff = {1:field.one,2:field.one,3:field.one,8:r,13:r,15:t,12:-u**2*t,10:u**3*t}
    nu = (1,3,5,7)
    deg = sp.Matrix([orbits[j][0] for j in basis]).T
    signs = []
    for k in range(0,16,2):
        perm = [nu.index((n+(k if j % 2 == 0 else -k)) % 8) for j,n in enumerate(nu)]
        entries = {}
        for j in active:
            for word,phase in orbits[j][2]:
                adjustment = sum(l for l,h in enumerate(word) if h % 2 == 0)
                entries[tuple(perm[h] for h in word)] = coeff[j]*u**(phase//2)*xi**(-k*adjustment)
        vals = {j:entries[orbits[j][2][0][0]] for j in active}
        canonical = {}
        for j in active:
            exponents = deg.gauss_jordan_solve(sp.Matrix(orbits[j][0]))[0]
            assert all(x.is_Integer for x in exponents)
            value = vals[j]
            for l,n in zip(basis,exponents):
                value /= vals[l]**int(n)
            canonical[j] = value
        v,w = canonical[13],canonical[15]
        assert canonical[8] == v and canonical[12] == -u**2*w and canonical[10] == u**3*w
        assert v in (r,-r) and w in (t,-t)
        signs.append((1 if v == r else -1,1 if w == t else -1))
    assert signs == [(1,1),(1,1),(-1,-1),(1,-1),(-1,1),(-1,1),(1,-1),(-1,-1)]


if __name__ == '__main__':
    negative_determinant()
    positive_determinant()
    print('PASS: negative determinant E, order-eight marked supports, and transitive coefficient phases.')
