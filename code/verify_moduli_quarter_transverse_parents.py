"""A polynomial five-coordinate chart for two transverse positive parent planes."""
from functools import cache
from itertools import combinations, product

import sympy as sp

from verify_moduli_quarter_first_component import smooth_point
from verify_moduli_scalar_sections import cyclic_basis


def parents():
    # Coordinates dual to u,v,s,t, with uv=i vu, st=i ts in the apolar algebra.
    words = list(product(range(4), repeat=4))
    forms = [sp.Matrix([orbit.get(w,0) for w in words]).reshape(16,16)
             for orbit in cyclic_basis(sp.I)]
    e = sp.eye(16)
    relations = sp.Matrix.hstack(e[:,0], e[:,1]-sp.I*e[:,4], e[:,10], e[:,11]-sp.I*e[:,14])
    kernel = sp.Matrix.hstack(*[(m*relations).reshape(64,1) for m in forms]).nullspace()
    assert len(kernel) == 20
    b = sp.symbols("b:20")
    coeffs = sp.Matrix.hstack(*kernel)*sp.Matrix(b)
    m = sum((a*f for a,f in zip(coeffs,forms) if a),sp.zeros(16))
    return m,b


def pfaffians(m):
    @cache
    def pf(indices):
        if not indices:
            return sp.S.One
        return sp.expand(sum((-1)**(j+1)*m[indices[0],k]*pf(indices[1:j]+indices[j+1:])
                             for j,k in enumerate(indices[1:],1)))
    return pf


def transverse_graph():
    """Recover all twenty entries from nine coordinates over the four-unit open chart."""
    m,b = parents()
    prefix = (2,3,8,9,1,11)
    other = (5,6,7,12,13,15)
    pf = pfaffians(m)
    assert pf(prefix) == b[1]*b[3]*b[8]
    assert sp.expand(pf(prefix+(6,12)) - 2*b[1]*b[3]*(b[10]*b[2]-b[8]**2)) == 0
    assert [m[a,c] for a,c in ((2,3),(2,6),(1,11),(1,6))] == [b[1],b[3],sp.I*b[8],b[2]]
    weights = sp.Matrix([[2,0,1,1],[1,1,2,0],[1,1,1,1],[1,2,1,0]])
    assert weights.det() == 4
    normalized = m.xreplace({b[j]:1 for j in (1,2,3,8,10)})
    pf = pfaffians(normalized)
    rows = [pf(prefix+pair) for pair in combinations(other,2)]
    solved = {10: sp.S.One}
    for j in (19,17,14,12,16,9,11,15,18,13):
        # Every elimination uses a nonzero constant, so includes every closed point.
        eq = min((f for f in rows if f.diff(b[j]) and not f.diff(b[j]).free_symbols),
                 key=lambda f: len(f.as_ordered_terms()))
        val = sp.expand(b[j]-eq/eq.diff(b[j]))
        rows = [sp.expand(f.subs(b[j],val)) for f in rows]
        solved[j] = val
        solved = {k: sp.expand(value.subs(b[j],val)) for k,value in solved.items()}
    assert not any(rows)

    # The four independent column weights make the torus lift of each monomial unique.
    coordinates = []
    degrees = []
    entries = m.todok()
    for x in b:
        row,col = next(key for key,z in entries.items() if z.coeff(x) and z == z.coeff(x)*x)
        coordinates.append((row,col,m[row,col].coeff(x)))
        word = divmod(row,4) + divmod(col,4)
        degrees.append(sp.Matrix([word.count(k) for k in range(4)]))
    units,free = (1,2,3,8),(0,4,5,6,7)
    inverse = sp.Matrix.hstack(*(degrees[j] for j in units)).inv()
    formulas = {}
    for j,polynomial in solved.items():
        terms = []
        for monomial,c in sp.Poly(polynomial,*(b[k] for k in free)).terms():
            known_weight = sum((p*degrees[k] for k,p in zip(free,monomial)),sp.zeros(4,1))
            powers = inverse*(degrees[j]-known_weight)
            assert all(p.is_Integer for p in powers)
            terms.append(c * sp.prod(b[k]**p for k,p in zip(free,monomial))
                           * sp.prod(b[k]**p for k,p in zip(units,powers)))
        formulas[j] = sp.Add(*terms)
    return m,b,coordinates,formulas


def chart():
    _,b,_,formulas = transverse_graph()
    assert formulas[10] == b[8]**2/b[2]
    assert set(formulas) == set(range(9,20))


def first_form_intersection():
    m = smooth_point().to_Matrix()
    u = sp.Symbol('u')
    field_poly = sp.Poly(u*u-3*u+1,u,modulus=97)
    def reduce(q):
        return sp.Poly(q,u,modulus=97).rem(field_poly).as_expr()
    v = sp.Matrix([0,u,-1,0])
    l = sp.Matrix([3-u,0,3-u,1])
    w = sp.Matrix([0,3-u,-1,0])
    n = sp.Matrix([u,0,u,1])
    change = sp.Matrix.hstack(v,l,w,n)
    k = sp.kronecker_product(change,change)
    m = (k.T*m*k).applyfunc(reduce)
    assert all(reduce(m[j,1]-22*m[j,4]) == reduce(m[j,11]-22*m[j,14]) == 0 for j in range(16))
    for a,c in ((2,3),(2,6),(1,11)):
        assert sp.gcd(sp.Poly(m[a,c],u,modulus=97),field_poly).degree() == 0


if __name__ == '__main__':
    chart()
    first_form_intersection()
    print('PASS transverse positive pairs: affine five-space and first-form intersection')
