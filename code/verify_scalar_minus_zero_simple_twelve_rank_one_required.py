"""Exclude every twelve-arrow flat point whose four stars have rank at least two."""
from itertools import combinations, product
from math import prod

import sympy as sp
from flint import fmpq_mpoly

from verify_scalar_minus_zero_simple_four_binary_projection import OPEN_POLY, RING, encode, singular
from verify_scalar_minus_zero_simple_one_binary import EDGES, Q, SPECTRUM, W, Z, native_blocks
from verify_scalar_minus_zero_simple_ten_singular_sources import ALPHA, BETA, SHAPE, VARIABLES


z, w = RING.gens()
ONE = RING.constant(1)
ROOTS = (0*ONE, ONE, z, w)
DERIVATIVES = [prod(a-b for j,b in enumerate(ROOTS) if j != i) for i,a in enumerate(ROOTS)]
DELTA = z*w*(z-1)*(w-1)*(z-w)
SPECTRAL_OPEN = OPEN_POLY*(1+z+w)*(3-z-w)*(3*z-w-1)*(3*w-z-1)


def polynomial(value):
    return fmpq_mpoly(encode(sp.cancel(value)), RING)


def determinant(rows):
    return sum(rows[0][i]*(rows[1][(i+1)%3]*rows[2][(i+2)%3]
                           -rows[1][(i+2)%3]*rows[2][(i+1)%3]) for i in range(3))


def remove_units(f, opened):
    if not f:
        return f
    while not (g := f.gcd(opened)).is_constant():
        f = f/g
    return f/f.leading_coefficient()


def vertex_data(gram, mixed, curvature, vertex):
    star = [i for i,edge in enumerate(EDGES) if vertex in edge]
    triangle = [5-i for i in star]
    signs = [1 if EDGES[i][0] == vertex else -1 for i in star]
    h = gram.extract(star,triangle)
    m = curvature.extract(triangle,star)*sp.diag(*signs)
    y = [signs[i]/mixed[v,star[i]] for i,v in enumerate(triangle)]
    p = [1/mixed[v,triangle[i]] for i,v in enumerate(star)]
    left, right = h*sp.diag(*y), sp.diag(*p)*m
    trace = sp.expand((left+right).trace())
    coeff = [trace.diff(q) for q in Q]
    assert sp.expand(trace-sum(x*q for x,q in zip(coeff,Q))) == 0
    trace_row = [polynomial(x*Z*W*(Z-1)*(W-1)*(Z-W)) for x in coeff]

    # The marked star alone is normalized. All three opposite-edge coefficients
    # have torus weight zero and can be shared between the vertex calculations.
    fixed = {}
    for i in range(3):
        plus, = [j for j in range(3) if j != i and m[i,j] == h[j,i]]
        minus, = [j for j in range(3) if j != i and m[i,j] == -h[j,i]]
        total = ALPHA/y[i]-h[i,i]
        difference = BETA/p[i]-m[i,i]
        fixed[h[plus,i]] = (total+difference)/2
        fixed[h[minus,i]] = (total-difference)/2
    left, right = left.xreplace(fixed), right.xreplace(fixed)
    n = sp.ones(3,1)
    assert (left.T*n-ALPHA*n).applyfunc(sp.cancel) == sp.zeros(3,1)
    assert (right*n-BETA*n).applyfunc(sp.cancel) == sp.zeros(3,1)
    s, t = SHAPE, sp.Symbol('t')
    shape = sp.Matrix([[-1-s,1,s],[1,-1-t,t],[s,t,-s-t]])
    top = shape*right+left*shape
    pencil = []
    for i,j in product(range(2), repeat=2):
        row = [sp.factor(top[i,j].diff(v)) for v in VARIABLES]
        den = sp.lcm_list([sp.denom(f) for f in row])
        assert remove_units(polynomial(den),OPEN_POLY).is_constant()
        cleared = [sp.cancel(f*den).expand() for f in row]
        pencil.append([[polynomial(f.subs({s:0,t:0})),polynomial(f.diff(s)),polynomial(f.diff(t))]
                       for f in cleared])
    return trace_row, pencil


def saturated_basis(equations, opened):
    source = ('LIB "elim.lib";ring R=0,(z,w),dp;short=0;ideal I='+','.join(map(str,equations))+
              ';ideal G=std(sat(I,ideal('+str(opened)+'))[1]);print("RESULT");print(G);')
    return singular(source)


def check():
    _, gram, mixed, curve = native_blocks(SPECTRUM)
    data = [vertex_data(gram,mixed,curve,i) for i in range(4)]
    rows = [row for row,_ in data]
    assert all(not sum(row[j] for row in rows) for j in range(3))
    den = determinant(rows[:3])
    expected = 2*DELTA**2*(z-w-1)*(z-w+1)*(z+w-1)
    assert den in (expected,-expected)
    dual = [DELTA/d for d in DERIVATIVES]
    assert not sum(dual) and remove_units(sum(DERIVATIVES),OPEN_POLY).is_constant()
    for rest in product((1,-1), repeat=3):
        signs = (1,)+rest
        if signs == (1,1,1,1):
            continue
        a = sum(e*d for e,d in zip(signs,DERIVATIVES))
        b = sum(e*h for e,h in zip(signs,dual))
        assert b and remove_units(b,OPEN_POLY).is_constant()
        assert a
        opened = SPECTRAL_OPEN*a*b
        rhs = [e*(d*b-h*a) for e,d,h in zip(signs,DERIVATIVES,dual)]
        q = [DELTA*determinant([[rhs[i] if j==k else rows[i][j] for j in range(3)] for i in range(3)])
             for k in range(3)]
        curves = []
        for i in range(3):
            coordinates = q+[den*b*DERIVATIVES[i]*signs[i],-den*dual[i]*a*signs[i]]
            shape_rows = [[sum(v*terms[j] for v,terms in zip(coordinates,row)) for j in range(3)]
                          for row in data[i][1]]
            minors = [remove_units(determinant(triple),opened) for triple in combinations(shape_rows,3)]
            basis = saturated_basis(minors,opened)
            assert ',' not in basis
            curves.append(fmpq_mpoly(basis,RING))
        degrees = [f.total_degree() for f in curves]
        expected_degrees = ([10]*3 if signs.count(-1)==2 else
                            [9 if signs[i]!=sorted(signs)[1] else 7 for i in range(3)])
        assert degrees == expected_degrees
        assert saturated_basis(curves,opened) == '1'
    print('PASS: all seven determinant-sign patterns for three rank-two stars with no rank-one star are empty.')


if __name__ == '__main__':
    check()
