"""Exclude rank-one stars on all twelve-arrow spectra containing their centroid."""
from itertools import combinations_with_replacement

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_scalar_minus_zero_simple_four_binary_projection import encode, singular
from verify_scalar_minus_zero_simple_one_binary import OPEN, Q, SPECTRUM, W, Z
from verify_scalar_minus_zero_simple_ten_singular_sources import multiply
from verify_scalar_minus_zero_simple_twelve_rank_one_spectral import blocks


def linear_pivots(h, m, p, y):
    for i in range(3):
        j, l = [j for j in range(3) if j != i]
        r = p[j, j]*m[j, i].diff(h[i, j])
        v = p[l, l]*m[l, i].diff(h[i, l])
        yield i, j, l, r, v, sp.factor(y[j]*v-y[l]*r)


def triangle_matrix(b, e, y):
    entries = sorted(b.free_symbols, key=str)
    rows, _ = sp.linear_eq_to_matrix(list(sp.ones(1,3)*e)+list(b*y), entries)
    return entries, rows


def check_pivots():
    h, m, b, e, p, y = blocks(SPECTRUM)
    _, rows = triangle_matrix(b,e,y)
    determinants = [row[-1] for row in linear_pivots(h,m,p,y)]
    determinants.append(sp.factor(rows.det(method='domain-ge')))
    units = sp.prod(OPEN)
    for determinant in determinants:
        assert determinant != 0
        for pol in sp.fraction(determinant):
            for factor,_ in sp.factor_list(pol)[1]:
                assert sp.Poly(units,Z,W).rem(sp.Poly(factor,Z,W)).is_zero


def equations(zvalue, wvalue=W, parameters=(W,), rank_one_neighbours=()):
    h, m, b, e, p, y = blocks((0,1,zvalue,wvalue))
    k = sp.Symbol('k')
    domain = fmpq_mpoly_ctx.get(tuple(map(str, (*parameters,*Q,k))))
    open_product = sp.factor(sp.prod(OPEN).xreplace({Z:zvalue,W:wvalue}))
    units = sp.prod(sp.fraction(open_product))

    def poly(value):
        return fmpq_mpoly(encode(sp.cancel(value)), domain)

    def scaled(matrix, den):
        return [[poly(den*v) for v in row] for row in matrix.tolist()]

    def denominator(matrices):
        den = sp.lcm_list([sp.denom(sp.factor(v)) for m in matrices for v in m])
        assert sp.rem(units, sp.Poly(den,*parameters).sqf_part().as_expr(),*parameters) == 0
        return den

    solution = {}
    for i,j,l,r,v,det in linear_pivots(h,m,p,y):
        rhs1, rhs2 = -k-y[i]*h[i,i], k-p[i,i]*m[i,i]
        solution[h[i,j]] = sp.factor((rhs1*v-y[l]*rhs2)/det)
        solution[h[i,l]] = sp.factor((y[j]*rhs2-r*rhs1)/det)
    h, mixed = h.xreplace(solution), p*m.xreplace(solution)*sp.diag(*y)
    d = denominator([h,mixed])
    h, mixed = scaled(h,d), scaled(mixed,d)
    d = poly(d)

    def minus_identity(matrix):
        return [[matrix[i][j]-(d*d if i==j else 0) for j in range(3)] for i in range(3)]

    top = minus_identity(multiply(h,list(zip(*mixed))))
    bottom = minus_identity(multiply(list(zip(*h)),mixed))
    target = top[0]+[row[0] for row in bottom]
    entries, rows = triangle_matrix(b,e,y)
    inverse = (rows.inv()*sp.diag(1,1,1,1/y[0],1/y[0],1/y[0])).applyfunc(sp.factor)
    scale_b = denominator([inverse])
    solved = {v: -sum(c*a for c,a in zip(row,target)) for v,row in zip(entries,scaled(inverse,scale_b))}
    triangle = [[solved[v] for v in row] for row in b.tolist()]
    scale_b = poly(scale_b)
    d2 = denominator([p,y])
    yscaled = [poly(v*d2) for v in y]
    pscaled = scaled(p,d2)
    d2 = poly(d2)
    signed = [[triangle[i][j]*poly(e[i,j]/(p[i,i]*p[j,j]*b[i,j])) for j in range(3)] for i in range(3)]
    energy = multiply(pscaled,signed,pscaled)
    lower = multiply(list(zip(*h)),energy)
    rest = multiply(triangle,list(zip(*mixed)))
    even, odd = [], []
    for i in range(3):
        for j in range(3):
            even.append(scale_b*d2**2*top[i][j]+sum(row[j] for row in energy))
            even.append(scale_b*d2**2*bottom[i][j]+sum(v*u for v,u in zip(triangle[i],yscaled))*yscaled[j])
            odd.append(lower[i][j]+d2**2*rest[i][j])
    for v in rank_one_neighbours:
        across = [j for j in range(3) if j != v]
        even.extend(triangle[i][j]-scale_b*h[v][i]*h[v][j] for i,j in combinations_with_replacement(across,2))
    spectral_units = poly(units)

    def normalize(values):
        values = [v for v in values if v]
        for i,f in enumerate(values):
            while not (divisor := f.gcd(spectral_units)).is_constant():
                f = f/divisor
            values[i] = f
        return values

    required = [h[i][j] for i in range(3) for j in range(3) if i!=j]
    required += [triangle[i][j] for i in range(3) for j in range(i,3)]
    return normalize(even), normalize(odd), required, units


def spectral_factorization(even, odd, units):
    columns = {(): 0}
    rows = []
    quadratic = list(combinations_with_replacement(range(4),2))
    for equations,multipliers in [(even,[()]+quadratic),(odd,[(i,) for i in range(4)])]:
        for f in equations:
            coefficients = {}
            for powers,c in f.terms():
                word = tuple(i for i,n in enumerate(powers[1:]) for _ in range(n))
                coefficients.setdefault(word,[]).append(f'({c})*w^{powers[0]}')
            for multiplier in multipliers:
                terms = []
                for word,coeff in coefficients.items():
                    col = columns.setdefault(tuple(sorted(word+multiplier)),len(columns))
                    terms.append('('+'+'.join(coeff)+')*gen('+str(col+1)+')')
                rows.append('+'.join(terms))
    assert (len(rows),len(columns)) == (168,46)
    src = ('LIB "elim.lib";ring R=0,(w),dp;short=0;module M='+','.join(rows)+';module A=gen(1);'
           'ideal G=std(sat(ideal(matrix(modulo(A,M))),ideal('+encode(units)+'))[1]);print("RESULT");print(G);')
    return sp.factor_list(sp.sympify(singular(src).replace('^','**')), W)[1]


def check_line(zvalue, expected):
    even, odd, required, units = equations(zvalue)
    factors = spectral_factorization(even,odd,units)
    assert {f for f,power in factors if power==1} == set(expected) and len(factors)==len(expected)
    for f, _ in factors:
        minimal = sp.Poly(f,W).monic().as_expr().subs(W,sp.Symbol('a'))
        src = ('ring R=(0,a),(q0,q1,q2,k),dp;minpoly='+encode(minimal)+';number w=a;'
               'ideal I='+','.join(map(str,even+odd))+';ideal G=std(I);ideal U='+','.join(map(str,required))+
               ';print("RESULT");print(reduce(U['+str(expected[f])+'],G));')
        assert singular(src) == '0'


if __name__ == '__main__':
    check_pivots()
    check_line(-1-W, {W**2-W-1:2, W**2+1:2, W**2+W-1:3, W**2+W+1:1,
                      W**2+2*W+2:1, W**2+3*W+1:1, 2*W**2+2*W+1:1})
    check_line(3-W, {W**2-4*W+5:2, W**2-3*W+1:3, W**2-3*W+3:11,
                     W**2-2*W+2:1, 2*W**2-6*W+5:1})
    print('PASS: rank-one stars are excluded for every twelve-arrow spectrum containing its centroid.')
