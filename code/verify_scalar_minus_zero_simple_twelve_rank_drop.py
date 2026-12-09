"""Exclude all rank drops and all centroid rank-two stars on twelve arrows."""
from itertools import combinations_with_replacement

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_scalar_minus_zero_simple_four_binary_projection import encode, singular
from verify_scalar_minus_zero_simple_one_binary import OPEN, SPECTRUM, W, Z, native_blocks
from verify_scalar_minus_zero_simple_ten_singular_sources import SHAPE, VARIABLES, multiply, pencil
from verify_scalar_minus_zero_simple_twelve_dense_spectral import R, S2, T2, cofactors, fibre_module, s, t, w, z


U = sp.Symbol('u')
SPECTRAL_OPEN = U*(U-1)*(U+1)*(U-3)*(U+3)*(U**2+3)
PIVOT_OPEN = (U**2-5)*(3*U**2+5)


def conic_data():
    a, h, m, p, y, top = pencil(dense=True)
    spec = {Z: (U+1)**2/4, W: (U-1)**2/4}
    s, t = (sp.factor(value.xreplace(spec)) for value in (S2, T2))
    choice = spec | {SHAPE: s, sp.Symbol('t'): t}
    open_product = sp.factor(sp.prod(OPEN).xreplace(spec)*(1+spec[Z]+spec[W])*s*t*(1+s)*(1+t)*(s+t)*(s+t+s*t))
    num, den = sp.fraction(open_product)
    assert sp.Poly(num*den, U).sqf_part().monic() == sp.Poly(SPECTRAL_OPEN, U).monic()
    rows = [[sp.factor(top[i,j].diff(v).xreplace(choice)) for v in VARIABLES]
            for i in range(2) for j in range(2)]
    rows = sp.Matrix(rows)
    indices = [0, 1, 2]
    pivot = rows.extract(indices, [1, 2, 3])
    assert sp.factor(pivot.det()-192*U**2*(U+3)*PIVOT_OPEN/((U-3)**2*(U-1)**6*(U+1)**3)) == 0
    values = -pivot.inv()*rows.extract(indices, [0, 4])*sp.Matrix([VARIABLES[0], 1])
    solved = {VARIABLES[i]: sp.factor(v) for i, v in zip([1, 2, 3], values)} | {VARIABLES[4]: 1}
    assert solved[VARIABLES[3]] == -sp.Rational(1, 3)
    assert (rows*sp.Matrix([solved.get(v,v) for v in VARIABLES])).applyfunc(sp.factor) == sp.zeros(4, 1)
    _, gram, _, curve = native_blocks(SPECTRUM)
    triangle = (5, 4, 3)
    return (a, h, m, sp.diag(*p), sp.diag(*y), gram.extract(triangle, triangle),
            curve.extract(triangle, triangle)), choice, solved


def moment_module(blocks, choice, solved, exceptional, centroid=False):
    # beta is nonzero. Divide the five inner variables by beta and the triangle by beta squared.
    inner = list(VARIABLES[:-1]) if exceptional else [VARIABLES[0]]
    substitution = {VARIABLES[4]: 1} if exceptional else solved
    lower = sorted(blocks[5].free_symbols, key=str)
    parameters = [W, SHAPE] if centroid else [U]
    ring = fmpq_mpoly_ctx.get(tuple(map(str,[*parameters,*inner,*lower])))

    def poly(value):
        return fmpq_mpoly(encode(sp.cancel(value)), ring)

    opens = SPECTRAL_OPEN if exceptional else SPECTRAL_OPEN*PIVOT_OPEN
    if centroid:
        opens = W*(W-1)*(W+1)*(W+2)*(2*W+1)
    units = poly(opens)

    def matrix(value):
        value = value.xreplace(choice).xreplace(substitution).applyfunc(sp.factor)
        den = sp.lcm_list([sp.denom(v) for v in value])
        assert sp.rem(opens, sp.Poly(den, parameters[0]).sqf_part().as_expr(), parameters[0]) == 0
        return [[poly(den*value[i,j]) for j in range(3)] for i in range(3)], poly(den)

    (a,ad),(h,hd),(m,md),(p,pd),(y,yd),(b,_),(e,_) = map(matrix, blocks)
    mt, ht = list(zip(*m)), list(zip(*h))
    alpha = poly(substitution.get(VARIABLES[3], VARIABLES[3]))
    linear = [()] + [(i,) for i in range(len(inner))]
    groups = []
    if exceptional:
        quadratic = linear + list(combinations_with_replacement(range(len(inner)), 2))
        quadratic += [(i,) for i in range(len(inner), len(inner)+len(lower))]
        groups.append((multiply(a,p,m),ad*pd*md,multiply(h,y,a),hd*yd*ad,False,quadratic,2))
    groups.extend([
        (multiply(a,p,e,p),ad*pd**2,multiply(h,y,mt,p),hd*yd*md*pd,True,linear,3),
        (multiply(ht,p,m,y),hd*pd*md*yd,multiply(b,y,a,y),yd**2*ad,True,linear,3),
        (multiply(ht,p,e,p),hd*pd**2,multiply(b,y,mt,p),yd*md*pd,False,[()],3),
    ])
    columns = {(): 0}
    relations = []
    for left, ld, right, rd, identity, multipliers, size in groups:
        for i in range(size):
            for j in range(size):
                row = left[i][j]*rd+right[i][j]*ld
                if identity and i == j:
                    row -= alpha*ld*rd
                if not row:
                    continue
                while not (factor := row.gcd(units)).is_constant():
                    row = row/factor
                coefficients = {}
                for powers, coefficient in row.terms():
                    word = tuple(k for k,n in enumerate(powers[len(parameters):]) for _ in range(n))
                    monomial = '*'.join(f'{v}^{n}' for v,n in zip(parameters,powers))
                    coefficients.setdefault(word, []).append(f'({coefficient})*'+monomial)
                for multiplier in multipliers:
                    terms = []
                    for word, coefficient in coefficients.items():
                        jcol = columns.setdefault(tuple(sorted(word+multiplier)),len(columns))
                        terms.append('('+'+'.join(coefficient)+')*gen('+str(1+jcol)+')')
                    relations.append('+'.join(terms))
    return ','.join(relations), len(relations), len(columns)


def check_conic():
    blocks, choice, solved = conic_data()
    module, rows, columns = moment_module(blocks, choice, solved, False)
    assert (rows, columns) == (45, 16)
    src = ('LIB "elim.lib";ring R=0,(u),dp;module M='+module+';module A=gen(1);'
           'ideal J=matrix(modulo(A,M));ideal G=std(sat(J,ideal('+encode(SPECTRAL_OPEN*PIVOT_OPEN)+
           '))[1]);print("RESULT");print(reduce(1,G));')
    assert singular(src) == '0'
    module, rows, columns = moment_module(blocks, choice, solved, True)
    assert (rows, columns) == (183,65)
    for equation in ('a^2-5', 'a^2+5/3'):
        src = ('ring R=(0,a),(v),dp;minpoly='+equation+';poly u=a;module M='+module+
               ';print("RESULT");print(reduce(gen(1),std(M)));')
        assert singular(src) == '[0]'


def check_centroid():

    data = pencil(dense=True)
    factor = (s*t+s+t)*w**2*(w-1)**2*z**2*(z-1)**2*(z-w)**2
    c = [c.compose(-w-1,w,s,t) for c in cofactors(data[-1],ring=R,expected_common=factor)]
    assert not c[3]
    g = (w*w-1)**2*s+(2*w+1)**2*t+w*w*(w+2)**2
    residual = [h/g for h in c if h]
    units = w*(w+1)*(w-1)*(w+2)*(2*w+1)*(s+t+s*t)
    src = ('LIB "elim.lib";ring R=0,(s,t,w),dp;ideal I='+','.join(map(str,residual))+
           ';ideal G=std(sat(I,ideal('+str(units)+'))[1]);print("RESULT");print(reduce(1,G));')
    assert singular(src)=='0'
    # The degree-two equations give a zero-dimensional necessary ideal in (s,w).
    tf = -((W**2-1)**2*SHAPE+W**2*(W+2)**2)/(2*W+1)**2
    tv = sp.Symbol('t')
    choice = {Z: -1-W, tv: tf}
    product = sp.factor(sp.prod((*OPEN, SHAPE, 1+SHAPE, tv, 1+tv, SHAPE+tv,
                                 SHAPE+tv+SHAPE*tv)).xreplace(choice))
    num, den = sp.fraction(product)
    module = fibre_module(data, None, choice)
    src = ('LIB "elim.lib";ring R=0,(s,w),dp;short=0;module M='+module+';module A=gen(1);'
           'ideal J=matrix(modulo(A,M));ideal G=std(sat(J,ideal('+encode(num*den)+'))[1]);'
           'ring rlex=0,(s,w),lp;short=0;ideal T=fglm(R,G);print("RESULT");'
           'print(size(T));print(T[1]);print(T[2]);')
    count, spectral, linear = singular(src).splitlines()
    assert count == '2'
    spectral, linear = (sp.sympify(v.replace('^','**')) for v in (spectral,linear))
    assert spectral.free_symbols == {W}
    factors = sp.factor_list(spectral,W)[1]
    assert [(sp.degree(f,W),power) for f,power in factors] == [(2,2),(48,1)]
    assert factors[0][0] == W**2+W+1
    assert sp.degree(linear,SHAPE) == 1 and linear.coeff(SHAPE).is_Integer
    blocks, _, _ = conic_data()
    module, rows, columns = moment_module(blocks, choice, {}, True, centroid=True)
    assert (rows,columns) == (183,65)
    # Full column rank modulo a degree-one prime implies full column rank over the number field.
    for (factor,_),prime,wval,sval in zip(factors,(61,59),(13,5),(1,24)):
        at = {W:wval,SHAPE:sval}
        assert int(factor.subs(at)) % prime == int(linear.subs(at)) % prime == 0
        assert int(linear.coeff(SHAPE)) % prime != 0
        src = (f'ring R={prime},(x),dp;number w={wval};number s={sval};module M='+module+
               ';module N=std(M);int c=0;for(int i=1;i<=65;i++){if(reduce(gen(i),N)==0){c++;}}'
               'print("RESULT");print(c);')
        assert singular(src) == '65'


if __name__ == '__main__':
    check_conic()
    check_centroid()
    print('PASS: a dense rank-two star at any flat point has four independent rows and its root differs from the centroid.')
