"""Exclude the remaining independent-row stars for all spectra containing their centroid."""
import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_scalar_minus_zero_simple_four_binary_projection import encode, singular
from verify_scalar_minus_zero_simple_one_binary import W
from verify_scalar_minus_zero_simple_twelve_dense_spectral import (
    R, cofactors, pencil, rank_four_conditions, s, t, w, z,
)


def centroid_equations():
    data = pencil(dense=True)
    minor = s*t+s+t
    common = minor*w**2*(w-1)**2*z**2*(z-1)**2*(z-w)**2
    cof = cofactors(data[-1],ring=R,expected_common=common)
    conditions = rank_four_conditions(data,cof)
    dense = fmpq_mpoly_ctx.get(('s','t','w'))
    sv,tv,wv = dense.gens()

    def restrict(f):
        return f.compose(3-w,w,s,t).project_to_context(dense)

    tag = restrict(cof[3]*cof[4])
    spectral_open = wv*(wv-1)*(wv-2)*(wv-3)*(2*wv-3)
    open_product = spectral_open*sv*tv*(sv+1)*(tv+1)*(sv+tv)*(sv*tv+sv+tv)*tag
    polys = []
    for value in conditions:
        f = restrict(value)
        if not f:
            continue
        while not (divisor := f.gcd(open_product)).is_constant():
            f = f/divisor
        f = f/f.leading_coefficient()
        if f not in polys:
            polys.append(f)
    assert len(polys)==30
    return polys, open_product, spectral_open, tag**2


def projection(polys, spectral_open, target):
    columns = {}

    def coefficients(f):
        result = {}
        for (i,j,k),c in f.terms():
            result.setdefault((i,j),[]).append(f'({c})*w^{k}')
        return result

    def row(terms, i=0, j=0):
        result = []
        for (a,b),v in terms.items():
            col = columns.setdefault((a+i,b+j),len(columns))
            result.append('('+'+'.join(v)+')*gen('+str(col+1)+')')
        return '+'.join(result)

    rows = []
    for f in polys:
        terms = coefficients(f)
        d = max(sum(exponents) for exponents in terms)
        for i in range(9-d):
            for j in range(9-d-i):
                rows.append(row(terms,i,j))
    target_row = row(coefficients(target))
    assert (len(rows),len(columns)) == (111,45)
    src = ('LIB "elim.lib";ring R=0,(w),dp;short=0;module M='+','.join(rows)+';module A='+target_row+
           ';ideal J=matrix(modulo(A,M));ideal G=std(sat(J,ideal('+str(spectral_open)+
           '))[1]);print("RESULT");print(G);')
    answer = sp.sympify(singular(src).replace('^','**'))
    factors = [W**2-8*W+8, W**2-5*W+5, W**2-W-1, W**2+2*W-7,
               7*W**4-42*W**3+87*W**2-72*W+16]
    assert sp.Poly(answer,W).monic()==sp.Poly(sp.prod(factors),W).monic()
    assert all(sp.Poly(f,W).is_irreducible for f in factors)
    return factors


def check():
    polys, units, spectral_open, target = centroid_equations()
    factors = projection(polys,spectral_open,target)
    necessary = sp.prod(factors)
    c, d = 3-W, W
    shifted = [sp.cancel(necessary.subs(W,v/(v-1))).as_numer_denom()[0] for v in (c,d)]
    assert sp.Poly(sp.gcd_list([necessary,*shifted]),W).degree() == 0
    x = sp.Symbol('x')
    derivative = sp.diff(x*(x-1)*(x-c)*(x-d),x)
    difference = sp.prod(derivative.subs(x,v)-derivative.subs(x,1) for v in (c,d))
    remaining = sp.Poly(sp.gcd(necessary,difference),W).monic()
    factor = W**2-W-1
    assert remaining == sp.Poly(factor*factor.subs(W,3-W),W).monic()
    # Exchanging the last two roots interchanges the two quadratic fibres.
    ring = fmpq_mpoly_ctx.get(('s','t','w'))
    modulus = fmpq_mpoly(encode(factor),ring)
    equations = [modulus]+[v%modulus for v in polys]
    src = ('ring R=0,(s,t,w),dp;ideal I='+','.join(map(str,equations))+';ideal G=std(I);'
           'print("RESULT");print(reduce('+str(units%modulus)+',G));')
    assert singular(src)=='0'
    print('PASS: all twelve-arrow spectra containing their centroid are excluded at every coefficient.')


if __name__=='__main__':
    check()
