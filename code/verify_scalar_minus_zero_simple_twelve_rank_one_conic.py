"""Classify the rank-one flat points with two equal derivatives away from the star."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_zero_simple_four_binary_projection import encode, singular
from verify_scalar_minus_zero_simple_one_binary import EDGES, Q, SPECTRUM, W, Z, native_blocks, relations
from verify_scalar_minus_zero_simple_twelve_rank_one_centroid import (
    equations, linear_pivots, spectral_factorization, triangle_matrix,
)
from verify_scalar_minus_zero_simple_twelve_rank_one_spectral import blocks


U, SCALE = sp.symbols('u k')


def survivors():
    a, k = U, SCALE
    q1 = Q[1]
    # The equations for q0 below retain q1 to keep the formulas short.
    return {
        a**4-2*a**3-2*a+1: (
            -sp.Rational(1,3),
            -((2*a**2-4*a)*q1+(5*a**3-7*a**2-9*a+3)*k)/2,
            -(3*a**3-7*a**2+3*a-5)*k/2,
            -(a**3-3*a**2+5*a-3)*k/2,
        ),
        a**4+2*a**3+2*a+1: (
            -sp.Integer(3),
            -((18*a**2+12*a-60)*q1+(a**3-41*a**2-73*a-7)*k)/78,
            -(3*a**3+7*a**2+3*a+5)*k/6,
            -(a**3+3*a**2+5*a+3)*k/6,
        ),
    }


def check_fibres():
    # The one-variable verifier calls its parameter w. Here it is u=lambda_3/lambda_2.
    zv = (1+W)/(1+W**2)
    even, odd, required, opens = equations(zv,W*zv)
    factors = spectral_factorization(even,odd,opens)
    closed = {U**2-U+1, U**2+U+1, U**4+1}
    survivors_by_factor = survivors()
    assert {f.subs(W,U) for f,n in factors if n==1} == closed | set(survivors_by_factor)
    assert len(factors)==5 and len(required)==12
    for f, _ in factors:
        factor = f.subs(W,U)
        src = ('LIB "elim.lib";ring R=(0,a),(q0,q1,q2,k),dp;short=0;minpoly='+encode(f).replace('w','a')+
               ';number w=a;ideal I='+','.join(map(str,even+odd))+';ideal G=std(I);ideal U='+','.join(map(str,required))+
               ';poly h=1;for(int i=1;i<=12;i++){h=reduce(h*U[i],G);}ideal J=std(sat(G,ideal(h))[1]);')
        if factor in closed:
            assert singular(src+'print("RESULT");print(reduce(1,J));')=='0'
            continue
        square, *coords = survivors_by_factor[factor]
        listed = [q-v for q,v in zip(Q,coords)]+[SCALE**2-square]
        src += ('ideal E=std(ideal('+','.join(encode(sp.expand(sp.together(v).as_numer_denom()[0])).replace('u','a') for v in listed)+
                '));print("RESULT");print(size(reduce(J,E)));print(size(reduce(E,J)));')
        assert singular(src).splitlines()==['0','0']


def hilbert_dimensions(factor, specification):
    square, q0, q1, q2 = specification
    x = sp.Symbol('x')
    lex = sp.groebner([factor,SCALE**2-square,x-U-SCALE],U,SCALE,x,order='lex')
    minimal = sp.Poly(lex.polys[-1].as_expr(),x)
    assert minimal.degree()==8 and minimal.is_irreducible
    field = sp.QQ.alg_field_from_poly(minimal,alias='e')
    values = {x:field.unit}

    def evaluate(value):
        v = sp.sympify(value)
        if v.is_Rational:
            return field.convert(v)
        if v.is_Symbol:
            return values[v]
        if v.is_Add:
            return sum((evaluate(term) for term in v.args),field.zero)
        if v.is_Mul:
            result = field.one
            for term in v.args:
                result *= evaluate(term)
            return result
        assert v.is_Pow and v.exp.is_Integer
        return evaluate(v.base)**int(v.exp)

    def matrix(m):
        return DomainMatrix([[evaluate(v) for v in row] for row in m.tolist()],m.shape,field)

    for symbol,row in zip((U,SCALE),lex.polys[:2]):
        expr = row.as_expr()
        assert sp.expand(expr-expr.coeff(symbol)*symbol).free_symbols <= {x}
        values[symbol] = evaluate(-expr.subs(symbol,0)/expr.coeff(symbol))
    values[Z] = evaluate((1+U)/(1+U**2))
    values[W] = values[U]*values[Z]
    for var,val in [(Q[2],q2),(Q[1],q1),(Q[0],q0)]:
        values[var] = evaluate(val)

    h, m, b, e, p, y = blocks(SPECTRUM)
    for i,j,l,r,v,det in linear_pivots(h,m,p,y):
        first = -values[SCALE]-evaluate(y[i]*h[i,i])
        second = values[SCALE]-evaluate(p[i,i]*m[i,i])
        values[h[i,j]] = (first*evaluate(v)-evaluate(y[l])*second)/evaluate(det)
        values[h[i,l]] = (evaluate(y[j])*second-evaluate(r)*first)/evaluate(det)
    h_eval, k_eval = matrix(h), matrix(p*m*sp.diag(*y))
    identity = DomainMatrix.eye(3,field)
    target = (identity-h_eval*k_eval.transpose()).to_list()[0]
    target += [row[0]/evaluate(y[0]) for row in (identity-h_eval.transpose()*k_eval).to_list()]
    entries, coefficients = triangle_matrix(b,e,y)
    rhs = DomainMatrix([[v] for v in target],(6,1),field)
    coordinates = (matrix(coefficients).inv()*rhs).to_list()
    values.update({v:row[0] for v,row in zip(entries,coordinates)})
    _, gram, mixed, curve = native_blocks(SPECTRUM)
    for i in range(3):
        for j in range(3):
            values[gram[i,j]] = field.one
    gram_value = matrix(gram)
    assert (gram_value*matrix(mixed).inv().transpose()*matrix(curve)-matrix(mixed)).is_zero_matrix
    stars = [[i for i,edge in enumerate(EDGES) if v in edge] for v in range(4)]
    assert [gram_value.extract(star,star).rank() for star in stars] == [1,1,2,2]
    assert all(evaluate(gram[i,j]) for i in range(6) for j in range(i,6) if j!=5-i)
    cols = matrix(relations(SPECTRUM,gram)).transpose().to_list()
    rel = [[(i//4,i%4,v) for i,v in enumerate(col) if v] for col in cols]
    return hilbert(rel,field,6)[0]


if __name__=='__main__':
    check_fibres()
    for f, spec in survivors().items():
        assert hilbert_dimensions(f,spec)==[1,4,10,20,35,56,86]
    print('PASS: the two nonempty quartic fibres have sixth Hilbert dimension 86 at all their points.')
