"""Eliminate the generic contraction ratio on every complete-intersection net."""
from flint import fmpq, fmpq_mpoly_ctx
import sympy as S
from sympy import I, QQ_I
from sympy.polys.rings import ring

from scalar_quarter_onepoint_radical_chart import finite_ratio,g,h

t = S.Symbol("t")
field = QQ_I.frac_field("t")
ctx = fmpq_mpoly_ctx.get(("z","t","i"))
z_f,t_f,i_f = ctx.gens()
minimal = i_f**2+1


def encode_univariate(poly):
    result = {}
    for (degree,),coefficient in poly.items():
        if coefficient.x:
            result[0,degree,0] = fmpq(str(coefficient.x))
        if coefficient.y:
            result[0,degree,1] = fmpq(str(coefficient.y))
    return ctx.from_dict(result)


def clear_row(polynomials, index):
    common = field.field.ring.one
    for polynomial in polynomials:
        for coefficient in polynomial.values():
            common = common.lcm(coefficient.denom)
    packed = []
    for polynomial in polynomials:
        out = ctx.constant(0)
        for powers,coefficient in polynomial.items():
            assert sum(powers)==powers[index]
            integer = coefficient.numer*(common//coefficient.denom)
            out += z_f**powers[index]*encode_univariate(integer)
        packed.append(out)
    return packed


def leading_z(polynomial):
    degree = polynomial.degrees()[0]
    leading = {(0,b,c):v for (a,b,c),v in polynomial.to_dict().items() if a==degree}
    return degree,ctx.from_dict(leading)


def check_resultant(rows, equation):
    zero = ctx.constant(0)
    minors = {0:ctx.constant(1)}
    for j in range(8):
        row = [zero]*(j%4)+rows[j//4]+[zero]*(3-j%4)
        expanded = {}
        for mask,minor in minors.items():
            for column,coefficient in enumerate(row):
                if mask & (1 << column) or not coefficient:
                    continue
                key = mask | (1 << column)
                if (mask >> (column+1)).bit_count()%2:
                    coefficient = -coefficient
                expanded[key] = expanded.get(key,zero)+minor*coefficient
        minors = {key:poly%minimal for key,poly in expanded.items()}
    remainder = minors[255]
    degree,leading = leading_z(equation)
    assert degree==2
    while remainder:
        n,coef = leading_z(remainder)
        assert n>=degree
        remainder = (remainder*leading-equation*coef*z_f**(n-degree)) % minimal


def check_chart(scale):
    equations,quadrics = finite_ratio(t)
    normalize = dict(zip([g(w) for w in ("002","012","102","112","120")],(0,0,0,1,scale)))
    unknowns = ([g(w) for w in ("000","010","020","100","101","110","111","121")]
                +[h(w) for w in ("00","01","10","11","12","20","21","22")]
                +list(S.symbols("b c d x y")))
    polynomials,*generators = ring([str(v) for v in unknowns],field)
    gen = dict(zip(unknowns,generators))

    def native(poly):
        return polynomials.from_dict({e:field.from_sympy(c) for e,c in
                                      S.Poly(poly.subs(normalize),*unknowns).terms()})
    Q = {word:native(p) for word,p in equations.items()}
    W = [native(w) for w in quadrics]
    pivots = []
    for word,variable in (("0022",h("20")),("0212",h("12")),("0222",h("22")),
                           ("0122",h("21")),("0002",h("00")),("0112",h("11")),
                           ("0012",h("01")),("0021",h("10")),("1222",g("121")),
                           ("0221",g("110")),("0121",g("010")),("0111",g("000")),
                           ("1112",g("020")),("1122",g("111")),("0211",g("100"))):
        v = gen[variable]
        pivot = Q[word].coeff(v)
        assert pivot and Q[word].diff(v)==polynomials.ground_new(pivot)
        pivots.append(pivot.numer)
        value = -(Q[word]-pivot*v)*polynomials.ground_new(field.one/pivot)
        Q = {w:p.compose(v,value) for w,p in Q.items()}
        W = [p.compose(v,value) for p in W]
    last = Q["0102"]
    assert all(not p.rem(last) for p in Q.values())
    pivots.append(last.LC.numer)
    exceptional = (t*(t**2+1)*(t**2-1)*(t**2-I)*(2*t**2-3*t+2)
                   *(2*t**3+(-1+I)*t**2+(-1-I)*t+2)
                   *(2*t**3+(-1-I)*t**2+(-1+I)*t+2)
                   *(2*t**4-4*t**3+5*t**2-4*t+2))
    product = S.prod(field.to_sympy(field.dtype(poly)) for poly in pivots)
    assert S.Poly(product,t,extension=I).sqf_part().monic()==S.Poly(exceptional,t,extension=I).monic()
    b,c,d,x,y = (gen[S.Symbol(v)] for v in "bcdxy")
    T = polynomials.ground_new(field.gens[0])
    W = [p.compose([(b,x**2),(c,(T+1)*x*y),(d,-(T+1)*y**2)]) for p in W]
    assert not W[2]
    idx = unknowns.index(g("101"))
    rows = [clear_row([w.coeff_wrt(x,j).coeff_wrt(y,4-j) for j in range(5)],idx)
            for w in W[:2]]
    check_resultant(rows,clear_row([last],idx)[0])


def check_degenerate_conic():
    Q,W = finite_ratio(t)
    beta,gamma = g("112"),g("121")
    assert S.expand(Q["1222"].subs(beta,0)-(1-t**2)*gamma)==0
    assert S.expand(Q["1122"].subs({beta:0,gamma:0})-(I-t**2)*g("111"))==0
    b = S.Symbol("b")
    assert not W[1].subs({b:0,beta:0,gamma:0,g("111"):0})
    assert not W[2].subs({b:0,beta:0})


if __name__ == "__main__":
    check_degenerate_conic()
    for scale in (0,1):
        check_chart(scale)
    print("PASS: every K-nonzero CI object lies over one of at most eighteen ratios")
