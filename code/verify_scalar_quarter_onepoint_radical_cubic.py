"""Intrinsic radical of a nonzero two-a top over a basepoint-free ternary net."""

from itertools import product

import sympy as S
from sympy import I, QQ_I
from sympy.polys.rings import ring


def words(degree):
    return ["".join(entries) for entries in product("012", repeat=degree)]


def g(word):
    return S.Symbol("g" + word)


def h(word):
    return S.Symbol("h" + word)


def source(kind):
    # 0=b, 1=c, 2=d.  The normalized contraction at d is the same from both ends.
    G = {word: g(word) for word in words(3)}
    G["222"] = 1
    for x in "01":
        for word in (x + "22", "2" + x + "2", "22" + x):
            G[word] = 0
        for y in "01":
            G["2" + x + y] = G[x + y + "2"]
    for word in ("001", "011", "021"):
        G[word] = 0
    values = {"zero": [0, 0, 0, 0], "symmetric": [1, 0, 0, 0],
              "transverse": [0, 1, 0, 0], "general": [g(x+"2") for x in ("00","01","10","11")]}
    for xy, value in zip(("00", "01", "10", "11"), values[kind]):
        G[xy + "2"] = G["2" + xy] = value
    H = {word: h(word) for word in words(2)}
    H["22"] = 0

    def four(word):
        u, v = word[:2], word[2:]
        return (G["0"+u]*G["1"+v] - G["1"+u]*G["0"+v]
                + I*(G[u+"0"]*G[v+"1"] - G[u+"1"]*G[v+"0"])
                + G[u+"2"]*H[v] - H[u]*G[v+"2"])

    equations = {}
    for word in words(4):
        if any(word[i:]+word[:i] < word for i in (1, 2, 3)):
            continue
        eq = S.expand(four(word[1:]+word[:1]) - I*four(word))
        if eq != 0:
            equations[word] = eq
    b, c, d = S.symbols("b c d")
    mon = dict(zip("012", (b, c, d)))
    quadrics = [S.expand(sum(mon[x]*mon[y]*(G[z+x+y]+G[x+y+z])
                             for x,y in product("012", repeat=2))) for z in "012"]
    return equations, quadrics


def solve_row(equations, quadrics, word, variable):
    equation = equations[word]
    coefficient = equation.coeff(variable)
    assert coefficient in (1, -1, I, -I, 2*I, -2*I)
    value = S.expand(variable - equation/coefficient)
    assert variable not in value.free_symbols
    return ({w: S.expand(p.subs(variable,value)) for w,p in equations.items()},
            [S.expand(p.subs(variable,value)) for p in quadrics])


def check_binary_forms():
    Q, W = source("zero")
    b,c,d = S.symbols("b c d")
    A,B,C,D,E,F = (g(w) for w in ("000","010","100","101","110","111"))
    for w,p in zip(("0001","0011","0111"),(A*E-B*C,(1-I)*(A*F-B*D),-I*(C*F-D*E))):
        assert S.expand(Q[w]-p)==0
    p,q,m,n,l = S.symbols("p q m n l")
    rank_one = {A:p*m,B:q*m,C:p*n,E:q*n,D:p*l,F:q*l,d:0}
    assert S.expand(W[0].subs(rank_one) - (p*b+q*c)*(2*m*b+n*c)) == 0
    assert S.expand(W[1].subs(rank_one) - (p*b+q*c)*(n*b+2*l*c)) == 0
    assert W[2]==2*d**2

    Q,W = source("symmetric")
    for word,variable in (("0222",h("20")),("1222",h("21"))):
        Q,W = solve_row(Q,W,word,variable)
    assert S.expand(Q["0021"]+I*Q["0012"]-E)==0
    assert S.expand(Q["0112"]+Q["0211"]+2*I*F)==0
    assert [w.subs({b:0,c:1,d:0,E:0,F:0}) for w in W]==[0,0,0]


def check_conic():
    Q,W = source("transverse")
    for word,variable in (("0222",h("20")),("1222",h("21")),("0022",h("00")),
                          ("0122",h("01")),("0221",h("10")),("1122",h("11")),
                          ("0012",h("02")),("0112",h("12")),
                          ("0001",g("020")),("0111",g("121"))):
        Q,W = solve_row(Q,W,word,variable)
    variables = [g(w) for w in ("120","111","110","101","100","010","000")]
    equations = [q for q in Q.values() if q != 0]
    basis = S.groebner(equations,*variables,extension=I,order="grevlex")
    polynomials,*_ = ring([str(v) for v in variables],QQ_I,order="grevlex")

    def native(p):
        return polynomials.from_dict(S.Poly(p,*variables,domain=QQ_I).rep.to_dict())

    divisors = [native(poly.as_expr()) for poly in basis.polys]
    b,c,d,x,y = S.symbols("b c d x y")
    assert W[2]==2*(b*c+d**2)
    rows = []
    for w in W[:2]:
        coeffs = S.Poly(w.subs({b:x**2,c:-y**2,d:x*y}),x,y).as_dict()
        rows.append([native(coeffs.get((j,4-j),0)) for j in range(5)])
    zero = polynomials.zero
    minors = {0:polynomials.one}
    for j in range(8):
        row = [zero]*(j%4) + rows[j//4] + [zero]*(3-j%4)
        expanded = {}
        for mask,minor in minors.items():
            for column,coefficient in enumerate(row):
                if mask & (1 << column) or not coefficient:
                    continue
                key = mask | (1 << column)
                if (mask >> (column+1)).bit_count()%2:
                    coefficient = -coefficient
                expanded[key] = expanded.get(key,zero)+minor*coefficient
        minors = {mask:p.rem(divisors) for mask,p in expanded.items()}
    assert minors == {255:zero}


if __name__ == "__main__":
    Q,_ = source("general")
    assert S.expand(Q["0212"]+2*I*(g("002")*g("112")-g("012")*g("102")))==0
    check_binary_forms()
    check_conic()
    print("PASS: the radical cubic vanishes on every basepoint-free ternary net with K nonzero")
