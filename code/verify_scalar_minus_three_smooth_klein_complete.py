"""The uniform eight-relation cover in the smooth Klein classification."""
from itertools import product

import sympy as sp

from verify_scalar_minus_three_reducible_klein import normal_form, a, b, c, d


def tensor(i,j):
    v = sp.zeros(16,1)
    v[4*i+j] = 1
    return v


def main():
    rules = {
        (a,a):{(b,d):1,(d,b):1}, (d,d):{(a,c):1,(c,a):1},
        (b,b):{},(c,c):{},(b,a):{(a,b):1},(b,c):{(c,b):-1},
        (d,a):{(a,d):1,(c,b):2},(d,c):{(c,d):1},
    }
    overlaps = [w for w in product(range(4),repeat=3) if w[:2] in rules and w[1:] in rules]
    assert len(overlaps) == 12
    for word in overlaps:
        assert normal_form(word,rules,0)==normal_form(word,rules,-1)
    rows = []
    for (i,j),value in rules.items():
        rows.append(tensor(i,j)-sum((k*tensor(*word) for word,k in value.items()),sp.zeros(16,1)))
    kernel = sp.Matrix.hstack(*rows).T
    da,ad,bc,cb = tensor(d,a),tensor(a,d),tensor(b,c),tensor(c,b)
    dual = [
        tensor(b,d)+tensor(a,a),tensor(d,b)+tensor(a,a),
        tensor(a,c)+tensor(d,d),tensor(c,a)+tensor(d,d),
        tensor(a,b)+tensor(b,a),tensor(c,d)+tensor(d,c),ad+da,bc-cb+2*ad,
    ]
    cover = sp.Matrix.hstack(*dual)
    assert kernel.rank()==cover.rank()==8 and (kernel*cover).is_zero_matrix
    squares = [tensor(i,i) for i in (a,d,b,c)] + [(bc+cb)/2]
    assert (kernel*sp.Matrix.hstack(*squares)).rank()==5

    u,v = sp.symbols("u v", nonzero=True)
    X = sp.diag(u,-u)
    T = sp.Matrix([[0,v],[v,0]])
    Y = -u**2*T/v**2
    Z = -v**2*X/u**2
    matrices = [X,Y,Z,T]
    evaluation = sp.Matrix.hstack(*[sp.Matrix(list(i*j)) for i,j in product(matrices,repeat=2)])
    assert (evaluation*cover).is_zero_matrix
    vals = (u**2,v**2,u**4/v**2,v**4/u**2,0)
    for q,w in zip(squares,vals):
        assert evaluation*q == sp.Matrix(list(w*sp.eye(2)))
    print("PASS twelve PBW overlaps, the true quadratic dual, five independent central coordinates and all matrix fibres")


if __name__ == "__main__":
    main()
