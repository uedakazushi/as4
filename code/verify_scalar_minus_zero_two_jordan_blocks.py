"""Native rank-six closure and group action at the two cyclic Jordan partitions."""
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import subprocess
import tempfile

import sympy as sp

from verify_scalar_minus_zero_single_jordan_block import symmetric_form
from verify_scalar_quarter_onepoint_ci_complete import singular_command


def matrices(kind):
    if kind == "31":
        operator = sp.diag(sp.zeros(3), 1)
        operator[1, 0] = operator[2, 1] = 1
        rows = ({(0, 2): 1, (1, 1): -2}, {(1, 2): 1}, {(2, 2): 1},
                {(0, 3): 1}, {(1, 3): 1}, {(2, 3): 1})
        selected = ((0, 2), (1, 2), (2, 2), (0, 3), (1, 3), (2, 3))
        flows = (((1, 0), (2, 1)), ((2, 0),))
    else:
        operator = sp.diag(0, 0, 1, 1)
        operator[1, 0] = operator[3, 2] = 1
        rows = ({(1, 1): 1}, {(3, 3): 1}, {(0, 2): 1}, {(0, 3): 1},
                {(1, 2): 1}, {(1, 3): 1})
        selected = ((1, 1), (3, 3), (0, 2), (0, 3), (1, 2), (1, 3))
        flows = (((1, 0),), ((3, 2),))
    forms = [symmetric_form(d) for d in rows]
    edges = tuple(combinations(range(4), 2))

    def odd(word):
        return sum((-1)**j*operator[a, k] * sp.LeviCivita(*(word[:j]+(k,)+word[j+1:]))
                   for j, a in enumerate(word) for k in range(4) if operator[a, k])

    def mixed(a, b, c, d):
        return (odd((a, b, c, d)) + odd((b, a, c, d)))*sp.Rational(1, 2)

    block = sp.Matrix([[mixed(a, b, c, d) for c, d in edges] for a, b in selected])
    assert block.det()
    for j, (c, d) in enumerate(edges):
        for a, b in product(range(4), repeat=2):
            assert mixed(a, b, c, d) == sum(q[a, b]*block[h, j] for h, q in enumerate(forms))
    v = sp.symbols("v:21")
    gram = sp.zeros(6)
    for key, value in zip(combinations_with_replacement(range(6), 2), v):
        gram[key] = gram[key[::-1]] = value

    def even(a, b, c, d):
        left, right = (sp.Matrix([q[i, j] for q in forms]) for i, j in ((a, b), (c, d)))
        return (left.T*gram*right)[0]

    curvature = sp.Matrix([[even(a, d, b, c)-even(a, c, b, d) for c, d in edges] for a, b in edges])
    inverse = block.inv()
    residual = (gram*inverse.T*curvature*inverse-sp.eye(6)).applyfunc(sp.expand)
    actions = []
    for indices in flows:
        gen = sp.zeros(4)
        for index in indices:
            gen[index] = 1
        induced = sp.Matrix([[(gen*q+q*gen.T)[a, b] for q in forms] for a, b in selected])
        assert all(sum((f*induced[i, j] for i, f in enumerate(forms)), sp.zeros(4))
                   == gen*q+q*gen.T for j, q in enumerate(forms))
        dg = induced*gram+gram*induced.T
        actions.append(dict(zip(v, (dg[k] for k in combinations_with_replacement(range(6), 2)))))
    return v, residual, actions


def groebner(v, equations, substitutions, units=(), targets=(1,)):
    variables = [j for j in v if j not in substitutions]
    polys = [sp.together(f.xreplace(substitutions)).as_numer_denom()[0] for f in equations]
    for unit in units:
        inverse = sp.Symbol("inv"+str(unit))
        variables.extend((unit, inverse))
        polys.append(unit*inverse-1)

    def encode(polynomial):
        return str(polynomial).replace("**", "^")

    lines = ["ring R=0,("+",".join(map(str, variables))+"),dp;",
             "ideal I="+",".join(encode(f) for f in polys if f != 0)+";",
             "option(redSB);ideal G=std(I);int ok=1;"]
    lines.extend("if (reduce(("+encode(f)+")^4,G)!=0) {ok=0;}" for f in targets)
    lines.append('if (ok==1) {print("EXACT-PASS");} else {print("FAIL");} quit;')
    program, env = singular_command()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)/"source.sing"
        path.write_text("\n".join(lines))
        run = subprocess.run([program, "--no-rc", "--no-shell", "-q", str(path)],
                             env=env, text=True, capture_output=True, check=True)
    assert "EXACT-PASS" in run.stdout and "?" not in run.stdout and "FAIL" not in run.stdout


def three_one():
    v, H, (D1, D2) = matrices("31")
    assert D1[v[1]] == -v[0] and D2[v[2]] == 2*v[0] and D2[v[1]] == 0
    assert D1[v[4]] == v[3] and D2[v[5]] == v[3] and D2[v[4]] == 0
    assert not D1[v[3]] and not D2[v[3]]
    groebner(v, H, {v[0]: 1, v[1]: 0, v[2]: 0})
    t = sp.Symbol("t")
    zb = {v[0]: 0, v[3]: t}
    for forced in (-2*v[1]*t, -t*(v[4]+v[8])):
        assert sp.expand(forced) in [sp.expand(f.xreplace(zb)) for f in H]
    assert -2*v[6]*t in [f.xreplace(zb).subs(v[1], 0) for f in H]
    groebner(v, H, {v[0]: 0, v[3]: t, v[1]: 0, v[4]: 0, v[5]: 0,
                    v[6]: 0, v[8]: 0}, (t,))
    zc = {v[0]: 0, v[3]: 0}
    needed = [v[5]*(v[8]-v[4])-1] + [v[j]*(v[8]-v[4]) for j in (1, 2, 4)]
    restricted = {sp.expand(f.xreplace(zc)) for f in H}
    assert all(sp.expand(f) in restricted for f in needed)
    groebner(v, H, {v[0]: 0, v[3]: 0, v[1]: 0, v[2]: 0, v[4]: 0,
                    v[5]: t, v[8]: 1/t}, (t,))


def two_two():
    v, H, (D1, D2) = matrices("22")
    assert D1[v[4]] == D2[v[3]] == v[2] and D1[v[3]] == D2[v[4]] == 0
    assert D1[v[9]] == D2[v[8]] == v[7] and D1[v[8]] == D2[v[9]] == 0
    t = sp.Symbol("t")
    groebner(v, H, {v[2]: t, v[3]: 0, v[4]: 0}, (t,))
    groebner(v, H, {v[2]: 0, v[7]: t, v[8]: 0, v[9]: 0}, (t,))
    targets = [v[i] for i in (0, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 15, 18)]
    targets += [v[1]-2*v[14], v[16]+v[14], v[14]**2+1, v[17]*v[19]+v[14]*(v[17]-v[19])]
    groebner(v, H, {v[2]: 0, v[7]: 0}, targets=targets)
    m, n, w = sp.symbols("m n w")
    for h in (sp.I, -sp.I):
        subs = {x: 0 for x in v}
        subs.update({v[1]: 2*h, v[14]: h, v[16]: -h, v[17]: m, v[19]: n, v[20]: w})
        assert {sp.expand(f.xreplace(subs)) for f in H} == {0, -2*m*n-2*h*m+2*h*n}
        for flow, expected in ((D1, 2*m), (D2, 2*n)):
            assert flow[v[20]].xreplace(subs) == expected
            assert all(not sp.sympify(flow[x]).xreplace(subs) for x in v[:-1])


if __name__ == "__main__":
    three_one()
    two_two()
    print("PASS both cyclic Jordan pairs, the three empty triple-block charts, the full radical of the double-block model and its two stabilizer dimensions")
