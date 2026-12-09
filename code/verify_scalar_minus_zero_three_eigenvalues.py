"""All middle-rank cases for a cyclic reversal-odd operator of Jordan sizes 2,1,1."""
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import subprocess
import tempfile

import sympy as sp
from flint import fmpz_mat

from verify_scalar_minus_zero_single_jordan_block import symmetric_form
from verify_scalar_quarter_onepoint_ci_complete import singular_command


t, a, h, u = sp.symbols("t a h u")
v = sp.symbols("v:21")
edges = tuple(combinations(range(4), 2))
symrows = ((1, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3))
indices = tuple(combinations_with_replacement(range(6), 2))
forms = tuple(symmetric_form({ij: 1}) for ij in symrows)


def source():
    J = sp.diag(0, 0, 1, t)
    J[1, 0] = 1

    def odd(word):
        return sum((-1)**j*J[s, k]*sp.LeviCivita(*(word[:j]+(k,)+word[j+1:]))
                   for j, s in enumerate(word) for k in range(4) if J[s, k])

    def mixed(ij, kl):
        return (odd(ij+kl)+odd(ij[::-1]+kl))/2

    O = sp.Matrix([[mixed(ij, kl) for kl in edges] for ij in symrows])
    assert sp.factor(O.det()) in (2*t**2*(t-1), -2*t**2*(t-1))
    for ij in product(range(4), repeat=2):
        for z, kl in enumerate(edges):
            assert mixed(ij, kl) == sum(q[ij]*O[j, z] for j, q in enumerate(forms))
    g = sp.zeros(6)
    for ij, x in zip(indices, v):
        g[ij] = g[ij[::-1]] = x

    def even(a, b, c, d):
        r, s = (sp.Matrix([q[i, j] for q in forms]) for i, j in ((a, b), (c, d)))
        return (r.T*g*s)[0]

    C = sp.Matrix([[even(i, l, j, k)-even(i, k, j, l) for k, l in edges] for i, j in edges])
    M = g*O.inv().T*C-O
    return O, C, M


O, C, M = source()


def polys(substitutions):
    """Clear only denominators from the invertible mixed matrix and substitutions."""
    ans = []
    for f in M:
        f = sp.cancel(f.xreplace(substitutions)).as_numer_denom()[0]
        if f:
            ans.append(f)
    return ans


def exact(equations, units=(), targets=(1,), power=1):
    variables = sorted(set().union(*(sp.sympify(f).free_symbols for f in equations),
                                   *(sp.sympify(f).free_symbols for f in units)), key=str)
    equations = list(equations)
    for index, unit in enumerate(units):
        inv = sp.Symbol("inv"+str(index))
        equations.append(unit*inv-1)
        variables.append(inv)

    def encode(z):
        return str(sp.expand(z)).replace("**", "^")

    lines = ["ring R=0,("+",".join(map(str, variables))+"),dp;",
             "ideal I="+",".join(encode(f) for f in equations)+";",
             "option(redSB);ideal G=std(I);int ok=1;"]
    lines.extend("if(reduce(("+encode(target)+")^"+str(power)+",G)!=0){ok=0;}" for target in targets)
    lines.append('if(ok==1){print("EXACT-PASS");}else{print("FAIL");}quit;')
    program, env = singular_command()
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp)/"scalar_minus_three.sing"
        script.write_text("\n".join(lines))
        run = subprocess.run([program, "--no-rc", "--no-shell", "-q", str(script)],
                             env=env, check=True, capture_output=True, text=True)
    assert "EXACT-PASS" in run.stdout and "?" not in run.stdout and "FAIL" not in run.stdout


def hard_chart():
    # Common coefficients in the two quadratic equations of the centralizer chart.
    ss = {v[0]: (t-1)/(t*h), v[1]: 1, v[2]: 0, v[3]: 1, v[8]: h*u}

    def evaluation(i, j):
        return sp.cancel(M[i, j].xreplace(ss))

    for i, j, target in ((0, 0, 12), (1, 0, 6), (3, 0, 15), (2, 0, 7),
                         (4, 0, 16), (0, 1, 10), (0, 2, 17)):
        z = evaluation(i, j)
        variable = v[target]
        c = sp.factor(z.diff(variable))
        num, den = sp.fraction(c)
        for part in (num, den):
            assert part and all(f in (h, t, t-1) for f, _ in sp.factor_list(part)[1])
        ss[variable] = sp.cancel(-z.subs(variable, 0)/c)
    x = v[4]
    f = t**3*x-2*t**3+3*t**2+(-t**3+t**2*x-3*t**2+4*t)*u+(t-1)**2*(t+1)*u**2
    k = -t**3*x+3*t**3-2*t**2+(t**3*x-4*t**3+3*t**2+t)*u+(t-1)**2*(t+1)*u**2
    for index, expr in ((1, f), (2, k)):
        ratio = sp.factor(evaluation(1, index)/expr)
        for part in sp.fraction(ratio):
            assert part and all(z in (h, t, t-1) for z, _ in sp.factor_list(part)[1])
    assert sp.factor(sp.resultant(f, k, x)) == -t**2*(t+1)*(t*u-t-u)**3
    assert sp.factor(f.subs(u, t/(t-1))) == t**3*(t*x-2*t+2)/(t-1)

    native = {v[1]: 1, v[2]: 0, v[3]: 1}
    exact(polys(native)+[v[0]*v[8]-1, t*v[4]-2*t+2], [t*(t-1)])
    # At t=-1 there are two conjugate points in this chart.
    data = [-2*h, 1, 0, 1, 5, -6*h, h, h, 0, h, 4, h, -h, -3*h, 4, h, 4*h, 4, 16*h, 16, -16*h]
    eq = polys({**native, t: -1})
    targets = [v[20]**2+256] + [x-sp.sympify(value).subs(h, -v[20]/16)
                                 for x, value in zip(v, data) if x not in native and x != v[20]]
    exact(eq, targets=targets, power=2)
    point = dict(zip(v, (sp.sympify(z).subs(h, sp.I) for z in data)))
    point[t] = -1
    assert not any(sp.expand(f.xreplace(point)) for f in M)
    R = sp.Matrix([[q[i, j] for q in forms]+[int((i, j)==e)-int((j, i)==e) for e in edges]
                   for i, j in product(range(4), repeat=2)])*(O.col_join(C)).xreplace(point)
    assert all(sp.re(z).is_Integer and sp.im(z).is_Integer for z in R)
    words = tuple(product(range(4), repeat=4))
    rows = []
    for slot in range(3):
        for end in product(range(4), repeat=2):
            for relation in R.T.tolist():
                vals = [relation[4*w[slot]+w[slot+1]] if w[:slot]+w[slot+2:]==end else 0 for w in words]
                re = [int(sp.re(z)) for z in vals]
                im = [int(sp.im(z)) for z in vals]
                rows.extend((re+[-j for j in im], im+re))
    assert fmpz_mat(rows).rank() == 438


def three_letter_support():
    for fixed in ({0: 1, 1: 1, 2: 0, 3: 0}, {0: 0, 1: 1, 2: 0, 3: 0},
                  {0: 1, 1: 0, 3: 0}, {0: 0, 1: 0, 2: 1, 3: 0}):
        exact(polys({v[i]: z for i, z in fixed.items()}), [t*(t-1)])
    hard_chart()


triple_zero = {v[i]: 0 for i in (0, 1, 2, 3, 4)}
higher = (10, 14, 17, 19, 20)
core = {**triple_zero, **{v[i]: 0 for i in higher}}


def two_two_core():
    fixed = {**core, v[6]: 1, v[7]: 0}
    exact(polys(fixed), [t*(t-1)], [t**2+1, v[18], v[16], v[15], v[11], v[8],
            v[13]**2-1, v[5]-2*v[13], v[12]+t*v[13], v[9]+v[13]], power=6)
    start = {**core, v[6]: 0, v[15]: 0}
    assert any(sp.factor(q/v[8]**2) in (1, -1, 2, -2) for q in polys(start))
    start[v[8]] = 0
    exact(polys({**start, v[7]: 1, v[11]: 0}), [t*(t-1)])
    exact(polys({**start, v[7]: 0, v[16]: 0, v[11]: 1}), [t*(t-1)])
    final = {**start, **{v[i]: 0 for i in (7, 16, 11, 18)}}
    exact(polys(final), [t*(t-1)], [v[9]*v[12]-t, t*(v[5]+v[9])+v[12],
                                     v[9]**2+v[5]*v[12]+2*t-1])


def remaining():
    start = {**triple_zero, **{v[i]: 0 for i in (6, 7, 8, 11, 15, 16, 18)}}
    graph = C*O.inv()
    for eps in (1, -1):
        degenerate = {**start, v[9]: eps, v[12]: eps*t, v[5]: -2*eps}
        assert graph[:, 2].xreplace(degenerate).applyfunc(sp.cancel) == sp.Matrix([0, 0, 0, -eps, 0, -v[17]])
        assert graph[:, 5].xreplace(degenerate).applyfunc(sp.cancel) == sp.Matrix([0, 0, 0, 0, 0, -eps])
        for root in (sp.I, -sp.I):
            special = {**start, t: root, v[6]: 1, v[13]: eps, v[5]: 2*eps, v[9]: -eps, v[12]: -eps*root}
            assert any(z and not z.free_symbols for z in
                       (sp.simplify(f.xreplace(special)/v[17]) for f in M))
            special[v[17]] = 0
            assert graph[:, 2].xreplace(special).applyfunc(sp.simplify) == sp.Matrix([0, 0, 0, eps, 0, 0])
            assert graph[:, 5].xreplace(special).applyfunc(sp.simplify) == sp.Matrix([0, 0, 0, 0, 0, eps])

    data = {**start, t: -a**2, v[5]: -a-1/a, v[9]: a, v[12]: -a}
    # Exact successive linear eliminations; all multiplying factors are known units.
    units = (a, a-1, a+1, a**2+1)
    for j in (10, 17, 14, 19):
        found = []
        for equation in M:
            co = sp.factor(equation.xreplace(data)/v[j])
            if co and not (co.free_symbols-{a}):
                if all(f in units for q in sp.fraction(co) for f, _ in sp.factor_list(q)[1]):
                    found.append(co)
        assert found
        data[v[j]] = 0
    rem = {sp.factor(f.xreplace(data)) for f in M}
    assert rem == {0, -v[20]*(a**4+6*a**2+1)/(2*a*(a**2+1))}


if __name__ == "__main__":
    three_letter_support()
    two_two_core()
    remaining()
    print("PASS all three-eigenvalue unit charts, both isolated degree-four obstructions, the full two-plane core, all forbidden paths and the exceptional pure corrections")
