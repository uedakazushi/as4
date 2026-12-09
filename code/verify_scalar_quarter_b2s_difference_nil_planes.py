"""Check the alternating triple-word and normal-letter exclusions on the entire B2s difference chart."""
from functools import cache
from itertools import combinations, product
import os
from pathlib import Path
import shutil
import subprocess

import sympy as sp
from sympy.polys.rings import ring

from scalar_quarter_two_point_b2s_word_model import A, B, phases, word_model


def check_normal(raw):
    cases = {
        ("z", sp.I): [12, 28, 50, 54, 60, 61, 48, 29, 20, 13, 1],
        ("z", -sp.I): [14, 30, 3, 12, 28, 51, 53, 0, 48, 23, 5, 16],
        ("w", sp.I): [18, 35, 39, 40, 41, 2, 8, 22, 17, 6, 1],
        ("w", -sp.I): [11, 27, 37, 18, 34, 0, 2, 8, 32, 22, 5, 16],
    }
    for (mark, sign), pivots in cases.items():
        eq = [sp.expand(raw[mark+a+b+c] - sign*raw[a+mark+b+c])
              for a, b, c in product("xyzw", repeat=3)]
        matrix, _ = sp.linear_eq_to_matrix(eq, phases)
        minor = sp.expand(matrix[pivots, :len(pivots)].det(method="domain-ge"))
        assert not minor.free_symbols and minor != 0
        if len(pivots) == 11:
            assert matrix[:, 10] + matrix[:, 11] == sp.zeros(64, 1)


def singular_polynomial(polynomial):
    # Each coefficient is parenthesized before the monomial. In Singular,
    # an unparenthesized division immediately after a power can change its exponent.
    variables = polynomial.ring.symbols
    terms = []
    for exponents, coeff in polynomial.items():
        term = ["(" + str(coeff.x) + "+ii*(" + str(coeff.y) + "))"]
        term.extend(str(v) + "^" + str(k) for v, k in zip(variables, exponents) if k)
        terms.append("*".join(term))
    return "+".join(terms) or "0"


def check_double_zero(raw):
    zero = dict.fromkeys(phases[:4], 0)
    left, right, skew = phases[4:7]
    for pair, diag, off in [("zw", left, skew), ("wz", right, skew + (left + right)/2)]:
        for a, b in product("xyzw", repeat=2):
            expected = {"xx": -diag, "xy": -off, "yx": off}.get(a+b, 0)
            assert sp.expand(raw[pair+a+b].subs(zero)-expected) == 0
    r, t, u, f = sp.symbols("r t u f")
    R, *_ = ring([r, t, u, f], sp.QQ_I)
    factor = 2*(1 - 2*r)
    substitution = {**zero, left:r, right:1-r, skew:r/factor,
                    phases[7]:t, phases[8]:u, phases[9]:f}
    mixed = ("xz", "xw", "yz", "yw", "zx", "wx", "zy", "wy")
    matrix = [[R.from_expr(sp.cancel(factor*raw[a+b].subs(substitution))) for b in mixed] for a in mixed]

    @cache
    def pf(indices):
        if not indices:
            return R.one
        return sum(((-1)**(j+1)*matrix[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])
                    for j in range(1,len(indices))), R.zero)

    polynomials = {pf(idx).monic() for idx in combinations(range(8),6) if pf(idx)}
    assert len(polynomials) == 27
    generators = [singular_polynomial(p) for p in polynomials] + ["h*(1-2*r)-1"]
    script = "ring R=(0,ii),(f,u,t,r,h),dp;minpoly=ii^2+1;\n"
    script += "ideal F=" + ",".join(sorted(generators)) + ";\nideal G=slimgb(F);\n"
    script += 'if(reduce(poly(1),G)==0){print("B2S_UNIT_CERTIFIED");}quit;\n'
    program = os.environ.get("AS4_SINGULAR") or shutil.which("Singular")
    if not program:
        program = next(str(p) for p in map(Path, ["/workspace/as4-cas/root/usr/bin/Singular",
                                                  "/tmp/as4_exception_pkg/usr/bin/Singular"]) if p.is_file())
    env = os.environ.copy()
    library = Path(program).resolve().parents[1]/"lib/x86_64-linux-gnu"
    if library.is_dir():
        env["LD_LIBRARY_PATH"] = str(library)+os.pathsep+env.get("LD_LIBRARY_PATH","")
    result = subprocess.run([program,"-q"], input=script, text=True, capture_output=True,
                            check=True, timeout=100, env=env)
    assert "B2S_UNIT_CERTIFIED" in result.stdout.splitlines(), result.stdout
    assert not any(row.lstrip().startswith("?") for row in result.stdout.splitlines()), result.stdout


if __name__ == "__main__":
    words = word_model("difference")
    check_double_zero(words)
    check_normal(words)
    print("PASS both B2s difference nil forms have rank two and neither parent is the secant of the nils")
