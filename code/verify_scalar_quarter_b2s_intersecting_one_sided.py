"""Either horizontal chart with opposite one-sided parent products forces the native Pfaffian to vanish."""
from functools import cache
from itertools import combinations
import subprocess

import sympy as sp
from sympy.polys.rings import ring

from scalar_quarter_b2s_intersecting_words import A, B, c, e, h, l, native_pairing, parent_data, phases
from verify_scalar_quarter_b2s_difference_nil_planes import singular_polynomial
from verify_scalar_quarter_onepoint_ci_complete import singular_command


PIVOTS = {
    "x": [(7,"wxz"), (4,"wyw"), (5,"zzy"), (6,"wzy"), (8,"wyz"), (10,"wxy"), (11,"wxx")],
    "y": [(8,"wxz"), (9,"wyz"), (4,"wxw"), (5,"wxy"), (7,"zzx"), (6,"wyy"), (10,"wxx")],
}


def check(chart):
    rows, words = parent_data(chart, 0)
    substitutions = {}
    for index, name in PIVOTS[chart]:
        variable = phases[index]
        row = rows[name]
        coefficient = row.coeff(variable)
        assert coefficient and not coefficient.free_symbols
        value = sp.expand(variable - row/coefficient)
        substitutions = {k: f.xreplace({variable:value}).expand() for k,f in substitutions.items()}
        substitutions[variable] = value
        rows = {k: f.xreplace({variable:value}).expand() for k,f in rows.items()}
    remaining = phases[9] if chart == "x" else phases[11]
    variables = (remaining, A, B, l, c, e, h)
    domain, *_ = ring(variables, sp.QQ_I)
    def polynomial(expr):
        return singular_polynomial(domain.from_expr(expr))
    words = {k: f.xreplace(substitutions).expand() for k,f in words.items()}
    matrix = native_pairing(words)
    script = ["ring R=(0,ii),("+",".join(map(str,variables))+",s),dp;minpoly=ii^2+1;option(redSB);"]
    generators = [polynomial(f) for f in rows.values() if f] + ["s*e-1"]
    script.append("ideal eq="+",".join(generators)+";ideal G=slimgb(eq);")
    def suffix(idx):
        return "".join(format(j,"x") for j in idx)
    for pair, value in matrix.items():
        if value:
            script.append("poly m"+suffix(pair)+"=reduce("+polynomial(value)+",G);")
    @cache
    def pf(indices):
        if not indices:
            return "1"
        terms = []
        for j in range(1,len(indices)):
            pair = (indices[0],indices[j])
            if matrix[pair]:
                terms.append(("+" if j%2 else "-")+"m"+suffix(pair)+"*"+pf(indices[1:j]+indices[j+1:]))
        label = "p"+suffix(indices)
        script.append("poly "+label+"=reduce(0"+"".join(terms)+",G);")
        return label
    base = tuple(range(6))
    principal = pf(base)
    border = [pf(base+pair) for pair in combinations(range(6,12),2)]
    script.extend(["ideal F="+",".join(border)+";ideal H=slimgb(G+F);",
                   'if(reduce('+principal+',H)==0){print("PRINCIPAL_MEMBERSHIP");}quit;'])
    program, env = singular_command()
    result = subprocess.run([program,"-q"],input="\n".join(script),text=True,capture_output=True,
                            env=env,check=True,timeout=360)
    assert "PRINCIPAL_MEMBERSHIP" in result.stdout.splitlines(), result.stdout
    assert not any(line.lstrip().startswith("?") for line in result.stdout.splitlines()), result.stdout


if __name__ == "__main__":
    for chart in PIVOTS:
        check(chart)
    print("PASS every intersecting one-sided balanced difference pair in both horizontal charts forces the principal Pfaffian to vanish")
