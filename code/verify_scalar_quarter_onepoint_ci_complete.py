"""Replay the closed ratio calculations over Q(i), using Singular for ideal reduction."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import sympy as S
from sympy import I

from scalar_quarter_onepoint_radical_chart import finite_ratio,g

t,b,c,d,x,y,angle = S.symbols("t b c d x y angle")
FACTORS = {
    "zero":t, "one":t-1, "minus":t+1, "eighth":t**2-I, "quadratic":2*t**2-3*t+2,
    "cubic-plus":2*t**3+(-1+I)*t**2+(-1-I)*t+2,
    "cubic-minus":2*t**3+(-1-I)*t**2+(-1+I)*t+2,
    "quartic":2*t**4-4*t**3+5*t**2-4*t+2,
}


def eliminate_constants(equations,quadrics):
    while True:
        choices = []
        for n,p in enumerate(equations):
            for v in p.free_symbols-{t,angle}:
                coef = p.coeff(v)
                if coef and not coef.free_symbols and v not in S.expand(p-v*coef).free_symbols:
                    choices.append((not str(v).startswith("h"),len(S.Add.make_args(p)),str(v),n,v,coef))
        if not choices:
            return [p for p in equations if p!=0],quadrics
        _,_,_,n,v,coef = min(choices)
        value = S.expand(v-equations[n]/coef)
        equations = [S.expand(p.subs(v,value)) for p in equations]
        quadrics = [S.expand(p.subs(v,value)) for p in quadrics]


def polynomial_input(p,variables):
    terms = []
    for powers,coef in S.Poly(p,*variables).terms():
        scalar = "("+str(coef).replace("I","ii")+")"
        factors = [str(v)+"^"+str(n) for v,n in zip(variables,powers) if n]
        terms.append("*".join([scalar]+factors))
    return "+".join(terms) or "0"


def restrictions(factor,beta,alpha,sub):
    if beta and factor!="minus":
        charts = [{b:x**2,c:(1+t)*x*y,d:-(1+t)*y**2}]
    elif beta:
        charts = [{b:x,c:angle*x,d:y},{b:x,c:-angle*x,d:y}]
    else:
        charts = [{b:0,c:x,d:y}]
        if factor=="eighth":
            charts.append({b:(1+t)*x,c:(1+t)*y,d:-alpha*y})
    return [{v:S.sympify(expr).subs(sub) for v,expr in chart.items()} for chart in charts]


def closed_case(factor,beta,level):
    Q,W = finite_ratio(t)
    f = FACTORS[factor]
    sub = {g("012"):0,g("112"):beta}
    if S.degree(f,t)==1:
        sub[t] = S.solve(f,t)[0]
    if factor!="minus":
        sub[g("002")] = 0
    if beta:
        assert factor!="one"
        sub[g("102")] = 0
        sub[g("120")] = level
    else:
        sub[g("102")] = level
    P = [S.expand(p.subs(sub)) for p in Q.values()]
    W = [S.expand(w.subs(sub)) for w in W]
    if t not in sub:
        P.append(f)
    if factor=="minus" and beta:
        P.append(g("002")+angle**2)

    charts = restrictions(factor,beta,level,sub)
    # Verify that the displayed maps enter the third conic before the remaining elimination.
    for chart in charts:
        evaluated = S.expand(W[2].subs(chart))
        if factor=="minus" and beta:
            evaluated = evaluated.subs(g("002"),-angle**2)
        assert S.expand(evaluated)==0
    eqs,forms = eliminate_constants(P,W)
    variables = sorted({v for p in eqs+forms for v in p.free_symbols}-{b,c,d,t},key=str)
    if t not in sub:
        variables.append(t)
    # The angle may be eliminated from the quadrics if both sheets coalesce identically.
    for chart in charts:
        if angle in set().union(*(expr.free_symbols for expr in chart.values())) and angle not in variables:
            variables.append(angle)
    if not variables:
        variables = [S.Symbol("unused")]
    def emit(poly):
        return polynomial_input(poly,variables)
    name = f"{factor}-{beta}-{level}"
    lines = ["ring R=(0,ii),("+",".join(map(str,variables))+"),dp;", "minpoly=ii^2+1;",
             "option(redSB);","ideal Q="+",".join(map(emit,eqs))+";","ideal G=std(Q);"]
    results = []
    for j,chart in enumerate(charts):
        degree = 4 if beta and factor!="minus" else 2
        n = 2*degree
        matrix = "M"+str(j)
        lines.append(f"matrix {matrix}[{n}][{n}];")
        for i,form in enumerate(forms[:2]):
            poly = S.Poly(form.subs(chart),x,y)
            for power in range(degree+1):
                coefficient = emit(poly.coeff_monomial(x**power*y**(degree-power)))
                for shift in range(degree):
                    row = i*degree+shift+1
                    col = power+shift+1
                    lines.append(f"{matrix}[{row},{col}]=reduce({coefficient},G);")
        result = "r"+str(j)
        lines.append(f"poly {result}=reduce(det({matrix}),G);")
        results.append(result)
    product = "*".join(results)
    lines.extend([f'if (reduce({product},G)==0) {{print("PASS-{name}");}}',
                  'else {print("NONZERO-REMAINDER");}',"quit;"])
    return name,"\n".join(lines)


def singular_command():
    selected = os.environ.get("AS4_SINGULAR") or shutil.which("Singular")
    env = dict(os.environ)
    if not selected:
        for root in (Path("/tmp/as4_exception_pkg/usr"),Path("/tmp/as4-singular/usr")):
            candidate = root/"bin/Singular"
            if candidate.is_file():
                selected = str(candidate)
                env["LD_LIBRARY_PATH"] = str(root/"lib/x86_64-linux-gnu")+os.pathsep+env.get("LD_LIBRARY_PATH","")
                break
    if not selected:
        raise RuntimeError("Install Singular or set AS4_SINGULAR to its executable.")
    return selected,env


def check():
    program,env = singular_command()
    cases = [(f,1,s) for f in FACTORS if f!="one" for s in (0,1)]
    cases += [(f,0,s) for f in ("one","minus","eighth") for s in (0,1)]
    Q,_ = finite_ratio(1)
    assert S.expand(Q["1222"]-2*I*g("112"))==0
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp)/"closed.sing"
        for f,beta,level in cases:
            name,content = closed_case(f,beta,level)
            script.write_text(content)
            completed = subprocess.run([program,"--no-rc","--no-shell","-q",str(script)],
                                       capture_output=True,text=True,env=env,check=True)
            output = completed.stdout.splitlines()
            assert not any(line.lstrip().startswith("?") for line in output),completed.stdout
            assert output.count("PASS-"+name)==1,completed.stdout
    print(f"PASS: all {len(cases)} closed charts exclude K nonzero; all one-point CI nets classified")


if __name__ == "__main__":
    check()
