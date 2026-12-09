"""Exact scalar-quarter Pfaffians for square-containing nonuniform flags."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile

import sympy as S
from sympy.polys.rings import ring

from scalar_quarter_fixed_projection_kernel import PAIRS,reconstruct
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from verify_cy_three_commutators_reduction import Y
from verify_scalar_quarter_onepoint_ci_complete import singular_command


def gauss_kernel(quadrics):
    return reconstruct(quadrics)


def ring_input(poly):
    return "+".join("*".join(["("+str(coef)+")"]+
                             [str(v)+"^"+str(e) for v,e in zip(poly.ring.symbols,powers) if e])
                    for powers,coef in poly.items()) or "0"


def parameter_pfaffians(quadrics,t):
    data = reconstruct_unit_kernel(quadrics,[t],[t])
    K = data["kernel"]
    phases = S.symbols("v:"+str(K.cols))
    polynomials,T,*v = ring([t,*phases],S.QQ)
    for j in range(K.cols):
        denom = S.lcm_list([S.denom(S.cancel(c)) for c in K[:,j]])
        assert S.Poly(denom,t).length()==1
        K[:,j] = K[:,j].applyfunc(lambda c:S.cancel(c*denom))
    C = [[polynomials.zero for _ in range(12)] for _ in range(12)]
    for n,(j,k) in enumerate(PAIRS):
        C[j][k] = sum((polynomials.from_expr(K[n,h])*v[h] for h in range(K.cols)),polynomials.zero)
        C[k][j] = -C[j][k]

    @lru_cache(None)
    def pf(indices):
        if not indices:
            return polynomials.one
        return sum(((-1)**(j-1)*C[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])
                    for j in range(1,len(indices))),polynomials.zero)
    p=pf(tuple(range(6)))
    equations = [pf(tuple(range(6))+edge) for edge in combinations(range(6,12),2)]
    return phases,p,equations


def fixed_pfaffians(quadrics):
    data = gauss_kernel(quadrics)
    pf=data["pfaffian_function"]
    return data["symbols"],pf(tuple(range(6))),[pf(tuple(range(6))+e) for e in combinations(range(6,12),2)]


def singular_reduction(commands,expected):
    program,env = singular_command()
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp)/"nonuniform.sing"
        src.write_text("\n".join(commands+["quit;"]))
        run = subprocess.run([program,"--no-rc","--no-shell","-q",str(src)],
                             env=env,capture_output=True,text=True,check=True)
    lines=run.stdout.splitlines()
    assert not any(l.lstrip().startswith("?") for l in lines),run.stdout
    assert lines.count(expected)==1,run.stdout


def unit_rank_check(phases,p,equations,t=None):
    if not p:
        return
    variables = [*phases]+([t] if t is not None else [])+["sat"]
    gate = "sat*t" if t is not None else "sat"
    payload = [ring_input(e) for e in equations if e]
    payload.append(gate+"*("+ring_input(p)+")-1")
    singular_reduction(["ring R=0,("+",".join(map(str,variables))+"),dp;",
                        "ideal Q="+",".join(payload)+";", "ideal G=slimgb(Q);",
                        'if (reduce(1,G)==0){print("UNIT");}'], "UNIT")
