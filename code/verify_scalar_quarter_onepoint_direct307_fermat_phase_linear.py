"""An all-parameter linear phase constraint on the three-active Fermat graph."""
import hashlib
import json
from itertools import combinations

import sympy as sp

from scalar_quarter_native_pfaffians import native_pfaffians
from verify_scalar_quarter_onepoint_direct306_symmetric_fermat_empty import SOURCE, SOURCE_SHA


def signed_rows():
    buf = SOURCE.read_bytes()
    assert hashlib.sha256(buf).hexdigest() == SOURCE_SHA
    data = json.loads(buf)
    x0,y0,z0 = sp.symbols("x y z")
    basis = sp.Matrix([[sp.sympify(q,locals={"x":x0,"y":y0,"z":z0}) for q in row]
                       for row in data["kernel"]])
    native = native_pfaffians(basis,(x0,y0,z0),(y0,))
    assert native["unit_denominator_exponents"] == [0,2,0]
    ctx = native["context"]
    one = ctx.constant(1)
    zero = ctx.constant(0)
    _,t,*tail = ctx.gens()
    x,y,z = tail[-3:]
    substitutions = [one]+list(ctx.gens()[1:])

    def dehomogenize(f):
        return f.compose(*substitutions)

    Y = [[dehomogenize(f) for f in row] for row in native["C"]]
    pivot = (0,1,6,7)
    rest = (2,8,3,4,5,9,10,11)
    pf = lambda indices: dehomogenize(native["pfaffian"](tuple(sorted(indices))))
    assert pf(pivot) == -y**4/2
    top_null = [-y*(x+z*t),-y*y*t,y*y]
    row = [sum((top_null[i]*Y[i][j] for i in range(3)),zero) for j in range(12)]
    assert all(not row[j] for j in (0,1,2,6,7,8))

    columns = rest[2:]
    def signed_pf(indices):
        parity = sum(a>b for i,a in enumerate(indices) for b in indices[i+1:])
        return (-1)**parity * pf(indices)

    S = [[signed_pf(pivot+(i,j)) for j in columns] for i in rest[:2]]
    assert not pf(pivot+rest[:2])
    assert all(2*f == -y*y*row[j] for f,j in zip(S[0],columns))
    weights = (1,1,1,x,z,y)
    assert sum((b*f for b,f in zip(weights,S[0])),zero)==0
    weighted = sum((b*f for b,f in zip(weights,S[1])),zero)
    phase = weighted // y**5
    assert phase*y**5 == weighted and len(phase)==17
    assert phase.derivative(6) == -x*z/2
    assert phase.derivative(2) == z*t/2
    assert phase.derivative(7) == y*t/2
    for i,j in combinations(range(6),2):
        ordered = pivot+(2,8,columns[i],columns[j])
        minor = S[0][i]*S[1][j]-S[0][j]*S[1][i]
        assert minor == -pf(pivot)*signed_pf(ordered)
    return ctx,S


def check():
    signed_rows()
    print("PASS. A signed 17-term necessary equation gives three global unit pivots on the three-active Fermat chart.")


if __name__=="__main__":
    check()
