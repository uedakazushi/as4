"""A polynomial Pfaffian identity on every unramified three-mixed Fermat projection."""
import gzip
import hashlib
import json
from functools import cache
from pathlib import Path

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from scalar_quarter_native_pfaffians import native_pfaffians
from verify_scalar_quarter_onepoint_direct309_fermat_ramification_empty import FRAME,ROOT

WEIGHTS = ROOT / "scalar_quarter_onepoint_direct310_fermat_conic.json.gz"
BASE = fmpq_mpoly_ctx.get(("t","h"))
t,h = BASE.gens()
ZERO,ONE = BASE.constant(0),BASE.constant(1)


@cache
def native_data():
    data = FRAME.read_bytes()
    assert hashlib.sha256(data).hexdigest() == "16b3eed4ce103058040ee04ac4d362b8c8090a4c598125494dfd0730f263569e"
    row = next(r for r in json.loads(data)["families"] if r["name"]=="three_mixed")
    x,y,z = sp.symbols("x y z")
    names = {"x":x,"y":y,"z":z}
    frame = sp.Matrix([[sp.sympify(co,locals=names) for co in r] for r in row["kernel"]])
    assert frame[:2,:] == -4*sp.eye(9)[3:5,:]
    return native_pfaffians(frame,(x,y,z),(y,))


@cache
def ray_monomial(a,b,c,power,t_clear,h_clear):
    return ((t*t-h*h)**a*(t*t-1)**b*(h*h-1)**c *
            t**(t_clear+power-a-b)*h**(h_clear-a-c))


@cache
def ray_row(index):
    """Pull back an original Pfaffian and clear a single t,h monomial."""
    native = native_data()
    source = native["SS"] if index == -1 else native["sources"][index][1]
    terms = source.to_dict()
    t_clear = max(0,max(m[9]+m[10]-m[4] for m in terms))
    h_clear = max(0,max(m[9]+m[11] for m in terms))
    result = {}
    for m,co in terms.items():
        a,b,c = m[9:]
        # u4=t*u3. The first eight positions encode (u3,u0,u1,u2,u5,u6,u7,u8).
        mon = (m[3]+m[4],m[0],m[1],m[2],m[5],m[6],m[7],m[8],a+b+c)
        result[mon] = result.get(mon,ZERO) + co*ray_monomial(a,b,c,m[4],t_clear,h_clear)
    return {m:q for m,q in result.items() if q}


def scale_shift(terms,scale,q_power,top_power=0):
    return {(m[0]+top_power,)+m[1:8]+(m[8]+q_power,):scale*c for m,c in terms.items()}


def check_identity(path):
    with gzip.open(path,"rt") as stream:
        tape = json.load(stream)
    weights = [fmpq_mpoly(s,BASE) for s in tape["weights"]]
    assert len(weights) == len(tape["rows"])+1
    result = scale_shift(ray_row(-1),-weights[-1],1,1)
    for weight,(i,q_power) in zip(weights,tape["rows"]):
        assert 0<=i<495 and q_power in (0,1)
        for mon,coeff in scale_shift(ray_row(i),weight,q_power).items():
            result[mon] = result.get(mon,ZERO)+coeff
    assert all(not value for value in result.values())
    return len(tape["rows"]),weights[-1]


def check():
    count,den = check_identity(WEIGHTS)
    F = t*t*h*h+t*t+h*h
    G = 2*t*t*h*h-t*t+h*h
    expected = (h*h-1)*h**4*(t*t-1)**4*(t*t-h*h)**4*F*G/2
    assert count==201 and den==expected
    assert F.compose(h,t)==F and G-G.compose(h,t)==2*(h*h-t*t)
    print("PASS. Every remaining three-mixed Fermat graph satisfies 1/t²+1/h²+1=0.")


if __name__ == "__main__":
    check()
