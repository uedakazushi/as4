"""Exclude the entire L=0, k=0 physical phase locus via a rational unit certificate."""
import gzip
import json
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpz

import verify_first_I_unrestricted_beta_fixed_infinity_finite as fixed

inf = fixed.infinity
R = fmpq_mpoly_ctx.get(("n","s","r","k","x","y","t"))
n,s,r,k,x,y,t = R.gens()
ZERO = R.constant(0)
UNITS = (n,n-1,n+1,n-3,s,s-1,s+1,r,k-1,k+1,k*k+2*k-1,s-r,n*r-r*r-r-1)
CERT = inf.ROOT / "certificates/first_I_unrestricted_beta_fixed_kzero_empty.json.gz"


def trim(poly):
    return inf.cubic.primitive([poly],UNITS)[0]


def physical_gamma():
    with gzip.open(inf.cubic.SOURCE,"rt") as stream:
        data = json.load(stream)["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    line = [fmpq_mpoly(q,inf.cubic.NATIVE).to_dict() for q in data["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]]
    floor = min(j-a-c for term in line for _,j,a,c,_ in term)
    assert all((j-a-c-floor)%2==0 for term in line for _,j,a,c,_ in term)
    return [inf.B.from_dict({(i,(j-a-c-floor)//2,a,c,l):value for (i,j,a,c,l),value in term.items()}) for term in line]


def lift(poly):
    return R.from_dict({(i,j,a,l,0,0,0):c for (i,j,a,h,l),c in poly.to_dict().items() if h==0})


def source_rows():
    nn,ss,rr,_,_ = inf.B.gens()
    spec = (nn,ss,rr,-1-rr,inf.B.constant(0))
    rows = [[lift(q.compose(*spec)) for q in row] for row in inf.matrix()]
    e = list(map(lift,fixed.DIRECTION))
    num0,den0 = -(2*s+r+1),2*(s*s-1)
    num2 = 3*n*s*s-3*n*s*r+n*s-2*n*r*r+n*r-2*s*s*r+s*s+4*s*r*r+2*s*r-3*r*r-2
    den2 = 4*(s*s-1)*(s-r)
    point = [den2*(den0*e[0]*t+x+num0),den0*den2*e[1]*t,
             den0*(den2*e[2]*t+y+num2),den0*den2]
    polys = [trim(sum((q*prod(v**a for v,a in zip(point,mon)) for q,mon in zip(row,fixed.PHASE)),ZERO)) for row in rows]
    gamma = trim(sum((lift(q.compose(*spec))*v for q,v in zip(physical_gamma(),point)),ZERO))
    deriv = gamma.derivative(5)
    assert deriv == r/3 and not gamma.derivative(6)
    base = gamma.compose(n,s,r,k,x,ZERO,t)
    assert gamma == deriv*y+base
    result = []
    for q in polys:
        assert q.degrees()[5] <= 1
        result.append(trim(deriv*q.compose(n,s,r,k,x,ZERO,t)+(y-base)*q.derivative(5)))
    return result


def main():
    src = source_rows()
    with gzip.open(CERT,"rt") as stream:
        packet = json.load(stream)
    assert packet["source_sha256"] == inf.cubic.DIGEST
    gates = UNITS+(y,)
    history = []
    for op,*args in packet["instructions"]:
        if op=="source":
            i, = args
            assert 0 <= i < len(src)
            z = src[i]
        elif op=="combine":
            z = ZERO
            for i,w in args:
                assert 0 <= i < len(history)
                z += fmpz(w)*history[i]
        else:
            i,j = args
            assert 0 <= i < len(history)
            if op=="multiply":
                assert 0 <= j < len(R.gens())
                z = history[i]*R.gens()[j]
            else:
                assert op=="divide" and 0 <= j < len(gates)
                z,rem = divmod(history[i],gates[j])
                assert not rem
        assert z
        history.append(inf.primitive(z))
    assert history[-1] == -1
    print("PASS exact original fifteen quadrics and Pfaffian, L=0, k=0 physical phase ideal is the unit ideal.")


if __name__ == "__main__":
    main()
