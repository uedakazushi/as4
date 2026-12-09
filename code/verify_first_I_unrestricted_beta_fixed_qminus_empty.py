"""Exclude q-minus on the entire fixed boundary divisor and certify its phase product."""
import gzip
import json
from math import gcd, lcm, prod

from flint import fmpq, fmpz

import verify_first_I_unrestricted_beta_fixed_kzero_empty as fixed

R = fixed.R
n,s,r,k,x,y,t = R.gens()
ZERO = R.constant(0)
ONE = R.constant(1)
FIELD = k*k-2*k-1
GATES = fixed.UNITS+(y,)
CERT = fixed.inf.ROOT / "certificates/first_I_unrestricted_beta_fixed_qminus_empty.json.gz"


def source_rows():
    nn,ss,rr,_,kk = fixed.inf.B.gens()
    spec = (nn,ss,rr,-1-rr,kk)
    rows = [[fixed.lift(q.compose(*spec)) for q in row] for row in fixed.inf.matrix()]
    e = list(map(fixed.lift,fixed.fixed.DIRECTION))
    num0,den0 = -(2*s+r+1),2*(s*s-1)
    num2 = 3*n*s*s-3*n*s*r+n*s-2*n*r*r+n*r-2*s*s*r+s*s+4*s*r*r+2*s*r-3*r*r-2
    den2 = 4*(s*s-1)*(s-r)
    points = [den2*(den0*e[0]*t+x+num0),den0*den2*e[1]*t,
              den0*(den2*e[2]*t+y+num2),den0*den2]
    polys = [fixed.trim(sum((q*prod(v**a for v,a in zip(points,m)) for q,m in zip(row,fixed.fixed.PHASE)),ZERO)) for row in rows]
    gamma = fixed.trim(sum((fixed.lift(q.compose(*spec))*v for q,v in zip(fixed.physical_gamma(),points)),ZERO))
    deriv = gamma.derivative(5)
    assert fixed.trim(deriv).is_constant() and not gamma.derivative(6)
    base = gamma.compose(n,s,r,k,x,ZERO,t)
    assert gamma == deriv*y+base and all(q.degrees()[5]<=1 for q in polys)
    return [fixed.trim(deriv*q.compose(n,s,r,k,x,ZERO,t)+(y-base)*q.derivative(5)) for q in polys]


def rational_primitive(pair):
    c = pair[0].coeffs()+pair[1].coeffs()
    assert c
    scale = fmpq(lcm(*(int(a.q) for a in c)),gcd(*(int(a.p) for a in c)))
    return tuple(scale * p for p in pair)


def replay(source, tape):
    history = []
    for op,*args in tape:
        if op == "source":
            i, = args
            assert 0 <= i < len(source)
            result = source[i]
        elif op == "combine":
            result = [ZERO,ZERO]
            for i,c,d in args:
                assert 0 <= i < len(history)
                c,d = fmpz(c),fmpz(d)
                a,b = history[i]
                result[0] += c*a+d*b
                result[1] += d*a+(c+2*d)*b
        else:
            i,j = args
            assert 0 <= i < len(history)
            if op == "multiply":
                assert 0 <= j < len(R.gens())
                result = [p*R.gens()[j] for p in history[i]]
            else:
                assert op == "divide" and 0 <= j < len(GATES)
                parts = [divmod(p,GATES[j]) for p in history[i]]
                assert all(not rem for _,rem in parts)
                result = [q for q,_ in parts]
        history.append(rational_primitive(result))
    return history[-1]


def reduced_pair(q):
    reduced = (q%FIELD).to_dict()
    pair = [R.from_dict({m[:3]+(0,)+m[4:]: a for m,a in reduced.items() if m[3]==i}) for i in (0,1)]
    for gate in fixed.UNITS:
        while any(pair) and all(not z%gate for z in pair):
            pair = [z//gate for z in pair]
    return pair


def main():
    rows = source_rows()
    with gzip.open(CERT,"rt") as stream:
        data = json.load(stream)
    assert data["source_sha256"] == fixed.inf.cubic.DIGEST
    polynomial, imaginary = replay([(q,ZERO) for q in rows],data["product"])
    assert not imaginary
    def coeff(i,j):
        return R.from_dict({m[:4]+(0,0,0):v for m,v in polynomial.to_dict().items() if m[4:]==(i,0,j)})
    a,b,d,c,e = [coeff(i,j) for i,j in ((1,1),(0,1),(2,0),(1,0),(0,0))]
    assert polynomial == a*x*t+b*t+d*x*x+c*x+e
    assert a == -4*(k*k-1)*(s*s-1)*(s-r) and b == 8*k*(r-1)*(s*s-1)*(s-r)
    assert d == r*(k*k-1) and e == -2*k*(r-1)*(s-r)
    assert c == s*(k*k-1)*(1-r)+2*k*r*(s-r)
    assert a*a*e-a*b*c+b*b*d == -32*k*(k*k-1)*FIELD*r*(r-1)*(s+1)**2*(s-r)**2*(s-1)**3
    assert (polynomial-2*k*(r-x-1)*(4*(s*s-1)*(s-r)*t-s-r*x+r))%FIELD == 0
    branches = [[q.compose(n,s,r,k,r-1,y,t) for q in rows],
                [4*(s*s-1)*(s-r)*q.compose(n,s,r,k,x,y,ZERO)+(s+r*x-r)*q.derivative(6) for q in rows]]
    assert all(q.degrees()[6]<=1 for q in rows)
    for line,tape in zip(branches,data["branches"],strict=True):
        z = replay([reduced_pair(q) for q in line],tape)
        assert all(v.is_constant() for v in z) and any(z)
    z = replay([(q.subs({"k":2}),ZERO) for q in rows],data["two"])
    assert z == (-ONE,ZERO)
    q10 = rows[10]
    on_zero = 4*(s*s-1)*q10.compose(n,s,r,k,ZERO,y,ZERO) + q10.derivative(6).compose(n,s,r,k,ZERO,y,ZERO)
    assert fixed.trim(on_zero) == k*(k-2)
    eliminated = (a*x+b)*q10.compose(n,s,r,k,x,y,ZERO)-(d*x*x+c*x+e)*q10.derivative(6)
    assert eliminated.derivative(5) == -fmpq(3,2)*x*FIELD*(s+1)*(s-r)*r*r*(s-1)**2
    print("PASS general L phase product, q-minus and k=2 exclusion, and one-phase reconstruction for r!=1.")


if __name__ == "__main__":
    main()
