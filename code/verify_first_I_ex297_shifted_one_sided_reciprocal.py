"""Exclude the reciprocal-parent additive sheet at k^2=-1 via two true resultants."""
from functools import cache
from math import prod

import sympy as sy
from flint import fmpq, fmpq_mpoly_ctx

from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_strategy279_joint_nil_phase import projected_forms

RING = fmpq_mpoly_ctx.get(("r", "t", "D", "i"))
r, t, D, i = RING.gens()
ONE, ZERO = RING.constant(1), RING.constant(0)
MODULUS = i*i + 1
rr, tt, dd = sy.symbols("r t D")
K = sy.I
J = 2 - K


def mul(a, b):
    return (a*b) % MODULUS


def conjugate(p):
    return RING.from_dict({m: c*(-1)**m[-1] for m, c in p.to_dict().items()})


def power(p, e):
    if not e:
        return ONE
    h = power(p, e//2)
    h = mul(h, h)
    return mul(h, p) if e % 2 else h


def convert(p):
    terms = {}
    for m, c in sy.Poly(p, rr, tt, dd, extension=K).terms():
        for j, a in enumerate(c.as_real_imag()):
            if a:
                terms[m + (j,)] = fmpq(str(a))
    return RING.from_dict(terms)


def reduced(p):
    return sy.cancel(p, extension=K)


def fraction(p):
    return tuple(convert(z) for z in sy.fraction(reduced(p)))


def graph():
    a = J*(K**2-1)*dd**3 + K*(J**2-1)
    b = K*(J**2-2*J-1)*dd + J*(K**2-2*K-1)*dd**2
    assert sy.gcd(a, b, extension=K) == 1
    eta = reduced(b/a)

    def scalar(k, v):
        return reduced(-1-2*k*eta/(v*eta*(k*k-1)+2*k-(k*k-1)))

    f, g = scalar(K, dd), scalar(J, 1/dd)
    w = reduced(g-f)
    s = rr*(eta-rr)/(eta*rr-1)
    units = [rr, rr-1, rr+1, dd, dd-1, dd+1, a, eta,
             sy.denom(f), sy.denom(g), w, s, s-1, s+1, s-rr]
    factors = []
    for unit in units:
        for entry in sy.fraction(reduced(unit)):
            for factor, _ in sy.factor_list(entry, extension=K)[1]:
                u = convert(factor)
                if u not in factors:
                    factors.append(u)
    return tuple(map(fraction, (f, w, s))), factors + [t]


def strip(p, units):
    for u in units:
        conjugated = conjugate(u)
        norm = mul(u, conjugated)
        while p:
            quot, rem = divmod(mul(p, conjugated), norm)
            if rem:
                break
            p = quot
    return p/p.leading_coefficient() if p else p


def joint_rows():
    # y=Ac-uC and d here equals -D. Clear a common denominator in both
    # members of each native pair before multiplying its second member by rD.
    ring = fmpq_mpoly_ctx.get(("M", "u", "A", "L", "k", "j", "d", "y"))
    M, u, A, L, k, j, d, y = ring.gens()
    r0, one, zero = u*A, ring.constant(1), ring.constant(0)
    args = ((M*y+r0*r0+r0+1, r0), (u, one), (A, one), (L*y-r0-1, u),
            (k, one), (one, A), ((L+1)*y-r0-1, A), (j, one))
    units = [u, A, u-1, u+1, u*u+1, k-1, k+1, j-1, j+1,
             k*k+2*k-1, j*j+2*j-1, k, j, d, y, r0-1, u-A]
    src = projected_forms()
    rows = []
    for index in (1, 4):
        pair = src[index]
        caps = list(map(max, zip(*(p.degrees() for p in pair))))
        polys = []
        for p in pair:
            polys.append(sum((c*prod(a**e*b**(h-e) for (a, b), e, h in zip(args, m, caps))
                              for m, c in p.to_dict().items()), zero))
        row = polys[0] - r0*d*polys[1]
        for unit in units:
            while row and not row % unit:
                row //= unit
        rows.append(row/row.leading_coefficient())
    return rows


def substitute_joint(p, graph_data, units):
    (f, fd), (w, wd), (s, sd) = graph_data
    ds = p.to_dict()
    low = min(m[1]-m[2] for m in ds)
    assert all((m[1]-m[2]-low) % 2 == 0 for m in ds)
    powers = {(M, (u-A-low)//2, A, L, k, j, d, y): c
              for (M, u, A, L, k, j, d, y), c in ds.items()}
    caps = list(map(max, zip(*powers)))
    args = (((r+1)*wd, w), (s, sd), (r, ONE), (mul(f, wd), mul(fd, w)),
            (i, ONE), (2-i, ONE), (-D, ONE), ((r+1)*t, ONE))

    @cache
    def term(j, e):
        a, b = args[j]
        return mul(power(a, e), power(b, caps[j]-e))

    out = ZERO
    for m, c in powers.items():
        v = ONE
        for j, e in enumerate(m):
            v = mul(v, term(j, e))
        out += c*v
    return strip(out, units)


def phase_rows(graph_data, units):
    (f, fd), (w, wd), (s, sd) = graph_data
    nnum = mul(r*r+r+1, w) + (r+1)**2*t*wd
    nden = r*w
    lnum, lden = (r+1)*t*mul(f, wd), mul(fd, w)
    source, _ = original_data()

    @cache
    def weight(a, b, e, na, nb, ne):
        left = mul(power(nnum, a), power(nden, na-a))
        mid = mul(power(s, b), power(sd, nb-b))
        right = mul(power(lnum, e), power(lden, ne-e))
        return mul(mul(left, mid), right)

    rows = []
    for idx in (10, 0, 1, 2):
        p = source[idx]
        na, nb, _, ne, *_ = p.degrees()
        groups = {}
        for (a, b, h, e, d, z, Y, k), c in p.to_dict().items():
            block = groups.setdefault((a, b, e, Y), {})
            m = (h+d, 0, d+z, k%2)
            block[m] = block.get(m, 0) + c*(-1)**(k//2)
        row = [ZERO, ZERO]
        for (a, b, e, Y), coeff in groups.items():
            row[Y] += mul(RING.from_dict(coeff), weight(a, b, e, na, nb, ne))
        rows.append(row)
    x, y = rows[0]
    return [strip(mul(y, a)-mul(x, b), units) for a, b in rows[1:]]


def minor(a, b, units):
    assert a.degrees()[1] == b.degrees()[1] == 1
    return strip(mul(a.subs({1: 0}), b.derivative(1))
                 - mul(b.subs({1: 0}), a.derivative(1)), units)


def check():
    graph_data, units = graph()
    p, q = (substitute_joint(f, graph_data, units) for f in joint_rows())
    joint = minor(p, q, units)
    assert joint.degrees() == (2, 0, 10, 1)
    phase = phase_rows(graph_data, units)
    norms = []
    for q in phase[1:]:
        auxiliary = minor(phase[0], q, units)
        res = strip(auxiliary.resultant(joint, 0) % MODULUS, units)
        norms.append(mul(res, conjugate(res)))
    assert norms[0].degrees() == (0, 0, 130, 0)
    assert norms[1].degrees()[:2] == (0, 0)
    assert norms[0].gcd(norms[1]).is_constant()
    print("PASS additive reciprocal one-sided sheet: two native r-resultants have coprime norms")


if __name__ == "__main__":
    check()
