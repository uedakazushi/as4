"""Univariate polynomials over Q(omega), omega^2+omega+1=0.

Coefficients use the existing exact CF type with degree-zero u,v,d. The
polynomial variable here is tau, rather than CF's rational-function tau.
"""
from flint import fmpz_poly, fmpq_mpoly_ctx, fmpq_mpoly
from first_I_cyclotomic_field import CF, ZERO, ONE


def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    assert all(max(c.u.degree(), c.v.degree(), c.d.degree()) <= 0 for c in p)
    return p


def scalar(n):
    return CF(fmpz_poly([n]))


def add(a, b):
    return trim([(a[j] if j < len(a) else ZERO)+(b[j] if j < len(b) else ZERO)
                 for j in range(max(len(a), len(b)))])


def negative(a):
    return [-c for c in a]


def subtract(a, b):
    return add(a, negative(b))


def multiply(a, b):
    if not a or not b:
        return []
    out = [ZERO]*(len(a)+len(b)-1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            out[i+j] = out[i+j]+c*d
    return trim(out)


def scale(a, c):
    return trim([v*c for v in a])


def divide(a, b):
    a, b = trim(a), trim(b)
    assert b, 'division by zero polynomial'
    inverse = b[-1].inverse()
    q = [ZERO]*max(0, len(a)-len(b)+1)
    while a and len(a) >= len(b):
        at = len(a)-len(b)
        c = a[-1]*inverse
        q[at] = c
        for j, v in enumerate(b):
            a[at+j] = a[at+j]-c*v
        a = trim(a)
    return trim(q), a


def gcd(a, b):
    a, b = trim(a), trim(b)
    while b:
        _, r = divide(a, b)
        a, b = b, r
    return scale(a, a[-1].inverse()) if a else []


def extended_gcd(a, b):
    """Return monic g,s,t with g=s*a+t*b, using only constant inverses."""
    original_a, original_b = trim(a), trim(b)
    a, b = original_a, original_b
    s0, s1, t0, t1 = [ONE], [], [], [ONE]
    while b:
        q, r = divide(a, b)
        a, b = b, r
        s0, s1 = s1, subtract(s0, multiply(q, s1))
        t0, t1 = t1, subtract(t0, multiply(q, t1))
    assert a
    inverse = a[-1].inverse()
    g, s, t = scale(a, inverse), scale(s0, inverse), scale(t0, inverse)
    assert add(multiply(s, original_a), multiply(t, original_b)) == g
    return g, s, t


def to_field(p):
    """View a Q(omega)-coefficient polynomial as one CF with constant denominator."""
    import math
    p = trim(p)
    denominator = math.lcm(*(int(c.d[0]) for c in p))
    return CF(fmpz_poly([int(c.u[0])*(denominator//int(c.d[0])) for c in p]),
              fmpz_poly([int(c.v[0])*(denominator//int(c.d[0])) for c in p]),
              fmpz_poly([denominator]))


def conjugate(a):
    return trim([CF(c.u-c.v, -c.v, c.d) for c in a])


def from_rational_polynomial(p):
    return trim([scalar(int(c)) for c in p])


def numerator(c):
    return trim([CF(fmpz_poly([int(c.u[j])]), fmpz_poly([int(c.v[j])]))
                 for j in range(max(len(c.u), len(c.v)))])


def parse(text):
    ctx = fmpq_mpoly_ctx.get(('a', 'tau'))
    out = []
    for (a, b), c in fmpq_mpoly(text, ctx).to_dict().items():
        while len(out) <= b:
            out.append(ZERO)
        n, d = fmpz_poly([int(c.numerator)]), fmpz_poly([int(c.denominator)])
        value = CF(n, d=d) if a % 3 == 0 else CF(v=n, d=d) if a % 3 == 1 else CF(-n, -n, d)
        out[b] = out[b]+value
    return trim(out)


def evaluate_modp(p, omega, tau, prime):
    value = 0
    for c in reversed(p):
        d = int(c.d[0]) % prime
        assert d
        value = (value*tau+(int(c.u[0])+omega*int(c.v[0]))*pow(d, -1, prime)) % prime
    return value


def regular_at(c, factor):
    """Cancel the irreducible factor and test for absence of a pole.

The caller proves factor irreducible. All returned divisions are exact over
Q(omega); thus this tests the actual relative factor, not its rational norm.
"""
    n = numerator(c)
    d = from_rational_polynomial(c.d)
    order = 0
    while len(d) >= len(factor):
        qd, rd = divide(d, factor)
        if rd:
            break
        qn, rn = divide(n, factor)
        if rn:
            return False, order
        assert multiply(qd, factor) == d
        assert multiply(qn, factor) == n
        n, d = qn, qd
        order += 1
    _, residue = divide(d, factor)
    assert residue
    return True, order
