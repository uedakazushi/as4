#!/usr/bin/env python3
"""Bound the unrestricted five-parent image by dimension two over Q."""
import math
import resource
import signal
import time
from functools import reduce

from flint import fmpq_mpoly_ctx, fmpz_mpoly_ctx

import first_I_gdim289_parent_infinity as geo
import verify_first_I_gdim280_parent_dimension as bounds
import verify_first_I_gdim280_unrestricted_parent as source

NATIVE = fmpz_mpoly_ctx.get(("z", "u", "A"))
Z, U, A = NATIVE.gens()
BASE = fmpz_mpoly_ctx.get(("x", "s", "r"))
X, S, R = BASE.gens()
SEVEN = (1, 3, 4, 5, 6, 10, 11, 12, 14)
TEN = (0, 1, 2, 3, 4, 6, 10, 13, 14)
ELEVEN = (0, 3, 4, 5, 6, 9, 10, 11, 13)
GATES = (U, A, U-1, U+1, U*U+1, U*A-1, U-A)


def primitive_determinant(matrix, indices):
    """Track every nonconstant row factor; discard only rational constants."""
    m = [matrix[i][:] for i in indices]
    ctx = m[0][0].context()
    zero, one = ctx.constant(0), ctx.constant(1)
    num, den = [], []
    for j in range(8):
        pivot = min((i for i in range(j, 9) if m[i][j]), key=lambda i: len(m[i][j]))
        m[j], m[pivot] = m[pivot], m[j]
        p = m[j][j]
        num.append(bounds.integral_factor(p))
        for i in range(j+1, 9):
            q = m[i][j]
            if not q:
                continue
            g = p.gcd(q)
            left, right = p//g, q//g
            tail = [bounds.checked(bounds.checked(left*a)-bounds.checked(right*b))
                    for a, b in zip(m[i][j+1:], m[j][j+1:])]
            tail, scale = bounds.primitive(tail)
            assert scale
            m[i] = [zero]*(j+1)+tail
            den.append(bounds.integral_factor(left))
            num.append(bounds.integral_factor(scale))
    num.append(bounds.integral_factor(m[-1][-1]))
    for p in den:
        for i, q in enumerate(num):
            if p.is_constant():
                break
            g = q.gcd(p)
            num[i], p = q//g, p//g
        assert p.is_constant()
    return reduce(lambda a, b: bounds.checked(a*b), num, one)


def integer_row(ctx, entries):
    den = math.lcm(*(int(q.denominator) for terms in entries for q in terms.values()))
    row = [ctx.from_dict({m:int((q*den).numerator) for m,q in terms.items()}) for terms in entries]
    content = math.gcd(*(abs(int(q)) for p in row for q in p.coeffs()))
    return [bounds.checked(p//content) for p in row]


def leading(rows):
    m = []
    for i, row in enumerate(rows):
        entries = []
        for j,p in enumerate(row):
            d = geo.caps()[i]-int(j in (1,3,6))
            assert all(t[0]+t[3]<=d for t in p.monoms())
            entries.append({(n,u,a):q for (n,u,a,c,k),q in p.subs({"k":3}).to_dict().items() if n+c==d})
        m.append(integer_row(NATIVE, entries))
    for g in GATES:
        for row in m:
            while any(row) and all(not q%g for q in row):
                row[:] = [q//g for q in row]
        for j in range(9):
            while any(row[j] for row in m) and all(not row[j]%g for row in m):
                for row in m:
                    row[j] //= g
    return m


def invariant_form(matrix, indices):
    p = primitive_determinant(matrix, indices)
    # Exact top of the true (LJ)^2, with only base units suppressed.
    div = ((1+A*Z)*(U+Z))**2
    p, rem = divmod(p, div)
    assert not rem
    for g in GATES:
        while not p%g:
            p //= g
    powers = [u+z-a for z,u,a in p.monoms()]
    shift = min(powers)
    assert all((e-shift)%2==0 for e in powers)
    return bounds.checked(BASE.from_dict({(z,(u+z-a-shift)//2,a):q
                                          for (z,u,a),q in p.to_dict().items()}))


def normalized(p):
    return bounds.integral_factor(p)


def projected_pair(f,g):
    nx, ny = f.degrees()[0],g.degrees()[0]
    d = ny*max(s+r for x,s,r in f.monoms()) + nx*max(s+r for x,s,r in g.monoms())
    assert d in (153,171)
    for sv in range(2,d+3):
        left,right = f.subs({"s":sv}),g.subs({"s":sv})
        assert (left.degrees()[0],right.degrees()[0])==(nx,ny)
        raw = left.resultant(right,0)
        # The scalar is computed in r only; every sampled coefficient is integral.
        assert raw and raw.degrees()[2]<=81 and len(raw)<=82
        assert all(abs(q).bit_length()<=40000 for q in raw.coeffs())
        gate = (R-1)**4*(R-sv)**6
        q, rem = divmod(raw,gate)
        assert not rem
        if sv==3:
            sample = normalized(q)
            assert raw.degrees()[2]==81
    # Interpolation of the r coefficients and jets takes place in the proof.
    return sample


def vertical_check(forms):
    for rv in (2,3):
        f,g,h = [p.subs({"r":rv}) for p in forms]
        assert [p.degrees()[0] for p in (f,g,h)]==[p.degrees()[0] for p in forms]
        a,b = f.resultant(g,0), f.resultant(h,0)
        # These are univariate projected scalars in s.
        assert max(a.degrees()[1],b.degrees()[1])<=171 and max(len(a),len(b))<=172
        assert all(abs(v).bit_length()<=40000 for q in (a,b) for v in q.coeffs())
        d = normalized(a.gcd(b))
        for gate in (S,S-1,S-rv):
            while not d%gate:
                d//=gate
        assert d.is_constant()


def boundary_lines(rows):
    ctx = fmpz_mpoly_ctx.get(("C","l"))
    c,l = ctx.gens()
    m = []
    for row in rows:
        entries = [{(ex[3],ex[2]):q*3**ex[2] for ex,q in p.subs({"n":2,"u":3,"k":3}).to_dict().items()}
                   for p in row]
        m.append(integer_row(ctx, entries))
    denominator = ((9*l+3*c+1)*(9*c*c+(9*l+1)*3*c+9*l+(9*l-1)**2))**2
    bad = (l+1)*(1605+11644*l+10622*l*l+11644*l**3+1605*l**4)
    fq = fmpq_mpoly_ctx.get(("C","l"))
    bad = fq.from_dict(bad.to_dict())
    polys = []
    for indices in (geo.J,geo.K):
        p, rem = divmod(primitive_determinant(m,indices),denominator)
        assert not rem
        polys.append(fq.from_dict(p.to_dict())%bad)
    f,g = polys
    assert [q.degrees()[0] for q in polys]==[10,11]
    top = fq.from_dict({(0,e):a for (i,e),a in f.to_dict().items() if i==10})
    assert bad.gcd(top).is_constant()
    result = f.resultant(g,0)
    assert result.degrees()[1]<=84 and bad.gcd(result).is_constant()


def main():
    start = time.monotonic()
    cap = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
    signal.alarm(120)
    rows = source.source_matrix()
    m = leading(rows)
    forms = [invariant_form(m,indices) for indices in (SEVEN,TEN,ELEVEN)]
    assert [(p.degrees(),len(p)) for p in forms]==[((9,9,9),219),((9,8,8),210),((10,9,9),218)]
    infinity = invariant_form(m,geo.J)
    coef = BASE.from_dict({(0,s,r):q for (x,s,r),q in infinity.to_dict().items() if x==geo.plane_degree(geo.J)})
    quartic = 1605*S**4+11644*S**3*R+10622*S*S*R*R+11644*S*R**3+1605*R**4
    assert normalized(coef)==normalized(S*R*(S-R)**3*(S+R)*quartic)
    samples = []
    for g in forms[1:]:
        signal.alarm(120)
        samples.append(projected_pair(forms[0],g))
    assert samples[0].gcd(samples[1]).is_constant()
    signal.alarm(120)
    vertical_check(forms)
    boundary_lines(rows)
    signal.alarm(0)
    assert time.monotonic()-start<600
    print("PASS: unrestricted actual parent and marked phase dimension at most two")


if __name__=="__main__":
    main()
