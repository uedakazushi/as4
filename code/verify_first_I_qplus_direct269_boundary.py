"""Reconstruct the genuine normalized rows and verify exclusion on A1."""
from functools import lru_cache
import gzip
from hashlib import sha256
import json
import resource
import signal

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_qplus_direct269_ray import (
    ROOT, CERT, DIGEST, QUADRATICS, archive, primitive,
)


def remove_units(value, units):
    for unit in units:
        while value and not value % unit:
            value //= unit
    return primitive(value)


def original_equations(rows, branch):
    ring = fmpq_mpoly_ctx.get(("s", "r", "v", "m", "k"))
    s,r,v,m,k = ring.gens()
    one = ring.constant(1)
    zero = ring.constant(0)
    field_equation = k*k+2*k-1
    t = r**branch
    d = s-t
    S = s+1
    beta = S*(v+1)
    x_numerator, x_denominator = 2*r*(s*s-1)-beta*d, 2*d
    n_numerator = r*r+r+1+r*m
    ell_denominator = 2*(t-1)*v*(s-1)
    ell_numerator = m*((r-1)*d*(v-1)-2*(s-r)*(t-1)*v)
    units = [s,s-1,s+1,r,r-1,v,v+1,v-1,d]
    if branch == 2:
        units.append(r+1)

    def fraction(numerator, denominator):
        numerator = numerator % field_equation
        assert denominator and denominator.degrees()[-1] == 0
        common = numerator.gcd(denominator)
        return numerator//common, denominator//common

    def add(left, right):
        n,d = left
        a,b = right
        return fraction(n*b+a*d,d*b)

    def times(left, right):
        return fraction(left[0]*right[0],left[1]*right[1])

    @lru_cache(None)
    def parent_monomial(i,j,h,l,n_degree,ell_degree):
        return (n_numerator**i*s**j*r**(h+n_degree-i)
                *ell_numerator**l*ell_denominator**(ell_degree-l))

    def substitute(terms):
        n_degree = max([0]+[exponents[0] for exponents,c in terms])
        ell_degree = max([0]+[exponents[3] for exponents,c in terms])
        value = zero
        for (i,j,h,l,e),scalar in terms:
            value += fmpq(scalar)*k**e*parent_monomial(i,j,h,l,n_degree,ell_degree)
        return fraction(value,r**n_degree*ell_denominator**ell_degree)

    polynomials = []
    for row_index in (0,*QUADRATICS):
        parts = [(zero,one),(zero,one)]
        for (i,j,tb),encoded in rows[row_index]:
            assert not encoded["imag"]
            assert all(not g[0] and not g[3] for g,c in encoded["den"])
            n,dn = substitute(encoded["real"])
            h,dh = substitute(encoded["den"])
            coefficient = fraction(n*dh,dn*h)
            term = times(coefficient,(x_numerator**i*beta**tb,x_denominator**i))
            parts[j] = add(parts[j],term)
        if row_index == 0:
            assert parts[1][0] == parts[1][1]
            y = -parts[0][0],parts[0][1]
        else:
            numerator,denominator = add(parts[0],times(y,parts[1]))
            assert remove_units(denominator,units).is_constant()
            quotient,remainder = divmod(numerator,m)
            assert numerator and not remainder
            poly = remove_units(quotient,units)
            assert poly.degrees()[3] <= 1
            polynomials.append(poly)
    return polynomials


def invariant_equations(polynomials, branch, target_ring):
    # x is the anti-invariant Cayley coordinate. Here m represents m_hat.
    ring = polynomials[0].context()
    x,a,v,m,k = ring.gens()
    units = [x,1+x,1-x,a+x,a-x,v-1,v+1,v,m]
    units.extend([a-1] if branch==1 else [a,a*a-2*a+x*x])
    equations = []
    for poly in polynomials:
        ds,dr,dv,dm,dk = map(int,poly.degrees())
        s_terms = [(1+x)**i*(1-x)**(ds-i) for i in range(ds+1)]
        r_terms = [(a+x)**i*(a-x)**(dr-i) for i in range(dr+1)]
        m_terms = [(4*x*x*m)**i*(a*a-x*x)**(dm-i) for i in range(dm+1)]
        value = ring.constant(0)
        for (i,j,l,h,e),scalar in poly.to_dict().items():
            value += scalar*s_terms[i]*r_terms[j]*v**l*m_terms[h]*k**e
        value = remove_units(value,units)
        even = ring.from_dict({g:c for g,c in value.to_dict().items() if not g[0]%2})
        for part in (even,value-even):
            part = remove_units(part,units)
            assert part and all(not g[0]%2 for g in part.to_dict())
            equations.append(target_ring.from_dict(
                {(g[0]//2,)+g[1:]:c for g,c in part.to_dict().items()}))
    return equations


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
    assert sha256((ROOT/CERT).read_bytes()).hexdigest() == DIGEST
    packet = archive(CERT)["fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference"]
    rows = packet["actual_h_one_all15_original_quadratics"]
    ring = fmpq_mpoly_ctx.get(("t","a","v","m","k"))
    theta,a,v,m,k = ring.gens()
    equations = invariant_equations(original_equations(rows,1),1,ring)
    with gzip.open(ROOT/"certificates/first_I_qplus_direct269_boundary_one.json.gz","rt") as handle:
        certificate = json.load(handle)
    target = theta*(1-theta)*(a*a-theta)*(v+1)*m*(a-1)
    assert fmpq_mpoly(certificate["target"],ring) == target
    weights = [fmpq_mpoly(value,ring) for value in certificate["weights"]]
    assert len(equations) == len(weights) == 12
    products = [weight*equation for weight,equation in zip(weights,equations)]
    error = sum(products)-target
    field_equation = k*k+2*k-1
    assert not error % field_equation
    assert sum(map(len,weights)) == 1236
    assert max(sum(g[:4]) for z in products for g in z.to_dict()) <= 13
    assert max(max(abs(int(c.p)).bit_length(),int(c.q).bit_length())
               for z in products for c in z.coeffs()) <= 40000
    print("PASS first invariant zero-jet divisor is empty, 1236 exact weight terms of degree at most 13.")


if __name__ == "__main__":
    main()
