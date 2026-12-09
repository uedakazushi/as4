#!/usr/bin/env python3
"""Exclude roots of unity of every order on the general qplus diagonal s=r."""
import hashlib
import resource
import signal

from flint import fmpq, fmpz, nmod_mpoly_ctx, nmod_poly
from first_I_reflected_regular_points import archive
from verify_first_I_qplus_gdim269_sr_projection import BASE, PINS, ROOT, SETS, determinant


def prime_image(source, p, k):
    assert fmpz(p).is_prime() and (k*k + 2*k - 1) % p == 0
    ctx = nmod_mpoly_ctx.get(('n', 'r', 'ell'), p)
    n, r, ell = ctx.gens()

    def entry(source_entry):
        assert source_entry['den'] == [[[0, 0, 0, 0, 0], '1']] and not source_entry['imag']
        terms = {}
        for (i, u, v, j, h), value in source_entry['real']:
            q = fmpq(value)
            c = int(q.numerator)*pow(int(q.denominator), -1, p)
            key = i, u+v, j
            terms[key] = (terms.get(key, 0) + c*pow(k, h, p)) % p
        return ctx.from_dict(terms)

    def as_univariate(value):
        terms = value.to_dict()
        assert all(i == j == 0 for i, _, j in terms)
        return nmod_poly([int(terms.get((0, h, 0), 0)) for h in range(value.degrees()[1]+1)], p)

    def remove_units(value, units):
        assert value
        for unit in units:
            while not value % unit:
                value //= unit
        return value

    matrix = [[entry(g) for g in row] for row in source]
    jpoly = ell**2 + (r+1)*(n-3)*ell + r*n**2 - (r*r+4*r+1)*n + 3*(r*r+r+1)
    forms = []
    for rows, exps in zip(SETS, ((24, 33, 8), (24, 32, 8), (23, 31, 8)), strict=True):
        raw = determinant([matrix[i] for i in rows], ctx)
        a, b, c = exps
        divisor = ell**4*jpoly**2*r**a*(r-1)**b*(r+1)**c
        form, remainder = divmod(raw, divisor)
        assert not remainder and raw == form*divisor
        forms.append(form)
    assert [g.degrees()[2] for g in forms] == [6, 6, 9]
    residuals = []
    for g in forms[1:]:
        projection = forms[0].resultant(g, 2)
        q, remainder = divmod(projection, (n*r-r*r-r-1)**5)
        assert not remainder
        residuals.append(remove_units(q, (r, r-1, r+1)))
    f, g = residuals
    assert (f.degrees()[0], g.degrees()[0]) == (31, 53)
    lc = ctx.from_dict({(0,j,l):c for (i,j,l),c in f.to_dict().items() if i == 31})
    # The formal n degrees over K are bounded by 31 and 61.  Homogenization
    # at degree 61 adds the eighth power of the first leading coefficient.
    flat = as_univariate(f.resultant(g, 0)) * as_univariate(lc)**8
    x = nmod_poly([0, 1], p)
    residual = remove_units(flat, (x, x-1, x+1))
    common = residual.gcd(residual.reverse(degree=residual.degree()))
    assert common.degree() == 0
    return flat.degree(), residual.degree()


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest() == PINS[BASE]
    packet = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    for p, k in ((65521,361),(65537,4079)):
        degree, residual = prime_image(packet['actual_original_physical_closed_Q'], p, k)
        print(f'PASS s=r reciprocal gcd degree 0 at p={p}, k={k}, formal n-resultant degrees {degree} / {residual}', flush=True)


if __name__ == '__main__':
    main()
