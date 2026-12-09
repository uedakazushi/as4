#!/usr/bin/env python3
"""Independent cross-products and full-gcd controls for exact CF arithmetic."""
from flint import fmpz_poly
from first_I_cyclotomic_field import CF, ONE


def verify():
    p, x = fmpz_poly, fmpz_poly([0, 1])
    cases = [CF(), CF(p([1])), CF(2*x, 4*x, p([6])),
             CF(3*x*(x-2), 6*x*(x-2), p([9])), CF(x*x+1, x-1, p([-12])),
             CF(x+3, 2*x-5, 6*(x-1)), CF(3*x, 6*x, 9*(x-1)),
             CF(2*x*(x-4), p([]), 4*x), CF(p([3]), p([9]), p([12]))]
    count = 0
    for a in cases:
        for b in cases:
            data = [(a+b, a.u*b.d+b.u*a.d, a.v*b.d+b.v*a.d, a.d*b.d),
                    (a*b, a.u*b.u-a.v*b.v, a.u*b.v+a.v*b.u-a.v*b.v, a.d*b.d)]
            for z, u, v, d in data:
                assert z.u*d == u*z.d and z.v*d == v*z.d
                # This uses the original polynomial gcd, not the shortcut.
                assert z.u.gcd(z.v).gcd(z.d) == 1
                count += 1
            if a:
                assert a*a.inverse() == ONE
                count += 1
    print('PASS independent CF cross-product and original full-gcd canonical controls', count)

if __name__ == '__main__':
    verify()
