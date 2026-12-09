"""Exceptional specialization and infinity chart on the primitive-eighth double planes."""
from itertools import product
import sympy as sp


def cyclic_coefficients(a, A1, A2, B1, B2):
    result = {}
    for i, word in enumerate(product(range(2), repeat=3)):
        other = tuple(c+2 for c in word)
        for start, value in (((2,)+word, A1[i]), ((3,)+word, A2[i]),
                             ((0,)+other, B1[i]), ((1,)+other, B2[i])):
            current = start
            for _ in range(4):
                result[current] = value
                value *= a if current[-1] >= 2 else -a
                current = current[-1:]+current[:-1]
    return result


def family(a, lam):
    return cyclic_coefficients(a, (1,0,0,-lam,0,a**2*lam,lam,0), (0,-1,a**2,0,1,0,0,1),
        (0,a**3*(1-lam),-a*(1+lam),0,a**3*(lam-1),0,0,0),
        (a*lam*(1-lam),0,0,0,0,-2*a**3,0,0))


def infinity(a):
    return cyclic_coefficients(a, (0,-1,a**2,0,1,0,0,1), (0,0,0,-1,0,a**2,1,0),
        (0,0,0,a**3,0,-a,-a**3,0), (0,0,-2*a**3,0,0,0,0,-a))


def h_point(a):
    return cyclic_coefficients(a, (0,0,1,0,0,0,0,0), (0,0,0,0,0,1,0,0),
        (-1,0,0,1,0,a**2,-1,0), (0,-a**2,1,0,a**2,0,0,a**2))


def check():
    z, t, h, lam = sp.symbols("z t h lam", nonzero=True)
    a = z**2
    root2 = a-a**3
    phi = z**8+1

    def reduce(value):
        return sp.rem(sp.expand(value), phi, z)

    assert reduce(root2**2) == 2
    diag = (1, z**4, root2*z**7, root2*z**7)
    endpoint, H = family(a, 1), h_point(-a)
    generic, boundary = family(a,t**-2), infinity(a)
    all_finite = family(a,lam)
    weights = (0,2,1,3)
    for w in product(range(4), repeat=4):
        reversed_labels = tuple(3-c for c in w)
        image = z**5*sp.prod(diag[c] for c in w)*H.get(reversed_labels, 0)
        assert reduce(root2*endpoint.get(w, 0)-image) == 0
        swapped = tuple(5-c if c >= 2 else c for c in w)
        coefficient = reduce(t**(1+w.count(3)-w.count(2))*generic.get(swapped, 0))
        assert sp.denom(coefficient) == 1 and reduce(coefficient.subs(t,0)-boundary.get(w, 0)) == 0
        wt = sum(weights[c] for c in w)
        assert not reduce(all_finite.get(w, 0)) or wt % 4 == 1
        assert not reduce(boundary.get(w, 0)) or wt % 4 == 3
    print("PASS: all 256 coefficients of the H boundary, infinity, and cyclic order-four stabilizers")


if __name__ == "__main__":
    check()
