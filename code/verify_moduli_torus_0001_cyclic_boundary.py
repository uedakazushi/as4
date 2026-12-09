"""Equivariant specializations of the P3–P8 cyclic Ore boundary."""
import sympy as sp


x, y, z, b, h = sp.symbols('x y z b h', nonzero=True)
step = 1/h-h
coords = (x, y, z)


def acts(form, images):
    return form.subs(dict(zip(coords, images)), simultaneous=True)


def zero(poly):
    assert sp.cancel(poly) == 0


def tangent_conic():
    form = x*z+y**2
    images = (h**-2*x-2*b/h*y-b**2*z, y+b*h*z, h**2*z)
    invariant = z+step*y/b
    zero(acts(form, images)-form)
    zero(acts(invariant, images)-invariant)
    zero(sp.Matrix(images).jacobian(coords).det()-1)
    big_x, big_y = z, b*b*z+2*b*step*y-step**2*x
    zero(big_x*big_y-b*b*invariant**2+step**2*form)
    zero(sp.Matrix([big_x, invariant, big_y]).jacobian(coords).det()-step**3/b)
    assert [v.subs(h, 1) for v in images] == [x-2*b*y-b*b*z, y+b*z, z]


def two_lines():
    # Same SL2 path specializes at -1 in P7 and at +1 in P8.
    images = (b*z+x/h, y, h*z)
    tau = z+step*x/b
    zero(acts(z*tau, images)-z*tau)
    zero(sp.Matrix(images).jacobian(coords).det()-1)
    zero(sp.Matrix([z, tau, y]).jacobian(coords).det()-step/b)
    for sign in (-1, 1):
        assert [v.subs(h, sign) for v in images] == [sign*x+b*z, y, sign*z]


if __name__ == '__main__':
    tangent_conic()
    two_lines()
    print('PASS: the cusp-adjacent and binary shears smooth equivariantly to split cubics.')
