"""Exclude all finite second parents when the first parent has coordinate zero."""
from functools import cache

import sympy as sp

from verify_scalar_quarter_form_III_transverse_open_and_axes import sources
from verify_scalar_quarter_form_III_transverse_parents import pfaffian


def check():
    L, t, p, k, j, v, C, rb, rc, _ = sources()
    R = rb.subs(t, 0).col_join(rc)
    v1, v2, v4, v5, v6, v7, w, v9, u = [v[i] for i in (1, 2, 4, 5, 6, 7, 8, 9, 10)]
    g = sp.Symbol("g")

    def equal(left, right=0):
        assert sp.cancel(left-right) == 0

    # These polynomial rows vanish even at either exceptional ratio.
    b = (R[2, :]/(k+1)).applyfunc(sp.cancel)
    c = (R[17, :]/(j+1)).applyfunc(sp.cancel)
    assert (2*R[9, :] + (k-1)*b).applyfunc(sp.expand).is_zero_matrix
    assert (2*R[21, :] - (j-1)*c).applyfunc(sp.expand).is_zero_matrix
    radicals = b.col_join(c)
    pivot = radicals[:, [1, 7]]
    equal(pivot.det(), p/4)
    values = {v[3]: 1, v[11]: p*g}
    vector = sp.Matrix([0 if i in (1, 7) else values.get(q, q) for i, q in enumerate(v)])
    values[v1], values[v7] = (-pivot.inv()*radicals*vector).applyfunc(sp.factor)
    rows = [sp.factor(q.subs(values, simultaneous=True)) for q in R*sp.Matrix(v)]
    equal(rows[4], (k-1)*u)
    equal(2*rows[7]-rows[4], -4*v4+2*w+2*g)
    equal(rows[1]+2*rows[8], 2*v5-2*u-4*v4+2*g)
    values.update({v4: (w+g)/2, v5: u+w})
    equal((2*rows[8]-rows[4]).subs(values, simultaneous=True), 4*L-2*v2-2*w-2*g)
    values[v2] = 2*L-w-g
    d = L**2-L*(w+g)+L*u
    equal((rows[3]-2*rows[11]).subs(values, simultaneous=True), 2*(d-2*v9+(k+2)*(p-1)*g))
    values[v9] = (d+(k+2)*(p-1)*g)/2
    n = L**2*p+L*g*(p-2)+g*k*p*(p-1)
    equal((rows[13]-2*rows[20]).subs(values, simultaneous=True), 2*(v6-n))
    values[v6] = n
    h = [sp.factor(q.subs(values, simultaneous=True)) for q in rows]
    z = w+g-L
    equal(h[14]-2*h[22], 2*g*(k-1)*(p-1))
    equal(h[12]+2*h[18], 2*(L*j*(p-1)+(p+1)*z-u))
    equal(h[12]-2*h[18], 2*(u-(p-1)*(L+j*z)))
    equal(h[14]+2*h[22], 2*(p*(j-1)*u-(k+1)*j*g*(p-1)))
    equal(h[13]-L*(h[14]+2*h[22])/2-L*j*(h[14]-2*h[22])/2, 2*p*(L*z-g*(p-1)))

    # Back-substitute the two radical pivots before checking the original pencil.
    for a in (v1, v7):
        values[a] = sp.factor(values[a].subs(values, simultaneous=True))
    physical = sp.Matrix([values.get(q, q) for q in v])
    res = physical.subs({p: 1, w: L-g, u: 0}, simultaneous=True)
    K1 = C.subs(dict(zip(v, res)), simultaneous=True).applyfunc(sp.factor)
    equal(pfaffian(K1)(tuple(range(6))))

    # On p != 1 the reduced equations imply k=1, D*j*(j-1) != 0.
    D = p+1-j*(p-1)
    T = (p-1)*j**2-p-1
    lam = p*T/(2*j)
    scale = lam**2*(1-j)/D
    zz = scale*(p-1)/lam
    phase = {L: lam, k: 1, g: scale, w: lam+zz-scale, u: (p-1)*(lam+j*zz)}
    vals = [sp.factor(q.subs(phase, simultaneous=True)) for q in physical]
    field = sp.QQ.frac_field(j, p, v[0])
    fvals = [field.from_sympy(q) for q in vals]
    entries = {}
    for a in range(12):
        for bidx in range(a+1, 12):
            entry = C[a, bidx].expand()
            entries[a, bidx] = sum((field.from_sympy(entry.coeff(q).subs(L, lam))*vval
                                     for q, vval in zip(v, fvals)), field.zero)

    @cache
    def pf(ii):
        if not ii:
            return field.one
        return sum(((-1)**(q-1)*entries[ii[0], ii[q]]*pf(ii[1:q]+ii[q+1:])
                    for q in range(1, len(ii))), field.zero)

    start = tuple(range(6))
    # All denominators in this identity are physical units, including at j=-1.
    assert pf(start) == (field.from_sympy(4/(j-1))*pf((*start, 6, 9))
                         - field.from_sympy(8*j**2*(j+1)*D/(p**2*(j-1)**2*T**2))*pf((*start, 7, 9)))
    print("PASS third form: t_b=0 excludes every finite p_c; the infinite parent gives precisely A_rho")


if __name__ == "__main__":
    check()
