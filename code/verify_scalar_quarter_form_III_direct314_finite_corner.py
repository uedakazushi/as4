"""Exclude the simultaneous transverse corner t=lambda, p=1 at every pair of ratios."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_scalar_quarter_form_III_transverse_open_and_axes import sources
from verify_scalar_quarter_form_III_transverse_parents import pfaffian


def check():
    L, t, p, k, j, v, C, rb, rc, _ = sources()
    R = rb.subs(t, L).col_join(rc.subs(p, 1))
    q, z = v[3], v[11]
    common = sp.Matrix([L*q, 0, 0, q, 0, -z, -L*z, -L*z, -L**2*q-z, L**3*q/2, 0, z])
    assert (R*common).applyfunc(sp.expand).is_zero_matrix
    base = tuple(range(6))
    pencil = C.subs(dict(zip(v, common)), simultaneous=True)
    assert pfaffian(pencil)(base) == 0
    cols = [0, 1, 2, 3, 4, 5, 6, 7, 8, 10]
    cases = [
        (k, j, (1, 2, 3, 4, 7, 8, 11, 12, 13, 14), L**5*(L-1)*(j-1)**2*(j+1)*(k-1)**2*(k+1)**2),
        (1, j, (1, 2, 7, 8, 11, 12, 13, 14, 17, 18), -4*L**4*j*(L-1)*(j-1)**2*(j+1)),
        (-1, j, (1, 3, 4, 7, 8, 9, 12, 13, 14, 17), 8*L**5*(L-1)*(j-1)**2*(j+1)),
        (1, 0, (1, 2, 7, 8, 11, 12, 13, 14, 17, 20), -4*L**5*(L-1)**2),
        (1, -1, (1, 2, 7, 8, 11, 12, 13, 14, 18, 19), 16*L**5*(L-1)),
        (-1, -1, (1, 3, 4, 7, 8, 9, 12, 13, 14, 18), 32*L**4*(L-1)),
    ]
    for kk, jj, rows, target in cases:
        H = DomainMatrix.from_Matrix(R[rows, cols].subs({k: kk, j: jj}))
        assert sp.expand(H.domain.to_sympy(H.det())-target) == 0

    R11 = R.subs({k: 1, j: 1})
    rows = [1, 2, 7, 8, 11, 12, 13, 18, 20]
    H = DomainMatrix.from_Matrix(R11[rows, range(9)])
    assert sp.expand(H.domain.to_sympy(H.det())+8*L**4) == 0
    a, b, c = v[9:12]
    N = L**2*b-2*L*b+2*a
    phase = sp.Matrix([(N+L*b)/L**2, -L*b, -b, N/L**3, -L*b/2, (2-L)*b-c,
                       L*(b-c), -L*((L-2)*b+c), -(N+L*c)/L, a, b, c])
    assert (R11*phase).applyfunc(sp.cancel).is_zero_matrix
    pencil = C.subs(dict(zip(v, phase)), simultaneous=True).applyfunc(sp.factor)
    pf = pfaffian(pencil)
    P = pf(base)
    assert sp.cancel(P-b**2*(L-1)**3*(N+L*c)/L**2) == 0
    assert sp.cancel(2*pf((*base, 6, 11))+b*P) == 0
    print("PASS third form: the entire transverse t=lambda, p=1 corner is empty")


if __name__ == "__main__":
    check()
