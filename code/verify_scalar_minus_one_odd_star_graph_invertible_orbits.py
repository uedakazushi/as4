"""Coordinate action on the full cyclic tensor and normalized invertible-pairing charts."""

import sympy as sp

from verify_scalar_minus_one_odd_star_horizontal_complete import native, x, y, z, m, n, o


def cyclic_tensor(A, B, C, D, J, j, k, g):
    Q = sp.Matrix([[A, B, 0], [B, C, 0], [0, 0, 1]])
    S = sp.Matrix([[B, C, 0], [C, D, 0], [0, 0, 0]])
    a, b = sp.Dummy(), sp.Dummy()
    _, top = native(Q, S, x.row_join(y), a*Q + b*S + g*z*z.T,
                    k, j, full_tensor=True)
    alpha, beta = J * sp.Matrix([j, k])
    return top.xreplace({a:alpha, b:beta, m:J[0, 0], n:J[0, 1], o:J[1, 1]})


def coordinate_action():
    A, B, C, D, j, k, g, p, h, b = sp.symbols('A B C D j k g p h b')
    J = sp.Matrix([[m, n], [n, o]])
    M = sp.Matrix([[p, b], [0, 1]])
    P = sp.diag(M, 1, h)
    square = sp.kronecker_product(P, P)
    changed = square*cyclic_tensor(A, B, C, D, J, j, k, g)*square.T
    normalized = cyclic_tensor(
        p**2*A + 3*p*b*B + 3*b**2*C + b**3*D/p,
        p*B + 2*b*C + b**2*D/p, C+b*D/p, D/p,
        p/h*M.inv().T*J*M.inv(), h**2*(j+b*k/p), h**2*k/p, h*g/p)
    assert all(sp.cancel(entry) == 0 for entry in changed-p*h*normalized)


def rank_charts():
    A, B, C, D, g, j = sp.symbols('A B C D g j')
    eta = B*D-C**2
    delta = A*C-B**2
    H = delta+eta
    # After C-1 = delta*j, the diagonal row has no division by delta.
    gd = -1/H-j
    diag_residue = sp.cancel(C+gd*delta-eta/H)
    assert sp.expand(diag_residue-(C-1-delta*j)) == 0
    assert sp.cancel(-1/H-gd-j) == 0
    chi = A*D-B*C
    ga = -1/chi-D/eta
    v = -eta/chi
    ja = -(C+1)/eta-D*chi/eta**2
    assert sp.cancel(D+ga*eta-v) == 0
    assert sp.cancel(-C/eta-ga/v-ja) == 0
    on_boundary = {D:0, B:1}
    assert sp.cancel(ga.subs(on_boundary)-1/C) == 0
    assert sp.cancel(ja.subs(on_boundary)-(C+1)/C**2) == 0


if __name__ == '__main__':
    rank_charts()
    coordinate_action()
    print('PASS full cyclic tensor transport and reduced diagonal and antidiagonal charts')
