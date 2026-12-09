"""Check the elliptic inversion Ore component and the j=1728 order-four fibers."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


c, q = sp.symbols('c q', nonzero=True)


def elliptic_ore(parameter, action):
    relations = sp.zeros(16, 6)
    slices = [{(0, 0): 1, (2, 2): 1},
              {(1, 2): 1, (2, 1): 1},
              {(0, 2): 1, (2, 0): 1, (1, 1): 1, (2, 2): parameter}]
    for col, entries in enumerate(slices):
        for (first, second), val in entries.items():
            relations[4*first+second, col] = val
    for i, multiplier in enumerate(action):
        relations[12+i, 3+i] = 1
        relations[4*i+3, 3+i] = -multiplier
    return relations


def clifford_ore(kappa, multiplier):
    # Formula (CO) at rho=1, in the order a,b,c,d.
    base = [{(1, 1): 1, (3, 3): 1},
            {(1, 3): 1, (3, 1): 1, (2, 2): 1},
            {(2, 3): 1, (3, 2): 1}]
    relations = sp.zeros(16, 6)
    for col, entries in enumerate(base):
        for (i, j), coef in entries.items():
            relations[4*i+j, col] = coef
    for col, (j, coef) in enumerate([(1, multiplier), (3, -multiplier),
                                      (2, kappa*multiplier)], start=3):
        relations[j, col], relations[4*j, col] = 1, -coef
    return relations


if __name__ == '__main__':
    check_tangent('elliptic inversion', elliptic_ore(c, [q, -q, q]),
                  {c: 1, q: 2}, (44, 44, 14, 2, 16), field=sp.QQ)
    # The new basis (x,y,z,t) is (b,c,d,a).
    change = sp.eye(4)[:, [3, 0, 1, 2]]
    for root in (sp.I, -sp.I):
        other = sp.kronecker_product(change, change)*clifford_ore(root, -q)
        actual = elliptic_ore(0, [-q, -root*q, q])
        assert actual.row_join(other).rank() == 6
    print('PASS: both elliptic order-four Ore images agree with (CO).')
