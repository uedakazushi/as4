"""Exact coverage certificate for the D projection plane at a^4=-1.

This completes D_full/D_line using the finite-dual cycle obstruction and
the separately verified G families. Other projection types remain open.
"""
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import rules
from verify_fe_repeated_isomorphism import relation_space, projector


def main():
    a, u, w, F, M, _ = candidates(0, 0)
    r, s = sp.symbols('r:8'), sp.symbols('s:8')
    kappa, t = sp.symbols('kappa t', nonzero=True)
    rr, ss = sp.symbols('rr ss')
    domain = sp.QQ_I.frac_field(kappa, t, rr, ss, *r, *s)

    def red(value):
        n, d = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d, a*a-sp.I, a, domain=domain),
                                a*a-sp.I, a, domain=domain))

    values = {value: 0 for value in u[:16]}
    values[u[0]], values[u[14]] = 1, 1
    values.update(dict(zip(u[16:], r+s)))
    mc = M.subs(values)
    top, cols, other = mc[[0, 3], :], [0, 2], [1, 3, 4, 5, 6, 7]
    residual = mc[4:, other]-mc[4:, cols]*top[:, cols].inv()*top[:, other]
    actual = sp.Matrix(4, 6, lambda i, j: red(residual[i, j]/a**(2 if other[j] < 4 else 3)))
    L = sp.Matrix([[r[4], s[4], (1-sp.I)*r[0], (1-sp.I)*s[0], r[1], s[1]],
                   [r[5], s[5], r[2]-sp.I*r[1], s[2]-sp.I*s[1], r[3], s[3]],
                   [r[6], s[6], r[4]-sp.I*r[2], s[4]-sp.I*s[2], r[5], s[5]],
                   [r[7], s[7], r[6]-sp.I*r[3], s[6]-sp.I*s[3], r[7], s[7]]])
    assert (actual-L).applyfunc(sp.expand) == sp.zeros(4, 6)
    linear_map = sp.Matrix(list(L)).jacobian(r+s)
    assert linear_map.rank() == 16
    q, z = sp.symbols('q:4'), sp.symbols('z:6')
    q0, q1, q2, q3 = q
    D = sp.Matrix([[-q0, sp.I*q1+q2, -q0], [-q1, 0, q2],
                   [-q2, q3, sp.I*q1], [-q3, 0, q3]])
    equations = list(D*sp.Matrix([z[0], z[2], z[4]]))+list(D*sp.Matrix([z[1], z[3], z[5]]))
    constraints = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in equations])
    assert constraints.rank() == 8 and constraints*linear_map == sp.zeros(8, 16)
    determinant = sp.factor(D[:3, :].subs(q3, 0).det())
    assert sp.expand(determinant+(q2+sp.I*q1)*(q2*q2-sp.I*q1*q1)) == 0
    shear = sp.Matrix([[1, -q0/(q1+q2)], [0, 1]])
    Q = sp.Matrix([[q0, q1], [q2, 0]])
    assert (shear*Q*shear.T-sp.Matrix([[0, q1], [q2, 0]])).applyfunc(sp.factor) == sp.zeros(2)

    # The third root has a genuine two-cycle for every nonzero pair (rr,ss).
    bad = {value: 0 for value in r+s}
    bad[r[2]], bad[s[2]] = rr, ss
    target = sp.Matrix([0, 1, -sp.I, 0])*sp.Matrix([[0, 0, rr, ss, 0, 0]])
    assert L.subs(bad) == target
    odd_SH = sp.Matrix([[0, 0, 0, 0, rr, ss, 0, 0]])
    odd_HS = sp.Matrix([[rr, 0, ss, 0, 0, 0, 0, 0]])
    assert (mc[5, :].subs(bad)-sp.I*a*odd_SH).applyfunc(red) == sp.zeros(1, 8)
    assert (mc[6, :].subs(bad)-sp.I*odd_HS).applyfunc(red) == sp.zeros(1, 8)
    assert D.subs({q0: 0, q1: 1, q2: -sp.I, q3: 0}).nullspace() == [sp.Matrix([0, 1, 0])]

    branches = []
    for epsilon in (1, -1):
        v = sp.Matrix([1, 0, epsilon/a])
        assert (D.subs({q0: 0, q1: 1, q2: epsilon*a, q3: 0})*v).applyfunc(red) == sp.zeros(4, 1)
        B1 = [0, 0, 0, -epsilon*a**3*kappa, 0, kappa, epsilon*a*kappa, 0]
        B2 = [0, 0, 0, kappa*t, 0, epsilon*a*kappa*t, a*a*kappa*t, 0]
        replacement = dict(zip(r+s, B1+B2))
        factorization = sp.Matrix([0, 1, epsilon*a, 0])*sp.Matrix([[kappa, epsilon*a*kappa*t, 0, 0, epsilon*kappa/a, kappa*t]])
        assert (L.subs(replacement)-factorization).applyfunc(red) == sp.zeros(4, 6)
        rc = rules(a, t, epsilon)
        rc[(0, 0)] = {(3, 3): -epsilon*a*a*kappa}
        rc[(1, 1)] = {(3, 3): -a**3*kappa*t}
        wc = w.subs(values).subs(replacement).applyfunc(red)
        assert (projector(rc)*sp.Matrix(16, 16, list(wc))).applyfunc(red) == sp.zeros(16)
        branches.append({'epsilon': epsilon, 'B1': list(map(str, B1)), 'B2': list(map(str, B2)),
                         'all_six_relations': 'column space containment; both dimensions six',
                         'normalization': 'Z -> kappa^(-1/2) Z; a,t unchanged'})
    assert mc[:, 0].subs({value: 0 for value in r}) == -a**3*sp.eye(8)[:, 0]
    assert mc[:, 2].subs({value: 0 for value in s}) == -a**3*sp.eye(8)[:, 3]
    report = {'status': 'PASS', 'scope': 'All AS4 targets with a D-type rank-two projection at a^4=-1.',
              'residual': str(L), 'D_Q': str(D), 'q3_zero_determinant': str(determinant),
              'linear_image_rank': 16, 'linear_constraints_rank': 8,
              'cycle_branch': 'Q=(0,1,-a^2,0) gives S H and H S for H=rr X+ss Y !=0',
              'regular_branches': branches, 'zero_boundary': 'B1=0 forces X^2; B2=0 forces Y^2',
              'classes_as_sets': 'eight affine lines; J=t^3+a^2/t^3, labeled by a^4=-1 and epsilon=+/-1',
              'remaining': 'Other projection planes, rank (3,3), global coverage and independent-reader audit.'}
    path = Path(__file__).resolve().parents[1]/'certificates/diagonal_projection22_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: D projection complete coverage, square and cycle boundaries, and both regular G branches')


if __name__ == '__main__':
    main()
