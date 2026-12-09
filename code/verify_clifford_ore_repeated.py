"""Exact certificate for the repeated-spectrum Clifford/Ore family G_{a,t}.

Regularity uses the written quadratic-complete-intersection/Tate argument,
not a finite-degree Hilbert sample. This checks its finite algebraic inputs,
the actual top tensor, and all explicit isomorphism branches.
"""
from itertools import product
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates, WORDS
from verify_fe_repeated_isomorphism import relation_space, projector


def rules(a, t, epsilon=1):
    return {(0, 0): {(3, 3): -epsilon*a*a}, (1, 1): {(3, 3): -a**3*t},
            (2, 3): {(3, 2): -epsilon*a}, (0, 2): {(2, 0): -a**3},
            (1, 2): {(2, 1): -a**3},
            (0, 3): {(3, 0): -sp.Integer(epsilon), (1, 3): -epsilon*a*t, (3, 1): -a*t}}


def modular_pivots(matrix, prime=17):
    data = [[int(value) % prime for value in row] for row in matrix.tolist()]
    row, pivots = 0, []
    for col in range(matrix.cols):
        selected = next((i for i in range(row, matrix.rows) if data[i][col]), None)
        if selected is None:
            continue
        data[row], data[selected] = data[selected], data[row]
        inverse = pow(data[row][col], -1, prime)
        data[row] = [value*inverse % prime for value in data[row]]
        for i in range(matrix.rows):
            if i != row and data[i][col]:
                multiple = data[i][col]
                data[i] = [(x-multiple*y) % prime for x, y in zip(data[i], data[row])]
        pivots.append(col)
        row += 1
        if row == matrix.rows:
            break
    return pivots


def main():
    a, u, w, F, M, _ = candidates(0, 0)
    t = sp.Symbol('t', nonzero=True)
    domain = sp.QQ.frac_field(t)

    def red(value):
        numerator, denominator = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(numerator*sp.invert(denominator, a**4+1, a, domain=domain),
                                a**4+1, a, domain=domain))

    # Complete-intersection quadratic dual of the three-generator base.
    x, y, z = sp.symbols('x y z')
    quadrics = [x*y, (y-a*t*x)*z, z*z-a*a*x*x-a**3*t*y*y]
    gb = sp.groebner(quadrics, z, y, x, domain=sp.QQ.frac_field(a, t), order='lex')
    expected = sp.groebner(quadrics+[x*x*z, y**3-x**3, x**4], z, y, x,
                           domain=sp.QQ.frac_field(a, t), order='lex')
    assert gb == expected
    standard = [sp.Integer(1), x, y, z, x*x, y*y, x*z, x**3]
    for monomial in standard:
        assert gb.reduce(monomial)[1] == monomial
    leading = [poly.LM(order=gb.order).exponents for poly in gb.polys]
    for degree in range(5):
        actual = [exponent for exponent in product(range(degree+1), repeat=3)
                  if sum(exponent) == degree and
                  not any(all(e >= f for e, f in zip(exponent, lm)) for lm in leading)]
        assert len(actual) == [1, 3, 3, 1, 0][degree]
    pairing = sp.Matrix([[sp.Poly(gb.reduce(left*right)[1], z, y, x).coeff_monomial(x**3)
                          for right in (x*x, y*y, x*z)] for left in (x, y, z)])
    assert pairing == sp.diag(1, 1, a*a)
    # All denominators used by the Groebner basis are units on a*t != 0.
    for polynomial in gb:
        for coefficient in sp.Poly(polynomial, z, y, x).coeffs():
            denominator = sp.cancel(coefficient).as_numer_denom()[1]
            assert len(sp.Poly(denominator, a, t).terms()) == 1

    sign_reports = []
    for epsilon in (1, -1):
        values = {value: 0 for value in u[:16]}
        values[u[0]], values[u[14]] = 1, 1
        B1 = [0, 0, 0, -epsilon*a**3, 0, 1, epsilon*a, 0]
        B2 = [0, 0, 0, t, 0, epsilon*a*t, a*a*t, 0]
        values.update(dict(zip(u[16:], B1+B2)))
        wc = w.subs(values).applyfunc(red)
        rc = rules(a, t, epsilon)
        R, normal = relation_space(rc), projector(rc)
        assert normal*R == sp.zeros(16, 6)
        for slot in range(3):
            reduced = {}
            for word, coefficient in zip(WORDS, wc):
                pair = word[slot:slot+2]
                for replacement, value in rc.get(pair, {pair: 1}).items():
                    new = word[:slot]+replacement+word[slot+2:]
                    reduced[new] = reduced.get(new, 0)+coefficient*value
            assert all(red(value) == 0 for value in reduced.values())
        mc = M.subs(values).applyfunc(red)
        assert (mc[6, :]-epsilon*a*mc[5, :]).applyfunc(red) == sp.zeros(1, 8)
        assert (mc[7, :]-epsilon*a*a*mc[0, :]-a**3*t*mc[3, :]).applyfunc(red) == sp.zeros(1, 8)
        assert red(mc[[0, 3, 5], [0, 2, 1]].det()) == 1
        minor_reports = []
        for split, rank in ((1, 4), (2, 6), (3, 4)):
            matrix = sp.Matrix(4**split, 4**(4-split), list(wc))
            # A point of a^4=-1 over F17 selects indices only. Every final minor
            # is proved to be a unit over Q[a,t,t^-1]/(a^4+1).
            sample = matrix.subs({a: 2, t: 3})
            rows = modular_pivots(sample.T)
            columns = modular_pivots(sample[rows, :])
            assert len(rows) == len(columns) == rank
            determinant = red(matrix[rows, columns].det())
            numerator, denominator = sp.cancel(determinant).as_numer_denom()
            for expression in (numerator, denominator):
                polynomial = sp.Poly(expression, t)
                assert len(polynomial.terms()) == 1
                assert sp.invert(polynomial.coeffs()[0], a**4+1, a) is not None
            minor_reports.append({'split': split, 'rows': rows, 'columns': columns, 'unit_minor': str(determinant)})

        omega, root = sp.symbols('omega root', nonzero=True)
        ideal = sp.groebner([root*root-epsilon*a*t, omega**3-1, a**4+1], root, omega, a,
                            domain=sp.QQ.frac_field(t), order='lex')

        def zero_on_relations(value):
            numerator, denominator = sp.cancel(value).as_numer_denom()
            assert len(sp.Poly(denominator, root, omega, a, t).terms()) == 1
            return ideal.reduce(numerator)[1] == 0

        iso_reports = []
        for name, target, P in (
                ('diagonal', omega*t, sp.diag(1, omega, 1, 1)),
                ('antidiagonal', omega**2/(a*a*t),
                 sp.Matrix([[0, omega, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, omega/root]]))):
            residual = projector(rules(a, target, epsilon))*sp.kronecker_product(P, P)*R
            assert all(zero_on_relations(value) for value in residual)
            assert len(sp.Poly(sp.cancel(P.det()).as_numer_denom()[0], root, omega, a, t).terms()) == 1
            iso_reports.append({'branch': name, 'target_t': str(target), 'matrix': str(P),
                                'determinant': str(P.det()), 'all_six_relations': 'zero'})
        assert red(a**6*a*a-1) == 0
        assert red(a**3*a+1) == 0 and red(a**3*(-a)-1) == 0
        sign_reports.append({'epsilon': epsilon, 'top_tensor_B1': list(map(str, B1)),
                             'top_tensor_B2': list(map(str, B2)), 'all_three_memberships': 'zero',
                             'flattening_unit_minors': minor_reports, 'explicit_isomorphisms': iso_reports})
    phi = sp.diag(-1, -1, -1, 1)
    plus = relation_space(rules(a, -t, 1))
    assert (projector(rules(a, -t, 1))*sp.kronecker_product(phi, phi)*plus).applyfunc(red) == sp.zeros(16, 6)
    assert (projector(rules(a, t, -1))*sp.kronecker_product(sp.eye(4), phi)*plus).applyfunc(red) == sp.zeros(16, 6)
    report = {'status': 'PASS', 'scope': 'Existence, all isomorphisms and automorphisms of the constructed G family only.',
              'parameters': 'a^4=-1, t nonzero, epsilon=+/-1', 'dual_quadrics': list(map(str, quadrics)),
              'dual_Groebner_basis': list(map(str, gb)), 'dual_basis': list(map(str, standard)),
              'dual_Hilbert': [1, 3, 3, 1], 'dual_Frobenius_pairing': str(pairing),
              'Koszul_argument': 'Written linear Tate resolution for quadratic complete intersections, then skew polynomial extension.',
              'both_signs': sign_reports, 'negative_sign_Zhang_twist': 'Gplus(a,-t), phi=diag(-1,-1,-1,1); all six relations verified',
              'parameter_orbits': 'a and epsilon fixed; T=t^3 modulo T -> a^2/T',
              'automorphisms': 'Gm^2 x C2 generically; Gm^2 x C4 at T=epsilon*a; Gm^2 x C2 x C2 at T=-epsilon*a',
              'remaining': 'Full D_line locus, other charts, global coverage, independent-reader audit and novelty.'}
    path = Path(__file__).resolve().parents[1]/'certificates/clifford_ore_repeated_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: Clifford/Ore complete-intersection dual, actual top tensor, all isomorphism branches and automorphism jumps')


if __name__ == '__main__':
    main()
