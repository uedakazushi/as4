#!/usr/bin/env python3
"""Exact intersection data for the admissible denominator exception scheme.

This verifies arithmetic inputs for the written intersection-theoretic proof;
it neither classifies AS algebras nor proves a new L2 vanishing assertion.
"""
import argparse
import hashlib
import json
from pathlib import Path
from flint import fmpz_mpoly_ctx, fmpz_mpoly, fmpz_poly, fmpq, fmpq_poly, nmod_mpoly_ctx, nmod_poly, fmpz_mod_poly_ctx

ROOT = Path(__file__).resolve().parents[1]
PARENT = 'certificates/first_I_finite_linear_exceptions.json'


def verify():
    parent = json.loads((ROOT/PARENT).read_text())
    ctx = fmpz_mpoly_ctx.get(('z', 'tau'))
    z, t = ctx.gens()
    fs = [fmpz_mpoly(parent[name], ctx) for name in ('f_plus', 'f_minus')]
    assert [list(map(int, f.degrees())) for f in fs] == [[19, 39], [19, 39]]
    def order(f):
        return min(int(sum(e)) for e in f.to_dict())
    def tangent(f):
        m = order(f)
        return ctx.from_dict({e: c for e, c in f.to_dict().items() if sum(e) == m})
    def constant_gcd(a, b):
        g = a.gcd(b)
        assert all(int(d) == 0 for d in g.degrees())
        return str(g)
    # No finite point of either infinity line is common to the two curves.
    vertical = [fmpz_poly([f.to_dict().get((19, j), 0) for j in range(40)]) for f in fs]
    horizontal = [fmpz_poly([f.to_dict().get((i, 39), 0) for i in range(20)]) for f in fs]
    assert vertical[0].gcd(vertical[1]).degree() == 0
    assert horizontal[0].gcd(horizontal[1]).degree() == 0
    # At (infinity,infinity), invert both coordinates in the bihomogeneous
    # sections of bidegree (19,39).
    infinity = [ctx.from_dict({(19-i, 39-j): c for (i, j), c in f.to_dict().items()}) for f in fs]
    assert [order(f) for f in infinity] == [10, 10]
    assert tangent(infinity[0]) == tangent(infinity[1])
    tangent_gcd = tangent(infinity[0]).gcd(tangent(infinity[1]))
    # The common tangent cone is v^4 times a squarefree sextic. Blow up
    # v=u*w and divide u^10; treat w=0 and the six nonzero roots separately.
    blown = [ctx.from_dict({(a+b-10, b): c for (a, b), c in f.to_dict().items()}) for f in infinity]
    assert [order(f) for f in blown] == [4, 4]
    blown_gcd = constant_gcd(tangent(blown[0]), tangent(blown[1]))
    zero, one, W = fmpq_poly([]), fmpq_poly([1]), fmpq_poly([0, 1])
    columns = [[fmpq_poly([f.to_dict().get((a, b), 0) for b in range(40)])
                for a in range(3)] for f in blown]
    assert columns[0][0] == columns[1][0]
    R = columns[0][0]//W**4
    R = R/R.leading_coefficient()
    assert R.degree() == 6 and R[0] != 0
    assert R.gcd(R.derivative()) == one
    der = columns[0][0].derivative() % R
    g, inverse_derivative, _ = der.xgcd(R)
    assert g == one
    w_series = [W % R, zero, zero]
    def multiply(a, b, n):
        return [sum((a[j]*b[i-j] for j in range(i+1)), zero) % R for i in range(n+1)]
    def evaluate(C, n):
        powers = [[one]+[zero]*n]
        for j in range(1, 40):
            powers.append(multiply(powers[-1], w_series[:n+1], n))
        return [sum((co*powers[j][i-a] for a in range(i+1)
                     for j, co in enumerate(C[a])), zero) % R for i in range(n+1)]
    residual = []
    for n in (1, 2):
        w_series[n] = (-evaluate(columns[0], n)[n]*inverse_derivative) % R
        assert evaluate(columns[0], n) == [zero]*(n+1)
        residual = evaluate(columns[1], n)
        if n == 1:
            assert residual == [zero, zero]
    assert residual[:2] == [zero, zero]
    assert residual[2].gcd(R) == one
    finite = {}
    for name, (a, b), expected in [('tau4', (2, 4), 13), ('tau0', (-2, 0), 1)]:
        translated = [f.compose(z+a, t+b) for f in fs]
        assert [order(f) for f in translated] == [expected, expected]
        g = constant_gcd(tangent(translated[0]), tangent(translated[1]))
        finite[name] = {'point': [a, b], 'orders': [expected, expected],
                        'tangent_gcd': g, 'intersection_length': expected**2}
    # Every excluded S21 divisor in (k,tau) descends to a divisor in (z,tau).
    tau_gcds = {}
    for a, expected in [(0, 1), (2, 0), (4, 13)]:
        ps = [fmpz_poly([sum(int(c)*a**int(j) for (i, j), c in f.to_dict().items() if i == h)
                        for h in range(20)]) for f in fs]
        g = ps[0].gcd(ps[1])
        assert g.degree() == expected
        if a == 0:
            assert g == int(g.leading_coefficient())*fmpz_poly([2, 1])
        if a == 4:
            assert g == int(g.leading_coefficient())*fmpz_poly([-2, 1])**13
        tau_gcds[str(a)] = str(g)
    z_gcds = {}
    for a, expected in [(fmpq(2), 13), (fmpq(-2), 1), (fmpq(5, 2), 0),
                        (fmpq(-5, 2), 0), (fmpq(10, 3), 0), (fmpq(26, 5), 0),
                        (fmpq(-26, 5), 0), (fmpq(65, 8), 0)]:
        ps = [fmpq_poly([sum((c*a**int(i) for (i, j), c in f.to_dict().items() if j == h), fmpq(0))
                        for h in range(40)]) for f in fs]
        g = ps[0].gcd(ps[1])
        assert g.degree() == expected
        if a == 2:
            assert g == fmpq_poly([-4, 1])**13
        if a == -2:
            assert g == fmpq_poly([0, 1])
        z_gcds[str(a)] = str(g)
    T = fmpz_poly([0, 1])
    delta = [sum((int(c)*T**int(i)*(T+2)**int(j) for (i, j), c in f.to_dict().items()), fmpz_poly([])) for f in fs]
    delta_gcd = delta[0].gcd(delta[1])
    assert delta_gcd == 4*(T+2)*(T-2)**13
    A, B = 5*T*T-24*T-36, 26*T*T+48*T+72
    assert A.gcd(B) == 1
    norm = [sum((int(c)*(-B)**int(i)*A**int(19-i)*T**int(j)
                 for (i, j), c in f.to_dict().items()), fmpz_poly([])) for f in fs]
    norm_gcd = norm[0].gcd(norm[1])
    assert norm_gcd.degree() == 0
    # Check the descended H*H_ref equation before applying its parametrization.
    kc = fmpz_mpoly_ctx.get(('k', 'tau'))
    k, tt = kc.gens()
    H, Hr = (k+5)*tt-6*k+6, (5*k+1)*tt+6*k-6
    assert H*Hr == (5*(k*k+1)+26*k)*tt**2-24*(k-1)**2*tt-36*(k-1)**2
    length_infinity = 10*10+4*4+6*2
    length_affine = 2*19*39-length_infinity
    length_admissible = length_affine-13*13-1
    assert (length_infinity, length_affine, length_admissible) == (128, 1354, 1184)
    # The integer Sylvester resultant has degree 1354 by the intersection
    # calculation. Dividing its known monic boundary factors commutes with
    # reduction. Full degree and squarefreeness mod1009 prove squarefreeness
    # of the (unexpanded) characteristic-zero admissible polynomial.
    prime = 1009
    mc = nmod_mpoly_ctx.get(('z', 'tau'), prime)
    mf = [mc.from_dict({tuple(map(int, e)): int(a) % prime for e, a in f.to_dict().items()}) for f in fs]
    mr = mf[0].resultant(mf[1], 'z')
    assert mr.degrees() == (0, 1354)
    coefficients = {int(j): int(a) for (i, j), a in mr.to_dict().items()}
    resultant = nmod_poly([coefficients.get(j, 0) for j in range(1355)], prime)
    Tm = nmod_poly([0, 1], prime)
    admissible, remainder = divmod(resultant, Tm*(Tm-4)**169)
    assert not remainder and admissible.degree() == 1184
    assert admissible.gcd(admissible.derivative()).degree() == 0
    modular = {1009: admissible}
    def at_prime(p):
        if p not in modular:
            assert all(p % d for d in range(2, int(p**0.5)+1))
            cc = nmod_mpoly_ctx.get(('z', 'tau'), p)
            aa, bb = [cc.from_dict({tuple(map(int, e)): int(a) % p for e, a in f.to_dict().items()}) for f in fs]
            rr = aa.resultant(bb, 'z')
            assert rr.degrees() == (0, 1354)
            dd = {int(j): int(a) for (i, j), a in rr.to_dict().items()}
            pp = nmod_poly([dd.get(j, 0) for j in range(1355)], p)
            xx = nmod_poly([0, 1], p)
            qq, rem = divmod(pp, xx*(xx-4)**169)
            assert not rem and qq.degree() == 1184
            modular[p] = qq
        return modular[p]
    # A rational factor must have a degree that is a subset sum of factor
    # degrees at every good prime. Three exact modular factorizations leave
    # no degree except 0 and 1184.
    possible = set(range(1185))
    sieve = []
    for p in (1009, 1019, 1021):
        q = at_prime(p)
        unit, raw_factors = q.factor()
        factors = sorted(raw_factors, key=lambda pair: (int(pair[0].degree()), tuple(map(int, pair[0].coeffs()))))
        product = nmod_poly([int(unit)], p)
        degrees = []
        for f, e in factors:
            assert fmpz_mod_poly_ctx(p)(list(map(int, f.coeffs()))).is_irreducible()
            product *= f**int(e)
            degrees += [int(f.degree())]*int(e)
        assert product == q
        sums = {0}
        for d in degrees:
            sums |= {a+d for a in list(sums)}
        possible &= sums
        sieve.append({'prime': p, 'unit': int(unit), 'degrees': degrees,
                      'factors': [{'coefficients': list(map(int, f.coeffs())), 'multiplicity': int(e)} for f, e in factors],
                      'remaining_degrees': sorted(possible)})
    assert possible == {0, 1184}
    # Simple rational residue places witness irreducibility of the kappa,
    # r and t covers. Integrality and Hensel lifting are justified in text.
    cover_witnesses = []
    for kind, p, tau0, z0, k0 in [('kappa', 1009, 43, 871, None),
                                  ('t', 1031, 560, 601, 959),
                                  ('r', 1087, 900, 867, 763),
                                  ('no_i', 1031, 569, 778, 552)]:
        q = at_prime(p)
        assert q(tau0) == 0 and q.derivative()(tau0) != 0
        slice_polys = [nmod_poly([sum(int(a)*pow(tau0, int(j), p) for (i, j), a in f.to_dict().items() if i == h) % p
                                  for h in range(20)], p) for f in fs]
        gcd_slice = slice_polys[0].gcd(slice_polys[1])
        assert gcd_slice == nmod_poly([-z0, 1], p)
        assert any(poly.degree() == 19 for poly in slice_polys)
        record = {'kind': kind, 'prime': p, 'tau': tau0, 'z': z0,
                  'tau_derivative': int(q.derivative()(tau0)),
                  'leading_z_coefficients': [int(poly[19]) for poly in slice_polys]}
        if kind == 'kappa':
            disc = (z0*z0-4) % p
            assert pow(disc, (p-1)//2, p) == p-1
            record['discriminant'] = disc
        else:
            assert (k0*k0-z0*k0+1) % p == 0 and (2*k0-z0) % p != 0
            record['kappa'] = k0
            if kind == 't':
                assert pow(tau0, (p-1)//2, p) == p-1
            elif kind == 'r':
                assert p % 3 == 1 and pow(k0, (p-1)//3, p) != 1
                record['cube_residue_power'] = pow(k0, (p-1)//3, p)
            else:
                assert p % 4 == 3
                assert 39**3 % p == k0 and 991**2 % p == tau0
                record.update(r=39, t=991)
        cover_witnesses.append(record)
    def serialize(p):
        return list(map(str, p.coeffs()))
    return {'status': 'PASS_EXACT_EXCEPTION_INTERSECTION_DATA',
            'parent': {'path': PARENT, 'sha256': hashlib.sha256((ROOT/PARENT).read_bytes()).hexdigest()},
            'bidegrees': [[19, 39], [19, 39]], 'projective_intersection_length': 1482,
            'infinity': {'orders': [10, 10], 'tangent_gcd': str(tangent_gcd),
                         'blown_orders': [4, 4], 'blown_tangent_gcd': blown_gcd,
                         'sextic_coefficients': serialize(R),
                         'Hensel_w_series': list(map(serialize, w_series)),
                         'other_curve_residual_order': 2,
                         'other_curve_residual_coefficient': serialize(residual[2]),
                         'residual_coprime_to_sextic': True,
                         'length': length_infinity,
                         'finite_points_on_z_infinity_gcd': str(vertical[0].gcd(vertical[1])),
                         'finite_points_on_tau_infinity_gcd': str(horizontal[0].gcd(horizontal[1]))},
            'finite_excluded_points': finite,
            'boundary_gcds': {'fixed_tau': tau_gcds, 'fixed_z': z_gcds,
                              'delta_line': str(delta_gcd), 'H_norm': str(norm_gcd)},
            'affine_length_z_tau': length_affine,
            'admissible_length_z_tau': length_admissible,
            'admissible_length_k_tau': 2*length_admissible,
            'separability_witness': {'prime': prime, 'resultant_degree': 1354,
                                     'monic_boundary_factor': 'tau*(tau-4)^169',
                                     'resultant_coefficients_mod_p': list(map(int, resultant.coeffs())),
                                     'admissible_coefficients_mod_p': list(map(int, admissible.coeffs())),
                                     'admissible_degree': 1184, 'gcd_with_derivative_degree': 0},
            'irreducibility_degree_sieve': sieve,
            'cover_witnesses': cover_witnesses,
            'number_field_degrees': {'Q_tau': 1184, 'Q_tau_kappa': 2368, 'Q_r_t': 14208},
            'linearly_disjoint_from_Q_i': True,
            'limits': ['Arithmetic checks support the written intersection proof; no Groebner saturation is claimed.',
                       'Reducedness follows from the written resultant multiplicity argument and this degree-preserving separability witness.',
                       'No new AS exclusion, L2 necessity or classification of candidates at the exception points.']}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    parser.add_argument('--export-integer-polynomial', type=Path)
    args = parser.parse_args()
    result = verify()
    path = ROOT/'certificates/first_I_exception_length.json'
    if args.write_certificate:
        path.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert json.loads(path.read_text()) == result
    if args.export_integer_polynomial:
        parent = json.loads((ROOT/PARENT).read_text())
        cc = fmpz_mpoly_ctx.get(('z', 'tau'))
        aa, bb = [fmpz_mpoly(parent[name], cc) for name in ('f_plus', 'f_minus')]
        rr = aa.resultant(bb, 'z')
        dd = {int(j): a for (i, j), a in rr.to_dict().items()}
        full = fmpz_poly([dd.get(j, 0) for j in range(1355)])
        tt = fmpz_poly([0, 1])
        primitive, rem = divmod(full, tt*(tt-4)**169)
        assert not rem and primitive.degree() == 1184
        primitive = primitive/primitive.content()
        if primitive.leading_coefficient() < 0:
            primitive = -primitive
        args.export_integer_polynomial.parent.mkdir(parents=True, exist_ok=True)
        args.export_integer_polynomial.write_text(json.dumps({'degree': 1184, 'coefficients': list(map(str, primitive.coeffs()))})+'\n')
    print(result['status'], 'admissible lengths: (z,tau)=1184, (k,tau)=2368')
