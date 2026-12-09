"""Fresh genuine actual-J Cayley source for a formal proper AS parent minor.

Only six original quadratics and three literal positive rows are needed.
The 3x3 determinant is a usual mathematical minor, never expanded into
an over-cap polynomial or encoded using kappa storage aliases.
"""
import hashlib,json,signal,time
from pathlib import Path
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import finish
from first_I_reflected_regular_points import archive
from verify_first_I_diagonal_qplus_closed_H_parent_n_r_inverse_unit import CERT as BASE248
from verify_first_I_diagonal_qplus_closed_H_r_minus_one_unit import CERT as BASE247
from verify_first_I_diagonal_qplus_closed_H_phase_fibre_five import CERT as BASE246
from verify_first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit import CERT as BASE245
from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import CERT as BASE244
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_actual_J_mR_Cayley_six_original_three_positive_affine_rows_formal_parent_minor.json.gz'

def original_J_invariant_phase_basis():
    import sys, json, time, signal, resource
    from pathlib import Path
    from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
    from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient
    from first_I_reflected_regular_points import archive
    from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import CERT as BASE244
    st = time.monotonic()
    signal.alarm(120)
    c = Closed()
    a = c.a
    n, s, r, l, k = a.C.gens()
    D = s - r
    D0 = s - r * r
    N1 = n * s * r - s * s - s * r - r * r
    N2 = n * s * r * r - s * s - s * r * r - r ** 4
    a.units = [n, n - 1, n + 1, n - 3, s, s - 1, s + 1, r, r - 1, r + 1, D, D0, N1, N2]
    lg = a.norm(-D * D0, s * r)

    def sub(P):
        out = a.Z
        for j in range(max(0, int(P.degrees()[3])) + 1):
            F = a.poly(coefficient(a, P, 3, j))
            for _ in range(j):
                F = c.mul(F, lg)
            out = c.add(out, F)
        return out

    def inv_unit(F):
        assert all((not m[4] for P in F for m in P.to_dict()))
        a.unit(F[0])
        a.unit(F[1])
        return a.norm(F[1], F[0])

    def subF(F):
        N, Q = map(sub, F)
        return c.mul(N, inv_unit(Q))
    src = archive(BASE244)['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    u = {tuple(m): subF(a.decode(F)) for m, F in src['actual_J_normalized_Y_extra']}
    u0, ux, ub = (u[0, 0, 0], u[1, 0, 0], u[0, 0, 1])
    g = a.norm(D, s)
    factor = a.norm(-D, 2 * r)
    e0, ex, eb = [c.mul(factor, F) for F in [u0, ux, ub]]
    M = [[a.O, a.Z, a.Z, a.Z], [a.norm(1 - s * s, s), a.norm(2 * a.o, r), a.Z, a.norm(a.o, r)], [e0, ex, g, eb], [a.Z, a.Z, a.Z, a.norm(a.o, s + 1)]]
    Xconst = a.norm(r * (s * s - 1), 2 * s)
    XT = a.poly(r / 2)
    XB = a.poly(-(s + 1) / 2)
    N = [[a.O, a.Z, a.Z, a.Z], [Xconst, XT, a.Z, XB], [a.neg(c.mul(c.add(e0, c.mul(ex, Xconst)), inv_unit(g))), a.neg(c.mul(c.mul(ex, XT), inv_unit(g))), inv_unit(g), a.neg(c.mul(c.add(c.mul(ex, XB), c.mul(eb, a.poly(s + 1))), inv_unit(g)))], [a.Z, a.Z, a.Z, a.poly(s + 1)]]
    Jphase = [[a.O, a.Z, a.Z, a.Z], [a.norm(1 - s * s, s * r), a.norm(a.o, r * r), a.Z, a.norm(D0, 2 * s * r * r)], [u0, ux, a.norm(-r, s), ub], [a.Z, a.Z, a.Z, a.norm(a.o, s)]]

    def reflect_poly(P):
        if not P:
            return a.Z
        assert all((not m[3] for m in P.to_dict()))
        ds = max(0, int(P.degrees()[1]))
        dr = max(0, int(P.degrees()[2]))
        R = a.bound(a.C.from_dict({(int(m[0]), ds - int(m[1]), dr - int(m[2]), 0, int(m[4])): zz for m, zz in P.to_dict().items()}))
        return a.norm(R, s ** ds * r ** dr)

    def J(F):
        P, Q = map(reflect_poly, F)
        return c.mul(P, inv_unit(Q))

    def matmul(A, B):
        ans = []
        for row in A:
            rr = []
            for j in range(4):
                F = a.Z
                for h in range(4):
                    if row[h][0] and B[h][j][0]:
                        F = c.add(F, c.mul(row[h], B[h][j]))
                rr.append(F)
            ans.append(rr)
        return ans
    I = [[a.O if i == j else a.Z for j in range(4)] for i in range(4)]
    assert matmul(M, N) == I and matmul(N, M) == I
    assert matmul([[J(F) for F in row] for row in M], Jphase) == M
    assert matmul([[J(F) for F in row] for row in Jphase], Jphase) == I
    det = a.norm(2 * D, r * s * (s + 1))
    a.unit(det[0])
    a.unit(det[1])
    assert c.mul(c.mul(M[1][1], M[2][2]), M[3][3]) == det
    for row in M + N:
        assert sum((len(F[0].to_dict()) + len(F[1].to_dict()) for F in row)) <= 100000
    return finish(a, st, {'status': 'ACTUAL_J_H_ZERO_PARENT_AFFINE_PHASE_BASIS_T_W_B_NATIVE_FULL_TWO_WAY_MAPS_AND_ALL16_J_INVARIANTS_NOT_AS_EXCLUSION', 'actual_original_coefficient_names': ['n', 's', 'r', 'l', 'k'], 'actual_old_augmented_phase_order': ['1', 'X', 'Y', 'b'], 'actual_new_augmented_phase_order': ['1', 'T', 'W', 'B'], 'actual_definitions': ['T=(2X+b)/r-s+1/s', 'W=(s-r)*Y/s-(s-r)*(u0+ux*X+ub*b)/(2r)', 'B=b/(s+1)'], 'actual_forward_matrix': [[a.encode(F) for F in row] for row in M], 'actual_inverse_matrix': [[a.encode(F) for F in row] for row in N], 'actual_original_J_affine_phase_matrix': [[a.encode(F) for F in row] for row in Jphase], 'actual_forward_unit_determinant': a.encode(det), 'actual_known_parent_unit_polynomials': list(map(str, a.units)), 'all32_original_two_way_phase_matrix_coefficients_native_exact': True, 'all16_phase_actual_J_invariance_coefficients_native_exact': True, 'all16_actual_J_affine_involution_coefficients_native_exact': True, 'native_products': a.products, 'native_maxdegrees': a.maxdegrees, 'native_maxbits': a.maxbits, 'seconds': time.monotonic() - st})

def genuine_mR_parent_chart():
    import sys, json, time, signal, resource
    from pathlib import Path
    from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
    from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic
    st = time.monotonic()
    signal.alarm(120)
    c = Closed()
    c.a = a = arithmetic(('m', 'x', 'rho', 'w', 'k'))
    m, x, p, w, k = a.C.gens()
    c.k = k
    c.f = k * k + 2 * k - 1
    oldbound = a.bound

    def bound(P):
        P = oldbound(P)
        assert all((4 * int(m[0]) + 3 * int(m[1]) + int(m[2]) + 2 * int(m[3]) <= 100 for m in P.to_dict()))
        return P
    a.bound = bound
    y = p * p
    D = a.bound((y - x * x) * (1 - y))
    A = a.bound((x * x + y) * (1 + y) - 4 * x * y)
    B = a.bound((x * x + y) * (1 + 6 * y + y * y) - 8 * x * y * (1 + y))
    a.units = [p, p - 1, p + 1, x, x - y, p - x, p + x, x * (1 + y) - 2 * y, m, w, w - 1, w + 1]
    R1 = a.norm(2 * A, D)
    R2 = a.norm(2 * B, a.pmul(D, 1 - y))
    ng = c.add(a.norm(3 + y, 1 - y), a.poly(m))
    Z1 = c.sub(c.sub(ng, a.O), R1)
    a.unit(Z1[1])
    a.units.append(Z1[0])
    C = {root: c.sub(ng, a.poly(a.C.constant(root))) for root in [0, 1, -1, 3]}
    Z2 = c.sub(c.sub(ng, a.O), R2)
    for F in list(C.values()) + [Z2]:
        a.unit(F[1])
        a.units.append(F[0])

    def inv(F):
        assert all((not m[4] for P in F for m in P.to_dict()))
        a.unit(F[0])
        a.unit(F[1])
        return a.norm(F[1], F[0])
    sg = a.norm(p + x, p - x)
    rg = a.norm(1 + p, 1 - p)
    assert c.mul(c.sub(sg, a.O), inv(c.add(sg, a.O))) == a.norm(x, p)
    assert c.mul(c.sub(rg, a.O), inv(c.add(rg, a.O))) == a.poly(p)
    assert c.mul(c.mul(c.sub(sg, a.O), inv(c.add(sg, a.O))), a.poly(p)) == a.poly(x)
    R1direct = c.add(c.mul(sg, inv(rg)), c.mul(rg, inv(sg)))
    rg2 = c.mul(rg, rg)
    R2direct = c.add(c.mul(sg, inv(rg2)), c.mul(rg2, inv(sg)))
    assert not c.sub(R1, R1direct)[0] and (not c.sub(R2, R2direct)[0])
    D1 = c.sub(sg, rg)
    D0 = c.sub(sg, rg2)
    lg = a.neg(c.mul(c.mul(D1, D0), inv(c.mul(sg, rg))))
    assert D1 == a.norm(2 * (x - y), (p - x) * (1 - p))
    assert D0 == a.norm(2 * (x * (1 + y) - 2 * y), (p - x) * (1 - p) ** 2)
    N1 = c.sub(c.sub(c.sub(c.mul(c.mul(ng, sg), rg), c.mul(sg, sg)), c.mul(sg, rg)), c.mul(rg, rg))
    N2 = c.sub(c.sub(c.sub(c.mul(c.mul(ng, sg), rg2), c.mul(sg, sg)), c.mul(sg, rg2)), c.mul(rg2, rg2))
    assert not c.sub(N1, c.mul(c.mul(sg, rg), Z1))[0]
    assert not c.sub(N2, c.mul(c.mul(sg, rg2), Z2))[0]
    assert c.mul(N1, inv(c.mul(sg, rg))) == Z1
    assert c.sub(c.sub(c.sub(ng, a.O), rg), inv(rg)) == a.poly(m)
    Hg = c.add(c.mul(D1, D0), c.mul(c.mul(sg, rg), lg))
    assert not Hg[0]
    Jg = c.add(c.add(c.mul(rg, c.mul(ng, ng)), c.mul(c.sub(c.mul(c.add(rg, a.O), lg), c.add(c.add(rg2, c.mul(a.poly(4 * a.o), rg)), a.O)), ng)), c.add(c.sub(c.mul(lg, lg), c.mul(c.mul(a.poly(3 * a.o), c.add(rg, a.O)), lg)), c.mul(a.poly(3 * a.o), c.add(c.add(rg2, rg), a.O))))
    assert not c.sub(c.mul(Jg, inv(rg)), c.mul(Z1, Z2))[0]

    def flip(P):
        return a.bound(a.C.from_dict({tuple(map(int, m)): zz * (-1) ** int(m[2]) for m, zz in P.to_dict().items()}))

    def J(F):
        return a.norm(flip(F[0]), flip(F[1]))
    assert J(sg) == inv(sg) and J(rg) == inv(rg)
    assert J(ng) == ng and J(Z2) == Z2 and (J(lg) == c.mul(lg, inv(rg)))
    assert J(Jg) == c.mul(Jg, inv(rg2))
    bg = c.mul(c.mul(a.poly(2 * w), c.add(sg, a.O)), a.norm(a.o, 1 + w))
    den = c.sub(c.mul(a.poly(2 * a.o), c.add(sg, a.O)), bg)
    assert c.mul(bg, inv(den)) == a.poly(w)
    bJ = c.mul(bg, inv(sg))
    sJ = inv(sg)
    denJ = c.sub(c.mul(a.poly(2 * a.o), c.add(sJ, a.O)), bJ)
    assert c.mul(bJ, inv(denJ)) == a.poly(w)
    old = arithmetic(('m', 'x', 'y', 'w', 'k'))

    def descend(P):
        assert all((not int(m[2]) % 2 for m in P.to_dict()))
        Q = old.bound(old.C.from_dict({(int(m[0]), int(m[1]), int(m[2]) // 2, int(m[3]), int(m[4])): zz for m, zz in P.to_dict().items()}))
        assert a.bound(a.C.from_dict({(int(m[0]), int(m[1]), 2 * int(m[2]), int(m[3]), int(m[4])): zz for m, zz in Q.to_dict().items()})) == P
        assert all((4 * int(m[0]) + 3 * int(m[1]) + 2 * int(m[2]) + 2 * int(m[3]) <= 100 for m in Q.to_dict()))
        return str(Q)
    invariants = {'R1': R1, 'R2': R2, 'n': ng, 'N1_over_s_r': Z1, 'N2_over_s_r_squared': Z2, 'J_over_r': c.mul(Jg, inv(rg))}
    for root, F in C.items():
        invariants['n_minus_' + str(root)] = F
    descent = {name: {'numerator': descend(F[0]), 'denominator': descend(F[1])} for name, F in invariants.items()}
    return finish(a, st, {'status': 'GENUINE_ACTUAL_J_CAYLEY_PARENT_QUOTIENT_TWO_WAY_GRAPHS_AND_EVEN_DESCENT_NATIVE_CONDITIONAL_NATIVE248_R_PLUS_ONE_UNIT_NOT_AS_EXCLUSION', 'actual_coefficient_names': ['m', 'x', 'rho', 'w', 'k'], 'actual_parent_coordinate_definitions': ['rho=(r-1)/(r+1)', 'sigma=(s-1)/(s+1)', 'x=sigma*rho', 'y=rho²', 'm=n-1-r-1/r'], 'actual_s_graph': a.encode(sg), 'actual_r_graph': a.encode(rg), 'actual_n_graph': a.encode(ng), 'actual_ell_graph': a.encode(lg), 'actual_known_original_cover_unit_polynomials': list(map(str, a.units)), 'actual_J_action': 'rho->-rho,x/m/w/k fixed; actual original generator J', 'actual_even_invariant_rational_parent_graphs': descent, 'actual_true_parent_degree_two_cover': 'rho²=y, rhoASunit=>etaleincharacteristic0; independentfromoriginalκf; allrho± andkconjugatesretained', 'native_products': a.products, 'native_maxdegrees': a.maxdegrees, 'native_maxbits': a.maxbits, 'native_even_descent_products': old.products, 'seconds': time.monotonic() - st})

def cover_environment(chart):
    import sys, json, time, signal, resource
    from pathlib import Path
    from flint import fmpq_mpoly
    from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
    from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic, coefficient
    from first_I_reflected_regular_points import archive
    from verify_first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit import CERT as BASE245
    st = time.monotonic()
    signal.alarm(120)
    c = Closed()
    c.a = a = arithmetic(('m', 'x', 'rho', 'w', 'k'))
    m, x, p, w, k = a.C.gens()
    c.k = k
    c.f = k * k + 2 * k - 1
    oldbound = a.bound

    def bound(P):
        P = oldbound(P)
        assert all((4 * int(m[0]) + 3 * int(m[1]) + int(m[2]) + 2 * int(m[3]) <= 100 for m in P.to_dict()))
        return P
    a.bound = bound
    a.units = [a.bound(fmpq_mpoly(text, a.C)) for text in chart['actual_known_original_cover_unit_polynomials']]
    ng = a.decode(chart['actual_n_graph'])
    sg = a.decode(chart['actual_s_graph'])
    rg = a.decode(chart['actual_r_graph'])
    old = arithmetic(('n', 's', 'r', 'l', 'k'))
    src = archive(BASE245)['fresh_closed_t_minus_two_actual_J_X_b_graphs_original_all15_early_actual_n_scalar_source']
    cache = {}
    sr_cache = {}
    s_cache = {}
    r_cache = {}
    records = []

    def srsub(P):
        if not P:
            return a.Z
        ds = max(0, int(P.degrees()[1]))
        dr = max(0, int(P.degrees()[2]))
        out = a.z
        for mo, zz in P.to_dict().items():
            en, es, er, el, ek = map(int, mo)
            assert en == el == 0
            skey = (ds, es)
            rkey = (dr, er)
            if skey not in s_cache:
                s_cache[skey] = a.pmul(a.bound(sg[0] ** es), a.bound(sg[1] ** (ds - es)))
            if rkey not in r_cache:
                r_cache[rkey] = a.pmul(a.bound(rg[0] ** er), a.bound(rg[1] ** (dr - er)))
            key = (ds, dr, es, er, ek)
            if key not in sr_cache:
                sr_cache[key] = a.pmul(a.pmul(s_cache[skey], r_cache[rkey]), a.bound(k ** ek))
            out = a.bound(out + sr_cache[key] * zz)
        den = a.pmul(a.bound(sg[1] ** ds), a.bound(rg[1] ** dr))
        a.unit(den)
        ans = a.norm(out, den)
        a.unit(ans[1])
        return ans

    def sub(P):
        key = str(P)
        if key in cache:
            return cache[key]
        if not P:
            return a.Z
        degree = max(0, int(P.degrees()[0]))
        out = a.Z
        for j in range(degree, -1, -1):
            out = c.add(c.mul(out, ng), srsub(coefficient(old, P, 0, j)))
        a.unit(out[1])
        cache[key] = out
        records.append({'actual_original_n_s_r_polynomial': key, 'actual_positive_Horner_Cayley_graph_image': a.encode(out)})
        return out
    return (c, a, old, sub, src, records)

def selected_original_cover_quadratics(chart, owners):
    st = time.monotonic()
    signal.alarm(120)
    c, a, old, sub, src, records = cover_environment(chart)
    O = []
    scales = []
    for i in owners:
        row = src['actual_original_all15_closed_H_quadratic_source'][i]
        rr = []
        for F in row:
            P, D = map(sub, old.decode(F))
            a.unit(D[0])
            a.unit(D[1])
            rr.append(c.mul(P, a.norm(D[1], D[0])))
        R, W = c.normalize(rr, [a.O])
        assert all((F[1] == a.o for F in R))
        O.append(R)
        scales.append(a.encode(W[0]))
    assert sum((len(F[0].to_dict()) + len(F[1].to_dict()) for row in O for F in row)) <= 100000
    return finish(a, st, {'status': 'FRESH_SELECTED_SIX_LITERAL_ORIGINAL_H_ZERO_QUADRATICS_IN_GENUINE_MR_CAYLEY_COVER', 'actual_selected_original_owners': owners, 'actual_phase_monomials_X_Y_b': src['actual_original_all15_closed_H_quadratic_phase_monomials'], 'actual_selected_original_Cayley_quadratic_source': [[a.encode(F) for F in row] for row in O], 'actual_positive_parent_unit_row_scales': scales, 'actual_original_parent_positive_substitution_records': records, 'actual_known_parent_units': list(map(str, a.units))})

def selected_J_even_odd_descent(chart, basis, source):
    st = time.monotonic()
    signal.alarm(120)
    c, a, old, sub, unused, sub_records = cover_environment(chart)
    m, x, p, w, k = a.C.gens()
    owners = list(range(len(source['actual_selected_original_owners'])))
    from pathlib import Path
    from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic

    def mul(F, G):
        if not F[0] or not G[0]:
            return a.Z
        H = a.bound(F[0].gcd(G[1]))
        K = a.bound(G[0].gcd(F[1]))
        a.unit(H)
        a.unit(K)
        P = a.bound(F[0] // H)
        E = a.bound(G[1] // H)
        Q = a.bound(G[0] // K)
        D = a.bound(F[1] // K)
        assert a.pmul(P, H) == F[0] and a.pmul(E, H) == G[1]
        assert a.pmul(Q, K) == G[0] and a.pmul(D, K) == F[1]
        out = c.norm((a.pmul(P, Q), a.pmul(D, E)))
        a.unit(out[1])
        return out

    def add(F, G):
        H = a.bound(F[1].gcd(G[1]))
        a.unit(H)
        U = a.bound(F[1] // H)
        V = a.bound(G[1] // H)
        out = c.norm((a.bound(a.pmul(F[0], V) + a.pmul(G[0], U)), a.pmul(F[1], V)))
        a.unit(out[1])
        return out
    c.mul = mul
    c.add = add
    c.sub = lambda F, G: add(F, a.neg(G))
    assert basis['all16_phase_actual_J_invariance_coefficients_native_exact'] and basis['all32_original_two_way_phase_matrix_coefficients_native_exact']
    inverse = []
    for row in basis['actual_inverse_matrix']:
        rr = []
        for encoded in row:
            P, D = map(sub, old.decode(encoded))
            a.unit(D[0])
            a.unit(D[1])
            rr.append(c.mul(P, a.norm(D[1], D[0])))
        inverse.append(rr)
    newphase = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    forms = [{m: F for m, F in zip(newphase, row) if F[0]} for row in inverse[1:]]
    mons = list(map(tuple, source['actual_phase_monomials_X_Y_b']))
    O = [[a.decode(F) for F in row] for row in source['actual_selected_original_Cayley_quadratic_source']]

    def padd(P, Q):
        out = dict(P)
        for m, F in Q.items():
            out[m] = c.add(out.get(m, a.Z), F)
        out = {m: F for m, F in out.items() if F[0]}
        assert sum((len(F[0].to_dict()) + len(F[1].to_dict()) for F in out.values())) <= 100000
        return out

    def pmul(P, Q):
        out = {}
        for m, F in P.items():
            for mm, G in Q.items():
                loc = tuple((x + y for x, y in zip(m, mm)))
                out[loc] = c.add(out.get(loc, a.Z), c.mul(F, G))
        out = {m: F for m, F in out.items() if F[0]}
        assert sum((len(F[0].to_dict()) + len(F[1].to_dict()) for F in out.values())) <= 100000
        return out
    new = arithmetic(('m', 'x', 'y', 'w', 'k'))
    base_new_bound = new.bound

    def newbound(P):
        P = base_new_bound(P)
        assert all((4 * int(m[0]) + 3 * int(m[1]) + 2 * int(m[2]) + 2 * int(m[3]) <= 100 for m in P.to_dict()))
        return P
    new.bound = newbound

    def flip(P):
        return a.bound(a.C.from_dict({tuple(map(int, m)): zz * (-1) ** int(m[2]) for m, zz in P.to_dict().items()}))

    def parity(P, odd):
        return new.bound(new.C.from_dict({(int(m[0]), int(m[1]), (int(m[2]) - odd) // 2, int(m[3]), int(m[4])): zz for m, zz in P.to_dict().items() if int(m[2]) % 2 == odd}))

    def lift(P):
        return a.bound(a.C.from_dict({(int(m[0]), int(m[1]), 2 * int(m[2]), int(m[3]), int(m[4])): zz for m, zz in P.to_dict().items()}))
    rows = []
    records = []
    total = 0
    for i in owners:
        out = {}
        for mo, F in zip(mons, O[i]):
            if not F[0]:
                continue
            P = {(0, 0, 0): F}
            for j, e in enumerate(mo):
                for _ in range(e):
                    P = pmul(P, forms[j])
            out = padd(out, P)
        locs = sorted(out)
        R, W = c.normalize([out[m] for m in locs], [a.O])
        assert all((F[1] == a.o for F in R))
        a.unit(flip(W[0][0]))
        a.unit(flip(W[0][1]))
        even = []
        odd = []
        for m, F in zip(locs, R):
            E, H = (parity(F[0], 0), parity(F[0], 1))
            assert a.bound(lift(E) + a.pmul(p, lift(H))) == F[0]
            assert a.bound(lift(E) - a.pmul(p, lift(H))) == flip(F[0])
            if E:
                even.append([list(m), str(E)])
            if H:
                odd.append([list(m), str(H)])
        count = sum((len(new.C.from_dict(__import__('flint').fmpq_mpoly(text, new.C).to_dict()).to_dict()) for row in [even, odd] for m, text in row))
        total += count
        assert total <= 100000
        rows.append({'actual_original_owner': source['actual_selected_original_owners'][i], 'actual_even_T_W_B_quadratic': even, 'actual_odd_divided_rho_T_W_B_quadratic': odd})
        records.append({'actual_original_owner': source['actual_selected_original_owners'][i], 'actual_parent_unit_row_scale_before_parity': a.encode(W[0]), 'actual_reflected_parent_unit_row_scale_native_proved': True})
        print('ACTUAL_J_INVARIANT_PHASE_PRODUCT_CAYLEY_EVEN_ODD_ROW', i, 'TERMS', count, 'TOTAL', total, 'PRODUCTS', a.products, 'SECONDS', time.monotonic() - st, flush=True)
    return finish(a, st, {'status': 'GENUINE_ACTUAL_J_PARENT_DOUBLE_COVER_AND_INVARIANT_AFFINE_PHASE_QUADRATICS_NATIVE_POSITIVE_EVEN_ODD_DESCENT_NOT_AS_EXCLUSION', 'actual_old_coefficient_names': ['m', 'x', 'rho', 'w', 'k'], 'actual_new_coefficient_names': ['m', 'x', 'y', 'w', 'k'], 'actual_phase_order': ['T', 'W', 'B'], 'actual_cover_relation': 'rho²=y, actual J rho->-rho with T/W/B and m/x/w/k fixed; NOT kappa-conjugation or storage alias', 'actual_original_selected_owners': source['actual_selected_original_owners'], 'actual_all_selected_original_positive_even_odd_quadratics': rows, 'actual_positive_parent_unit_records': records, 'actual_all_parent_quadratic_coefficient_terms': total, 'native_products': a.products, 'native_maxdegrees': a.maxdegrees, 'native_maxbits': a.maxbits, 'native_even_descent_products': new.products, 'seconds': time.monotonic() - st})
import sys
from flint import fmpq_mpoly
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic

def invariant_arithmetic(chart):
    c = Closed()
    c.a = a = arithmetic(('m', 'x', 'y', 'w', 'k'))
    m, x, y, w, k = a.C.gens()
    c.k = k
    c.f = k * k + 2 * k - 1
    oldbound = a.bound

    def bound(P):
        P = oldbound(P)
        assert all((4 * int(m[0]) + 3 * int(m[1]) + 2 * int(m[2]) + 2 * int(m[3]) <= 100 for m in P.to_dict()))
        return P
    a.bound = bound
    a.units = [m, x, y, y - 1, x * x - y, x - y, x * (1 + y) - 2 * y, w, w - 1, w + 1]
    for name, rec in chart['actual_even_invariant_rational_parent_graphs'].items():
        if name.startswith('n_minus_') or name in ['N1_over_s_r', 'N2_over_s_r_squared']:
            a.units.append(a.bound(fmpq_mpoly(rec['numerator'], a.C)))
    baseunit, baseinv = (c.unit, c.inv)

    def split(P):
        G, U = (P, a.o)
        for F in a.units:
            while G and (not G.is_constant()) and (not G % F):
                G = a.bound(G // F)
                U = a.pmul(U, F)
        assert a.pmul(G, U) == P
        a.unit(U)
        return (G, U)

    def unit(P):
        if not P:
            return False
        G, U = split(P)
        if any((int(d) > 50 for d in G.degrees())) or any((4 * int(m[0]) + 3 * int(m[1]) + 2 * int(m[2]) + 2 * int(m[3]) > 50 for m in G.to_dict())):
            return False
        return baseunit(G)

    def inv(F):
        G, U = split(F[0])
        a.unit(F[1])
        return c.mul(c.mul(baseinv(a.poly(G)), a.poly(F[1])), a.norm(a.o, U))
    c.unit = unit
    c.inv = inv
    c.split_known = split
    return c

def matched_adopted_ancestors(previous):
    chain=[]
    for path,key in [(BASE247,'fresh247_whole_closed_H_r_minus_one_AS_empty_global_r_plus_one_unit_sha256'),(BASE246,'fresh246_whole_all_closed_original_phase_necessary_fibre_length_five_sha256'),(BASE245,'fresh245_whole_closed_true_t_minus_two_AS_empty_global_second_H_zero_phase_unit_sha256'),(BASE244,'fresh244_whole_actual_J_reference_closed_H_b_equals_s_plus_one_AS_empty_and_L_phase_unit_sha256')]:
        p=archive(path);digest=hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest();assert previous[key]==digest
        chain.append({'path':path,'key':key,'sha256':digest});previous=p
    return chain


def three_literal_positive_parent_rows(chart,descent,fixed):
    st=time.monotonic();signal.alarm(120);c=invariant_arithmetic(chart);a=c.a
    rows=[];owners=[]
    for rec in descent['actual_all_selected_original_positive_even_odd_quadratics']:
        for name in ['actual_even_T_W_B_quadratic','actual_odd_divided_rho_T_W_B_quadratic']:
            row={tuple(m):a.poly(a.bound(fmpq_mpoly(text,a.C)))for m,text in rec[name]}
            assert row;rows.append(row);owners.append({'actual_original_owner':rec['actual_original_owner'],'actual_J_parity_component':name})
    assert owners==fixed['actual_selected_parity_records'];mons=sorted({m for row in rows for m in row});assert list(map(list,mons))==fixed['actual_phase_monomials_T_W_B']
    U=[a.bound(fmpq_mpoly(text,a.C))for text in fixed['actual_literal_known_parent_unit_column_scales']];assert len(U)==len(mons)==9
    unitproof=[a.unit(F)for F in U];O=[];scales=[]
    for row in rows:
        R,W=c.normalize([row.get(m,a.Z)for m in mons],[a.O]);assert all(F[1]==a.o for F in R)
        for j,F in enumerate(R):
            Q,rem=divmod(F[0],U[j]);assert not rem;a.bound(Q);assert a.pmul(Q,U[j])==F[0];R[j]=a.poly(Q)
        O.append(R);scales.append(a.encode(W[0]))
    assert [[a.encode(F)for F in row]for row in O]==fixed['actual_selected_twelve_quadratic_source']
    W=[[a.decode(F)for F in row]for row in fixed['actual_literal_three_positive_parent_weights']];T=[[a.decode(F)for F in row]for row in fixed['actual_literal_three_positive_target_rows']]
    assert len(O)==12 and len(W)==len(T)==3 and all(len(row)==12 for row in W)and all(len(row)==9 for row in T)
    for row in W:
        for F in row:a.unit(F[1])
    inputterms=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in O+W+T for F in row)+sum(len(F.to_dict())for F in U)+sum(len(a.decode(F)[0].to_dict())+len(a.decode(F)[1].to_dict())for F in scales)
    terms=0
    for row,target in zip(W,T):
        for j,F in enumerate(target):
            S=a.Z
            for wi,oldrow in zip(row,O):
                if not wi[0]or not oldrow[j][0]:continue
                V=a.mul(wi,oldrow[j]);terms+=len(V[0].to_dict())+len(V[1].to_dict());assert terms+inputterms<=100000;S=c.add(S,c.norm(V))
            assert not c.sub(S,F)[0]
    cols=fixed['actual_three_affine_phase_columns'];assert cols==[1,2,6] and [mons[j]for j in cols]==[(0,0,1),(0,0,2),(1,0,1)]
    for row in T:assert all(not F[0]for j,F in enumerate(row)if j not in cols)
    A=[[row[j]for j in cols]for row in T];assert all(F[1]==a.o for row in A for F in row)
    assert all(not mo[3]for row in A for F in row for P in F for mo in P.to_dict())
    return finish(a,st,{'status':'FRESH_SELECTED_SIX_ORIGINAL_J_PARITY_TWELVE_QUADRATICS_THREE_LITERAL_POSITIVE_ROWS_ALL27_BACKMAPS','actual_selected_parity_records':owners,'actual_true_phase_monomials_T_W_B':list(map(list,mons)),'actual_literal_known_parent_unit_column_scales':list(map(str,U)),'actual_all_nine_parent_unit_column_proofs':unitproof,'actual_positive_parent_unit_row_scales':scales,'actual_selected_twelve_quadratic_source':[[a.encode(F)for F in row]for row in O],'actual_literal_three_positive_parent_weights':[[a.encode(F)for F in row]for row in W],'actual_literal_three_necessary_phase_rows':[[a.encode(F)for F in row]for row in T],'actual_formal_three_by_three_parent_matrix':[[a.encode(F)for F in row]for row in A],'actual_all27_positive_phase_backmaps_exact':True,'actual_unreduced_all_reference_product_terms':terms,'actual_source_weights_targets_units_input_terms':inputterms,'logical_bridge':'EachnecessarysourceispositiveoriginalQoractualJimage. Knownparentunitrow/columnscalesonly. RestorecolumnsUj tointerpretthreeequationsA*(U1*B,U2*B²,U6*T*B)=0. FirstcomponentASunitfromb/SandparentU1. HenceformaladjugatelemmaforcesdetA=0andrankA=ranklasttwocolumnsatASpoints. Noexpandedminorandnoinverseofunknownminor.'})


def exact_parent_fibre_of_formal_minor(chart,positive,fixed):
    import itertools
    st=time.monotonic();signal.alarm(120);c=invariant_arithmetic(chart);a=c.a;m,x,y,w,k=a.C.gens();point=fixed['actual_parent_point_m_x_y'];assert point==[4,3,5]
    A=[[a.decode(F)for F in row]for row in positive['actual_formal_three_by_three_parent_matrix']]
    def at(P):
        value=a.z
        for mo,v in P.to_dict().items():
            assert not mo[3];value=a.bound(value+v*point[0]**int(mo[0])*point[1]**int(mo[1])*point[2]**int(mo[2])*k**int(mo[4]))
        return value
    gates=[]
    for P in a.units:
        if any(mo[3]for mo in P.to_dict()):continue
        value=at(P);assert value and value.is_constant();gates.append({'actual_known_parent_unit':str(P),'actual_exact_value':str(value)})
    E=[[a.norm(at(N),at(D))for N,D in row]for row in A];det=a.Z
    for perm in itertools.permutations(range(3)):
        sign=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));value=a.poly(a.C.constant(sign))
        for i,j in enumerate(perm):value=c.mul(value,E[i][j])
        det=c.add(det,value)
    N,C=c.fieldnorm(det[0]);assert N.is_constant()and N;assert a.encode(det)==fixed['actual_exact_parent_point_determinant'];assert str(N)==fixed['actual_exact_parent_point_k_norm'];assert [[a.encode(F)for F in row]for row in E]==fixed['actual_exact_parent_point_matrix']
    small=[]
    for i,h in itertools.combinations(range(3),2):
        delta=c.sub(c.mul(E[i][1],E[h][2]),c.mul(E[i][2],E[h][1]));NN,_=c.fieldnorm(delta[0]);small.append({'actual_pair_of_rows':[i,h],'actual_exact_last_two_columns_minor':a.encode(delta),'actual_numeric_k_norm':str(NN)})
    assert any(rec['actual_numeric_k_norm']!='0'for rec in small)
    return finish(a,st,{'status':'EXACT_ALLOWED_PARENT_FIBRE_PROVES_FORMAL_MINOR_NONZERO_ON_EACH_ORIGINAL_K_BRANCH','actual_parent_point_m_x_y':point,'actual_all_known_parent_gate_values':gates,'actual_exact_parent_point_matrix':[[a.encode(F)for F in row]for row in E],'actual_exact_specialized_determinant':a.encode(det),'actual_nonzero_numeric_original_k_norm':str(N),'actual_last_two_columns_small_minor_values':small,'logical_bridge':'Thedisplayedpolynomialmatrixdefinesanordinaryformal3x3determinant. Evaluationisaringhomomorphism. NonzeronumericnormatONEallowedparentpointprovestheformalpolynomialisnonzerooneachkbranch;notafinitepointargumentforASexclusionatotherpoints. TheASranknecessityholdsseparatelyatALLpointsbypositiveequationsandfirstphysicalphaseunit. Noexpandedhighdegreecofactorcertificateclaimed.'})


def original_unit_Y_reference_for_phase_uniqueness():
    from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
    st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();N1=n*s*r-s*s-s*r-r*r;N2=n*s*r*r-s*s-s*r*r-r**4
    a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,r+1,s-r,s-r*r,N1,N2]
    src=archive(BASE245)['fresh_closed_t_minus_two_actual_J_X_b_graphs_original_all15_early_actual_n_scalar_source'];mons=list(map(tuple,src['actual_original_all15_closed_H_quadratic_phase_monomials']));row=list(map(a.decode,src['actual_original_all15_closed_H_quadratic_source'][0]));CY=row[mons.index((0,1,0))]
    assert all(not F[0]or not mo[1]or mo==(0,1,0)for mo,F in zip(mons,row));proofN=a.unit(CY[0]);proofD=a.unit(CY[1])
    return finish(a,st,{'actual_original_unit_Y_reference_phase_monomials':list(map(list,mons)),'actual_original_unit_Y_reference_coefficients':list(map(a.encode,row)),'actual_Y_coefficient':a.encode(CY),'actual_Y_coefficient_unit_numerator_proof':proofN,'actual_Y_coefficient_unit_denominator_proof':proofD,'logical_bridge':'Onanylasttwocolumnsrank2chart,CramerdeterminesB/TfromA. RestoreB=(U1/U2)*z,T=(U1/U6)*t,b=(s+1)B,X=r(T+s-1/s)/2-b/2. ThisoriginalYreferencehasunitCYandnootherYmonomial,soYisunique. Thisisnecessaryphaseuniquenessatfixedactualparent,notsufficiency/existence/isomorphismclassification.'})
