"""Exact identities for all-parameter V isomorphism and Aut_gr proofs.

V's relations are taken independently from verify_qv.rules('V', h).
The proof supplies exhaustivity; this verifier checks explicit symbolic
identities, quotient-ring units, relation ideals, and invertible maps.
"""
import json
from pathlib import Path

import sympy as sp

from verify_qv import rules
from verify_q_iso_candidates import ORDERED_WORDS, RELATION_WORDS, serialize_matrix


def normalizer(parameter):
    if sp.sympify(parameter).is_zero is True:
        raise ValueError('V requires a nonzero parameter')
    out = sp.zeros(10, 16)
    rr = rules('V', parameter)
    for i in range(4):
        for j in range(4):
            for w, c in rr.get((i, j), {(i, j): 1}).items():
                out[ORDERED_WORDS.index(w), 4*i+j] = c
    return out


def relation_matrix(parameter):
    out = sp.zeros(16, 6)
    for col, w in enumerate(RELATION_WORDS):
        out[4*w[0]+w[1], col] = 1
        for normal, c in rules('V', parameter)[w].items():
            out[4*normal[0]+normal[1], col] = -c
    return out


def residual(matrix, source, target):
    return (normalizer(target)*sp.kronecker_product(matrix, matrix)
            * relation_matrix(source)).applyfunc(sp.factor)


def nakayama(h):
    return sp.Matrix([[-h**2, 0, 0, 0], [h**2, h**2, 0, 0],
                      [0, 0, 0, -h**-2], [0, 0, h**-2, 0]])


def basis():
    return sp.Matrix([[2, 0, 0, 0], [-1, 1, 0, 0],
                      [0, 0, 1, 1], [0, 0, sp.I, -sp.I]])


def eigenvalues(h):
    return (-h**2, h**2, -sp.I*h**-2, sp.I*h**-2)


def main():
    h, k, u, v = sp.symbols('h k u v', nonzero=True)
    a, b, c, d, p, q, r, t, z, T = sp.symbols('a b c d p q r t z T')
    B = basis()
    assert nakayama(h)*B == B*sp.diag(*eigenvalues(h))
    assert normalizer(h)*relation_matrix(h) == sp.zeros(10, 6)
    assert sp.factor(nakayama(h).charpoly(T).as_expr()-(T**2-h**4)*(T**2+h**-4)) == 0
    report = {'status': 'PASS', 'arithmetic': 'Q(i)[h,h^-1]; both exceptional quotients h^4+epsilon*i',
              'scope': 'Finite identities for research/proofs/V_ISOMORPHISM.tex, not a formal proof or global classification.',
              'basis': serialize_matrix(B), 'exceptional': [], 'branches': []}
    x1, x2, x3, x4 = [sp.eye(4)[:, j] for j in range(4)]
    U = 2*x1-x2
    for epsilon in (1, -1):
        modulus = h**4+epsilon*sp.I

        def reduce(value):
            num, den = sp.cancel(value).as_numer_denom()
            variables = sorted((num.free_symbols | den.free_symbols)-{h}, key=str)
            domain = sp.QQ_I.poly_ring(*variables) if variables else sp.QQ_I
            assert not den.free_symbols-{h}
            return sp.rem(num*sp.invert(den, modulus, h, domain=sp.QQ_I),
                          modulus, h, domain=domain)

        yp, ym = x3+epsilon*sp.I*x4, x3-epsilon*sp.I*x4
        assert (nakayama(h)*yp-h**2*yp).applyfunc(reduce) == sp.zeros(4, 1)
        assert (nakayama(h)*ym+h**2*ym).applyfunc(reduce) == sp.zeros(4, 1)
        F = sp.Matrix.hstack(*[
            normalizer(h)*(sp.kronecker_product(left, right)-sp.kronecker_product(right, left))
            for left, right in [(x2, U), (x2, ym), (yp, U), (yp, ym)]])
        assert F[:, 0] == sp.zeros(10, 1)
        minor = F[[2, 5, 8], [1, 2, 3]]
        det = sp.factor(minor.det())
        assert sp.expand(det+8*(h-1)*(h-epsilon*sp.I)) == 0
        inverses = {}
        for factor in [h, det, 1-h]:
            inverse = sp.invert(factor, modulus, h, domain=sp.QQ_I)
            assert reduce(factor*inverse) == 1
            inverses[str(factor)] = str(inverse)
        patterns = []
        for rho in (1, -1, sp.I, -sp.I):
            permitted = [(i, j) for i in range(4) for j in range(4)
                         if reduce(eigenvalues(rho*h)[i]-eigenvalues(h)[j]) == 0]
            assert len(permitted) == 8
            P = sp.zeros(4)
            for ij, variable in zip(permitted, sp.symbols('z0:8')):
                P[ij] = variable
            M = B*P*B.inv()
            assert (nakayama(rho*h)*M-M*nakayama(h)).applyfunc(reduce) == sp.zeros(4)
            patterns.append({'target_ratio': str(rho), 'allowed_positions': permitted})
        report['exceptional'].append({'epsilon': epsilon, 'modulus': str(modulus),
            'commutator_matrix': serialize_matrix(F), 'minor': serialize_matrix(minor),
            'minor_rows': ['13', '23', '34'], 'determinant': str(det),
            'unit_inverses': inverses, 'kernel': 'span(x2 tensor (2*x1-x2))',
            'full_intertwiner_patterns': patterns})

    # Spectral exchange is impossible even away from the exceptional locus.
    yp, ym = x3+sp.I*x4, x3-sp.I*x4
    comm = normalizer(h)*(sp.kronecker_product(yp, ym)-sp.kronecker_product(ym, yp))
    expected_comm = sp.zeros(10, 1)
    expected_comm[8] = -4*sp.I
    assert comm == expected_comm
    report['lower_commutator'] = '-4*i*x3*x4 (nonzero PBW coefficient)'

    # Pinning the upper lines does not yet remove shears. Check them before
    # restricting the lower block or invoking any simple-spectrum argument.
    ell, m, n, o = sp.symbols('ell m n o')
    report['shear_checks'] = []
    for swap in (False, True):
        upper = sp.Matrix([[0, a], [b, 0]]) if swap else sp.diag(a, b)
        M = sp.diag(B[:2, :2]*upper*B[:2, :2].inv(), sp.Matrix([[ell, m], [n, o]]))
        M[0, 2], M[1, 2], M[0, 3], M[1, 3] = p, q, r, t
        res = residual(M, h, k)
        rows = [0, 4] if swap else [1, 4]
        equations = sp.Matrix([res[j, col] for col in (3, 5) for j in rows])
        coefficient = equations.jacobian([p, q, r, t])
        assert (equations-coefficient*sp.Matrix([p, q, r, t])).applyfunc(sp.expand) == sp.zeros(4, 1)
        expected_det = 4*a**4*(h-1)**4 if swap else b**4*(h-1)**4
        assert sp.factor(coefficient.det()-expected_det) == 0
        report['shear_checks'].append({'swap': swap, 'equations': serialize_matrix(equations),
                                       'determinant': str(sp.factor(coefficient.det()))})

    for rho in (1, -1, sp.I, -sp.I):
        P = sp.diag(a, b, c, d) if rho in (1, -1) else sp.Matrix([
            [0, a, 0, 0], [b, 0, 0, 0], [0, 0, 0, c], [0, 0, d, 0]])
        M = B*P*B.inv()
        assert sp.factor(M.det()) == a*b*c*d
        assert (nakayama(rho*h)*M-M*nakayama(h)).applyfunc(sp.expand) == sp.zeros(4)
        res = residual(M, h, rho*h)
        equations = []
        for value in res:
            if value == 0:
                continue
            terms = sp.Poly(value, h).terms()
            assert len(terms) == 1
            equations.append(terms[0][1])
        if rho == 1:
            ideal = [c**2-d**2, a*c-b*d, b*c-a*d]
            actual = sp.groebner(equations, a, b, c, d, domain=sp.QQ_I)
            expected = sp.groebner(ideal, a, b, c, d, domain=sp.QQ_I)
            assert all(actual.reduce(f)[1] == 0 for f in ideal)
            assert all(expected.reduce(f)[1] == 0 for f in equations)
        else:
            saturated = sp.groebner(equations+[z*a*b*c*d-1], z, a, b, c, d, domain=sp.QQ_I)
            assert list(saturated) == [1]
        report['branches'].append({'target_ratio': str(rho), 'matrix': serialize_matrix(M),
            'r32_selected_rows_13_23_24': [str(res[j, 3]) for j in (2, 5, 6)],
            'normalized_equations': list(dict.fromkeys(map(str, equations))),
            'result': 'ideal=(c^2-d^2,ac-bd,bc-ad)' if rho == 1 else 'saturated ideal=(1)'})

    J = sp.Matrix([[-1, 0, 0, 0], [1, 1, 0, 0], [0, 0, 0, sp.I], [0, 0, -sp.I, 0]])
    D = sp.diag(u, u, v, v)
    assert J**2 == sp.eye(4) and J*D == D*J
    for M in (D, J, D*J):
        assert sp.factor(M.det()).is_zero is False
        assert residual(M, h, h) == sp.zeros(10, 6)
        assert nakayama(h)*M-M*nakayama(h) == sp.zeros(4)
    assert residual(sp.eye(4), h, -h) != sp.zeros(10, 6)
    report['automorphism_involution'] = serialize_matrix(J)
    report['conclusion'] = 'All h,k nonzero: V_h isomorphic V_k iff h=k; Aut_gr(V_h)=G_m^2 x C_2. Written proof and separate audit status must be consulted.'
    out = Path(__file__).resolve().parents[1]/'certificates/v_isomorphism_certificate.json'
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: V exceptional kernel, 8 intertwiner patterns, shears, four branches and automorphisms')


if __name__ == '__main__':
    main()
