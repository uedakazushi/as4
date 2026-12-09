#!/usr/bin/env python3
"""Exact Q(i)[s] certificate for the PH-to-semisimple AS4 relation curve.

No finite-field reduction or AS-regularity inference is made in this script.
It certifies the cyclic rank-six tensor, its PH specialization, its intrinsic
semisimple splitting for s*(1-s^8/16) != 0, and a nonempty Schur parameter chart
at s=1.  AS regularity on a nonempty source open uses the finite SR3 criterion;
the companion three-generator-core checker verifies its hypotheses at s=1.
Requires Python 3 and SymPy; no external input files.
"""

import json
from itertools import combinations_with_replacement, permutations

import sympy as sp
from sympy.polys.domains import QQ_I
from sympy.polys.matrices import DomainMatrix


I = sp.I
s = sp.Symbol("s")
PIVOTS = [0, 1, 2, 3, 6, 7]


def zero(expr):
    return sp.cancel(sp.expand(expr)) == 0


def assert_matrix_zero(matrix):
    assert all(zero(entry) for entry in matrix)


def relations():
    """Columns are in the original six-relation PT order; words are x,y,z,t."""
    R = sp.zeros(16, 6)

    def put(column, terms):
        for a, b, coefficient in terms:
            R[4 * a + b, column] += coefficient

    put(0, [(3, 3, 1), (0, 1, 1), (1, 0, -1),
            (2, 2, -I*s**2/2), (3, 1, (1-I)*s**3/2), (2, 1, s**4/2)])
    put(1, [(3, 0, 1), (0, 3, -I), (1, 1, -(1+I)*s/2),
            (2, 0, I*s), (1, 0, -(1+I)*s**3/2)])
    put(2, [(3, 1, 1), (1, 3, I), (2, 1, s), (1, 1, s**3/2)])
    put(3, [(2, 0, 1), (0, 2, 1), (1, 1, -1), (1, 0, I*s**2)])
    put(4, [(2, 1, 1), (1, 2, 1), (3, 0, I*s), (2, 0, (-1+I)*s**2/2)])
    put(5, [(2, 2, 1), (0, 0, 1), (3, 1, s), (2, 1, (1+I)*s**2/2),
            (3, 0, -I*s**3/2), (2, 0, (1-I)*s**4/4)])
    return R


def cyclic_top(R):
    """Find and then verify the normalized cyclic top over Q(i)[s]."""
    orbits, orbit_index = [], {}
    for word in range(256):
        if word in orbit_index:
            continue
        orbit, current = [], word
        for _ in range(4):
            if current not in orbit:
                orbit.append(current)
            current = (current % 64) * 4 + current // 64
        for current in orbit:
            orbit_index[current] = len(orbits)
        orbits.append(orbit)
    assert len(orbits) == 70
    Rchart = R * R.extract(PIVOTS, range(6)).inv()
    free = [word for word in range(16) if word not in PIVOTS]
    equations = sp.zeros(160, 70)
    for row, word in enumerate(free):
        for tail in range(16):
            equations[16*row+tail, orbit_index[16*word+tail]] += 1
            for column, pivot in enumerate(PIVOTS):
                equations[16*row+tail, orbit_index[16*pivot+tail]] -= Rchart[word, column]
    domain_matrix = DomainMatrix.from_Matrix(equations).convert_to(QQ_I.poly_ring(s))
    nullspace = domain_matrix.nullspace().to_Matrix()
    assert nullspace.rows == 1
    coefficients = list(nullspace[0, :])
    polynomials = [sp.Poly(c, s, extension=I) for c in coefficients if c != 0]
    gcd = polynomials[0]
    for polynomial in polynomials[1:]:
        gcd = sp.gcd(gcd, polynomial)
    coefficients = [sp.cancel(c / gcd.as_expr()).expand() for c in coefficients]
    scale = coefficients[orbit_index[255]].subs(s, 0)
    assert scale != 0
    coefficients = [sp.expand(c / scale) for c in coefficients]
    assert_matrix_zero(equations * sp.Matrix(coefficients))
    tensor = [coefficients[orbit_index[word]] for word in range(256)]
    matrix = sp.Matrix(16, 16, tensor)
    # These exact identities certify rank six directly; nullspace output alone
    # is not used as a substitute for the identity check.
    gram = matrix.extract(PIVOTS, PIVOTS)
    assert_matrix_zero(matrix - Rchart * gram * Rchart.T)
    delta = 1 - s**8 / 16
    assert zero(gram.det() - delta**5)
    assert tensor[255] == 1
    flat13 = sp.Matrix(4, 64, tensor)
    _, pivots13 = flat13.subs(s, 0).rref()
    minor13 = sp.factor(flat13.extract(range(4), pivots13).det())
    assert minor13.subs(s, 0) != 0
    assert zero(minor13 - delta**3)
    return matrix, minor13, pivots13


def verify_center_and_odd_factor(R, matrix):
    center = sp.Matrix([0, 0, 1, -s*(1+I)/2])
    commutators = sp.Matrix(24, 4, lambda row, u:
        R[4*u+row//6, row % 6] - R[4*(row//6)+u, row % 6])
    assert_matrix_zero(commutators * center)
    assert commutators.subs(s, 0).rank() == 3
    v = sp.Matrix([0, s**3, -I*s, 1+I])
    assert zero((center.T*v)[0] + 2*I*s)
    x, y, z, t = sp.symbols("x y z t")
    variables = (x, y, z, t)
    factor = s**3*y - I*s*z + (1+I)*t
    delta = 1-s**8/16
    expected = [delta*(s*z+(1-I)*t)*factor,
                -delta*s*y*factor, -delta*(1-I)*y*factor,
                delta*s*x*factor, delta*(1-I)*x*factor, 0]
    index = 0
    for a in range(4):
        for b in range(a+1, 4):
            quadratic = sum((matrix[4*i+j, 4*a+b] - matrix[4*i+j, 4*b+a])
                            * variables[i] * variables[j]
                            for i in range(4) for j in range(4))
            assert zero(quadratic - expected[index])
            index += 1
    frame = sp.Matrix.hstack(v, sp.eye(4)[:, 0], sp.eye(4)[:, 1],
                            sp.Matrix([0, 0, s, 1-I]))
    assert zero(frame.det() + 2*(1+I)*s)
    # The common factor and center pairing above already identify the
    # semisimple splitting via the cyclic-odd/sl_4 identification.  The
    # following direct tensor contraction checks that identification here,
    # including the eigenline, rather than relying on a numerical Jordan type.
    odd_operator = sp.Matrix(4, 4, lambda a, b: sp.expand(sum(
        sp.LeviCivita(a, i, j, k) * matrix[4*b+i, 4*j+k]
        for i, j, k in permutations([e for e in range(4) if e != a])) / 6))
    eigenvalue = -(1+I)*s*delta/2
    rank_one = odd_operator + eigenvalue*sp.eye(4)/3
    assert_matrix_zero(rank_one - delta*(1-I)*center*v.T/3)
    assert zero(rank_one[2, 3] - 2*delta/3)
    assert_matrix_zero(odd_operator*center-eigenvalue*center)
    assert_matrix_zero((odd_operator-eigenvalue*sp.eye(4))*rank_one)
    assert zero(sp.trace(odd_operator))
    # On s*delta != 0 the two eigenvalues are distinct; the rank-one formula
    # gives eigenspaces k*center and ker(v), of dimensions one and three.
    # This is the minimal polynomial (T-c)(T+c/3), not only an annihilating
    # polynomial: rank_one has rank exactly one and 4*c/3 is nonzero there.
    dual_frame = frame.inv().T
    spectrum = sp.diag(eigenvalue, -eigenvalue/3, -eigenvalue/3, -eigenvalue/3)
    assert_matrix_zero(odd_operator*dual_frame-dual_frame*spectrum)
    return frame


def verify_schur_chart(matrix, frame):
    """The top here has Phi(U^4)=+1; all Schur quantities use this sign."""
    dual = frame.subs(s, 1).inv().T
    tensor_change = sp.kronecker_product(dual, dual)
    transformed = (tensor_change.T * matrix.subs(s, 1) * tensor_change).applyfunc(sp.simplify)

    def phi(a, b, c, d):
        return transformed[4*a+b, 4*c+d]

    triples = list(combinations_with_replacement(range(3), 3))
    F = {}
    for triple in triples:
        orders = set(permutations(triple))
        F[triple] = sp.simplify(sum(phi(0, a+1, b+1, c+1)
                                  for a, b, c in orders) / len(orders))

    def f(a, b, c):
        return F[tuple(sorted((a, b, c)))]

    fv = lambda a, b: sp.Matrix([f(c, a, b) for c in range(3)])
    lam = sp.simplify((phi(0, 1, 2, 3) - phi(0, 1, 3, 2)) / 2)
    P = sp.Matrix(3, 3, lambda a, b: phi(0, 0, a+1, b+1))
    g = sp.Matrix([phi(0, 0, 0, a+1) for a in range(3)])
    wedges = [(1, 2), (2, 0), (0, 1)]

    def wedge_entry(a, b):
        i, j = wedges[a]
        k, l = wedges[b]
        return (phi(i+1, j+1, k+1, l+1) - phi(j+1, i+1, k+1, l+1)
                - phi(i+1, j+1, l+1, k+1) + phi(j+1, i+1, l+1, k+1)) / 4

    K = sp.Matrix(3, 3, wedge_entry).applyfunc(sp.simplify)
    core = P.row_join(lam*sp.eye(3)).col_join((lam*sp.eye(3)).row_join(K))
    H = core.inv()[:3, :3].applyfunc(sp.simplify)
    h = (H*g).applyfunc(sp.simplify)
    curvature = sp.Matrix(3, 3, lambda a, b:
        (fv(wedges[a][0], wedges[b][1]).T * H * fv(wedges[a][1], wedges[b][0])
         - fv(wedges[a][0], wedges[b][0]).T * H * fv(wedges[a][1], wedges[b][1]))[0])
    assert_matrix_zero(K-curvature)
    Fh = sp.Matrix(3, 3, lambda a, b: sum(h[c]*f(c, a, b) for c in range(3)))
    assert_matrix_zero(P-Fh)
    assert_matrix_zero(P-H.inv()-lam**2*K.inv())
    assert lam != 0 and H.det() != 0 and K.det() != 0
    six = list(combinations_with_replacement(range(3), 2))
    flatten = lambda Q: sp.Matrix([Q[a, b] for a, b in six])
    A = sp.Matrix.hstack(*[flatten(sp.Matrix(3, 3, lambda i, j: f(a, i, j)))
                          for a in range(3)], -flatten(K.inv()))
    rows = [0, 1, 2, 3]
    minor = sp.simplify(A.extract(rows, range(4)).det())
    assert minor == (-75+60*I)/1312
    solution = (A.extract(rows, range(4)).inv()
                * flatten(H.inv()).extract(rows, [0])).applyfunc(sp.simplify)
    assert solution == sp.Matrix([-I/4, 0, I, sp.Rational(225, 4096)])
    assert_matrix_zero(A*solution-flatten(H.inv()))
    return {"lambda": str(lam), "det_H": str(sp.simplify(H.det())),
            "det_K": str(sp.simplify(K.det())), "Cramer_rows": rows,
            "Cramer_minor": str(minor), "q": str(lam**2)}


def main():
    R = relations()
    ph = sp.zeros(16, 6)
    ph_data = [
        [(3, 3, 1), (0, 1, 1), (1, 0, -1)],
        [(3, 0, 1), (0, 3, -I)],
        [(3, 1, 1), (1, 3, I)],
        [(2, 0, 1), (0, 2, 1), (1, 1, -1)],
        [(2, 1, 1), (1, 2, 1)],
        [(2, 2, 1), (0, 0, 1)],
    ]
    for column, terms in enumerate(ph_data):
        for a, b, c in terms:
            ph[4*a+b, column] = c
    assert R.subs(s, 0) == ph
    # The constant pivot determinant ensures a six-plane for every s.
    relation_minor = sp.simplify(R.extract(PIVOTS, range(6)).det())
    assert relation_minor == 1
    phi, minor13, pivots13 = cyclic_top(R)
    frame = verify_center_and_odd_factor(R, phi)
    chart = verify_schur_chart(phi, frame)
    print(json.dumps({
        "field": "Q(i)[s]", "status": "PASS",
        "relation_minor": str(relation_minor),
        "top_normalization": "Phi(U,U,U,U)=1",
        "cyclic_top_max_degree": max(int(sp.degree(c, s)) for c in phi if c != 0),
        "flattening_6_minor": "(1-s^8/16)^5",
        "flattening_13_columns": list(pivots13), "flattening_13_minor": "(1-s^8/16)^3",
        "specialization_at_0": "PH(-1,-1,i), in the original six-relation order",
        "center": "Z-s(1+i)U/2",
        "odd_image_factor": "s^3 y-i s z+(1+i)t",
        "center_factor_pairing": "-2 i s",
        "odd_simple_eigenvalue": "c=-(1+i)*s*(1-s^8/16)/2",
        "odd_minimal_polynomial": "(T-c)*(T+c/3) on s*(1-s^8/16)!=0",
        "odd_eigenspaces": ["k*(Z-s*(1+i)*U/2)", "ker(s^3*y-i*s*z+(1+i)*t)"],
        "frame_determinant": "-2(1+i)s", "schur_chart_at_1": chart,
        "scope": "Exact tensor and Schur-chart identities; the companion core checker supplies the finite SR3 AS criterion at s=1."
    }, indent=2))


if __name__ == "__main__":
    main()
