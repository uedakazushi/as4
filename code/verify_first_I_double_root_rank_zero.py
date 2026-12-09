#!/usr/bin/env python3
"""Exact rank-zero reduction and original-Pfaffian exclusion.

Standard library only; no repository mathematics helper is imported.  Input
matrices are read from the preceding finite-cubic certificate and the original
fixed-projection kernel literal.  Parameter powers may be Laurent monomials in
r; the second polynomial variable is t, or ell in the outer-component check.
"""
from __future__ import annotations
import argparse
import ast
import hashlib
import itertools
import json
from fractions import Fraction as F
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PARENT = "certificates/finite_cubic_descent.json"
FAMILY = "research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json"
SOURCE_COMMIT = "8179b63253534d9bd80bb05e00447ebd1de2b05a"


class Poly(dict):
    """Sparse rational Laurent polynomials in two variables."""
    def __add__(self, other):
        other = other if isinstance(other, Poly) else const(other)
        out = Poly(self)
        for e, value in other.items():
            value += out.get(e, F(0))
            if value:
                out[e] = value
            else:
                out.pop(e, None)
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly((e, -v) for e, v in self.items())

    def __sub__(self, other):
        return self + (-other if isinstance(other, Poly) else const(-other))

    def __rsub__(self, other):
        return const(other)-self

    def __mul__(self, other):
        other = other if isinstance(other, Poly) else const(other)
        out = Poly()
        for e, a in self.items():
            for f, b in other.items():
                exponent = tuple(x+y for x, y in zip(e, f))
                value = out.get(exponent, F(0))+a*b
                if value:
                    out[exponent] = value
                else:
                    out.pop(exponent, None)
        return out

    __rmul__ = __mul__

    def shift(self, shift):
        return Poly((tuple(a+b for a, b in zip(e, shift)), v) for e, v in self.items())

    def __truediv__(self, other):
        other = other if isinstance(other, Poly) else const(other)
        if not other:
            raise ZeroDivisionError()
        if not self:
            return Poly()
        if len(other) == 1:
            e, v = next(iter(other.items()))
            return Poly((tuple(a-b for a, b in zip(f, e)), w/v) for f, w in self.items())
        ma = tuple(min(e[i] for e in self) for i in range(2))
        mb = tuple(min(e[i] for e in other) for i in range(2))
        dividend = self.shift(tuple(-a for a in ma))
        divisor = other.shift(tuple(-b for b in mb))
        exponent, coefficient = max(divisor.items())
        quotient = Poly()
        while dividend:
            e, v = max(dividend.items())
            difference = tuple(a-b for a, b in zip(e, exponent))
            if min(difference) < 0:
                raise ArithmeticError("Nonexact polynomial division")
            term = Poly({difference: v/coefficient})
            quotient = quotient+term
            dividend = dividend-term*divisor
        out = quotient.shift(tuple(a-b for a, b in zip(ma, mb)))
        if out*other != self:
            raise AssertionError("Exact division reconstruction")
        return out

    def __rtruediv__(self, other):
        return const(other)/self

    def __pow__(self, exponent):
        if exponent < 0:
            return const(1)/(self**(-exponent))
        answer, base = const(1), self
        while exponent:
            if exponent & 1:
                answer = answer*base
            base = base*base
            exponent //= 2
        return answer

    def text(self, second="t"):
        return " + ".join(str(v)+"".join("*"+name+("^"+str(k) if k != 1 else "")
                      for name, k in zip(("r", second), e) if k)
                      for e, v in sorted(self.items())) or "0"


def const(value):
    return Poly({(0, 0): F(value)}) if value else Poly()


R = Poly({(1, 0): F(1)})
T = Poly({(0, 1): F(1)})


def parse(text, variables):
    def visit(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, int):
            return const(node.value)
        if isinstance(node, ast.Name) and node.id in variables:
            return variables[node.id]
        if isinstance(node, ast.UnaryOp):
            if isinstance(node.op, ast.USub):
                return -visit(node.operand)
            if isinstance(node.op, ast.UAdd):
                return visit(node.operand)
        if isinstance(node, ast.BinOp):
            a, b = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Add):
                return a+b
            if isinstance(node.op, ast.Sub):
                return a-b
            if isinstance(node.op, ast.Mult):
                return a*b
            if isinstance(node.op, ast.Div):
                return a/b
            if isinstance(node.op, ast.Pow):
                if not b:
                    exponent = 0
                elif set(b) == {(0, 0)} and b[(0, 0)].denominator == 1:
                    exponent = int(b[(0, 0)])
                else:
                    raise ValueError("Nonintegral exponent")
                return a**exponent
        raise ValueError("Unsupported literal expression")
    return visit(ast.parse(text.replace("^", "**"), mode="eval").body)


def eq(a, b, label):
    if a != b:
        raise AssertionError(label)


def mm(a, b):
    return [[sum((x*y for x, y in zip(row, col)), const(0)) for col in zip(*b)] for row in a]


def ident(n):
    return [[const(int(i == j)) for j in range(n)] for i in range(n)]


def determinant(matrix):
    """Fraction-free determinant, including exact quotient reconstructions."""
    a = [row[:] for row in matrix]
    previous, sign, pivots = const(1), 1, []
    n = len(a)
    for k in range(n):
        row = next((i for i in range(k, n) if a[i][k]), None)
        if row is None:
            return const(0), pivots
        if row != k:
            a[k], a[row] = a[row], a[k]
            sign = -sign
        pivot = a[k][k]
        pivots.append(pivot.text())
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j] = (pivot*a[i][j]-a[i][k]*a[k][j])/previous
            a[i][k] = const(0)
        previous = pivot
    return previous*sign, pivots


def kernel_matrix(r, t):
    k = r**3
    return [
        [-2*k*t, -k*t, 2*(k-1), -k*t*t/2],
        [2/r, 2/r, const(0), -(k+1)*t/r],
        [(k+2)*t/r, (1-k)*t/r, (2-2*k-t*t)/r, -(k+1)*t*t/(2*r)],
        [(1+4*k)/r**2, 1/r**2, -k*t/r**2, -(1+2*k)*t/(2*r**2)],
        [const(1), const(1), const(0), -t/2],
        [const(0), const(0), const(0), r],
        [r, const(0), -r*t/2, r*t/2],
        [k*t, k*t/2, -k, 1+k*t*t/4],
        [-1/r, const(0), t/r, k*t/(2*r)],
        [k*t/(2*r), (k+1)*t/(2*r), (-1-k+t*t/2)/r, (1+(k-1)*t*t/4)/r],
        [-t/r**2, t/r**2, 2*(k-1+t*t)/r**2, -t*t/(2*r**2)],
        [-const(3), (1+k)/k, (1+3*k)*t/k, -(1+k)*t/(2*k)]
    ]


def original_pfaffians(family, r, t, V):
    variables = {"x": r*r+2/r, "y": 2*r+1/r**2, "t": t}
    data = family["global_kernel_numerator"]
    if len(data) != 66 or any(len(row) != 12 for row in data):
        raise AssertionError("Original kernel dimensions")
    N = [[parse(s, variables) for s in row] for row in data]
    linear = [[[] for _ in range(12)] for _ in range(12)]
    for (i, j), row in zip(itertools.combinations(range(12), 2), N):
        linear[i][j] = [sum((row[k]*V[k][a] for k in range(12)), const(0)) for a in range(2)]
        linear[j][i] = [-v for v in linear[i][j]]

    def convolution(a, b):
        out = [const(0) for _ in range(len(a)+len(b)-1)]
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i+j] = out[i+j]+x*y
        return out

    def make_pf(matrix):
        @cache
        def pf(indices):
            if not indices:
                return [const(1)]
            out = [const(0) for _ in range(len(indices)//2+1)]
            for j in range(1, len(indices)):
                term = convolution(matrix[indices[0]][indices[j]], pf(indices[1:j]+indices[j+1:]))
                sign = 1 if j % 2 else -1
                out = [a+sign*b for a, b in zip(out, term)]
            return out
        return pf
    return make_pf(linear), linear, make_pf


def verify(parent, family):
    r, t, k = R, T, R**3
    x, y = r*r+2/r, 2*r+1/r**2
    variables = {"x": x, "y": y, "t": t}
    raw = parent["alternating_pencil"]["coefficient_matrices"]
    eq((len(raw), len(raw[0]), len(raw[0][0]), len(raw[0][0][0])), (12, 5, 5, 3), "Pencil dimensions")
    pencil = [[[[parse(s, variables) for s in a] for a in row] for row in block] for block in raw]
    pairs = list(itertools.combinations(range(5), 2))

    def evaluate_at(h):
        return [[[sum((h**a*pencil[v][i][j][a] for a in range(3)), const(0))
                  for v in range(12)] for j in range(5)] for i in range(5)]

    at_r, at_s = evaluate_at(r), evaluate_at(r**-2)
    normalizers = [x/3, 2*x/3, 2*x*y/5, 2*x/5, const(F(1, 3)), y/85,
                   const(F(1, 10)), 2*y/85, const(F(1, 5)), 3*y/425]
    M = [[p/normalizers[index] for p in at_r[i][j]] for index, (i, j) in enumerate(pairs)]
    changed = [row[:] for row in M]
    for row in changed:
        row[0] = row[0]+r*t/4*row[6]
    minor_rows = [1, 0, 2, 3, 8, 4, 7, 6]
    minor_columns = [3, 1, 9, 8, 2, 10, 11, 0]
    minor, pivots = determinant([[changed[i][j] for j in minor_columns] for i in minor_rows])
    eq(minor, 2176*r**10, "Rank-eight unit minor")
    V = kernel_matrix(r, t)
    eq(mm(M, V), [[const(0)]*4 for _ in range(10)], "Explicit kernel")
    # Recover (a,b,c,z) from the original twelve coordinates, without new denominators.
    z = [const(0)]*12
    z[5] = 1/r
    a = [const(0)]*12
    a[6], a[0], a[7] = 1/r, -t/4, -t/2
    b = [-v for v in a]
    b[4] = b[4]+1
    b = [v+t*w/2 for v, w in zip(b, z)]
    c = [t*u+t*v/2+(1/k+t*t/4)*w for u, v, w in zip(a, b, z)]
    c[7] = c[7]-1/k
    recovery = [a, b, c, z]
    eq(mm(recovery, V), ident(4), "Kernel coordinate recovery")
    bad_V = [row[:] for row in V]
    bad_V[0][0] = bad_V[0][0]+1
    if mm(M, bad_V) == [[const(0)]*4 for _ in range(10)]:
        raise AssertionError("Corrupt kernel accepted")
    # Simple-root restriction, after unit diagonal congruence and (k-1) scaling.
    restricted = [[[sum((at_s[i][j][q]*V[q][a] for q in range(12)), const(0))
                    for a in range(4)] for j in range(5)] for i in range(5)]
    diag_factors = [x, const(1), const(1), y, const(1)]
    small = [[[p/((k-1)*diag_factors[i]*diag_factors[j]) for p in restricted[i][j]]
              for j in range(5)] for i in range(5)]
    G = ident(5)
    G[0][1], G[0][2], G[0][3], G[4][1] = -t/(8*r), t/(2*r*r), -const(F(57, 85))/r, const(F(-5, 6))
    eq(determinant(G)[0], const(1), "Unit congruence")
    congruent = [[[sum((G[a][i]*small[a][b][q]*G[b][j] for a in range(5) for b in range(5)), const(0))
                   for q in range(4)] for j in range(5)] for i in range(5)]
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            eq(congruent[i][j], [const(0)]*4, "Zero middle block")
    rectangular = [[congruent[i][j] for j in (1, 2, 3)] for i in (0, 4)]
    # Invertible row/column transformations, keeping denominators powers of r.
    column_scales = [3*r/2, 3*r*r/8, 5*r**4/4]
    rectangular = [[[p*column_scales[j] for p in rectangular[i][j]] for j in range(3)] for i in range(2)]
    rectangular[1] = [[p*20*r/3+q*3*t for p, q in zip(rectangular[1][j], rectangular[0][j])] for j in range(3)]
    for i in range(2):
        rectangular[i][0] = [p-q for p, q in zip(rectangular[i][0], rectangular[i][1])]
        rectangular[i][2] = [p/(2*k) for p in rectangular[i][2]]
    rectangular[1] = [[p*k/2 for p in a] for a in rectangular[1]]
    expected_rectangular = [
        [[const(1), const(0), const(0), const(0)], [const(0), const(1), const(0), const(0)], [const(0), const(0), const(1), const(0)]],
        [[const(0), const(0), 2*(k-1), const(0)],
         [const(0), (k-1)*t, 4-t*t, (k-1)*(4-t*t)/2],
         [-2*(k-1), const(0), 2*(k-1)*t, const(0)]]]
    eq(rectangular, expected_rectangular, "Canonical two-by-three matrix")
    # Central plane a=c=0, with free (b,z): the original principal Pfaffian is zero.
    central = [[row[1], row[3]] for row in V]
    pf_central, _, _ = original_pfaffians(family, r, t, central)
    eq(pf_central(tuple(range(6))), [const(0)]*4, "Principal Pfaffian on central plane")
    # Outer plane over the faithfully flat etale root algebra: t=ell+ell^-1.
    ell = T
    t_outer = ell+1/ell
    K, L, H = r**3, ell*ell-1, ell*ell-r**3
    scale = (K-1)*L
    outer_parameters = [[scale, const(0)], [const(0), scale],
                        [ell*scale, const(0)], [-2*ell*L, -2*ell*(K-1)]]
    outer_V = mm(kernel_matrix(r, t_outer), outer_parameters)
    pf, original_linear, make_pf = original_pfaffians(family, r, t_outer, outer_V)
    P0 = pf(tuple(range(6)))
    F1 = pf(tuple(range(6))+(7, 10))
    F2 = pf(tuple(range(6))+(6, 7))
    pscalar = r**-3*ell**-2*(K-1)**3*L**4*H**3
    f1scalar = -2*r**-4*ell**-1*(K-1)**4*L**5*H**3
    u = r**-2*ell**-2*(K-1)**2*L**5*H**3
    eq(P0, [pscalar*L, -4*pscalar, const(0), const(0)], "Original P factorization")
    eq(F1, [f1scalar*L, 2*(K-1)*f1scalar, const(0), const(0), const(0)], "Original F1 factorization")
    eq(F2, [-u*(K*K+7)*L*L/2, u*(K-1)*(K-9)*L, -4*u*(K-1)**2, const(0), const(0)], "Original F2 factorization")
    remainder = [F2[i]+r**4*L*L/2*(P0[i] if i < 4 else const(0)) for i in range(5)]
    eq(remainder, [-u*(K+7)*L*L/2, -u*(K-1)*(K+9)*L, -4*u*(K-1)**2, const(0), const(0)], "Unit-ideal identity")
    # The same right side is -u*A^2*(L*A+2(K-1)B)*((K+7)L*A/2+2(K-1)B).
    # Reject an altered original fixed-projection entry, not merely a changed output.
    altered = [[a[:] for a in row] for row in original_linear]
    altered[0][1] = [p+q for p, q in zip(altered[0][1], outer_V[0])]
    altered[1][0] = [-p for p in altered[0][1]]
    if make_pf(altered)(tuple(range(6))) == P0:
        raise AssertionError("Corrupt original-kernel coefficient accepted")
    return {
        "schema_version": 1,
        "status": "PASS_DOUBLE_ROOT_RANK_ZERO_AND_SELECTED_P_CHART_EXCLUSION",
        "rank_domain": "QQ[r,r^-1,t,((r^3+2)*(2*r^3+1))^-1]",
        "exclusion_domain": "QQ[r,r^-1,t,((r^3+2)*(2*r^3+1)*(r^3-1)*(t^2-4))^-1]",
        "parameter_substitution": {"x": "r^2+2/r", "y": "2*r+r^-2", "s": "r^-2", "kappa": "r^3"},
        "rank_zero": {"upper_triangle_order_zero_based": [list(p) for p in pairs],
                      "row_normalizers": [p.text() for p in normalizers],
                      "normalized_matrix": [[p.text() for p in row] for row in M],
                      "rank": 8, "kernel_rank": 4,
                      "minor_column_operation": "column0 <- column0+(r*t/4)*column6",
                      "minor_rows_zero_based": minor_rows, "minor_columns_zero_based": minor_columns,
                      "minor_determinant": minor.text(), "fraction_free_pivots": pivots,
                      "kernel_parameter_order": ["a", "b", "c", "z"],
                      "kernel_matrix": [[p.text() for p in row] for row in V],
                      "coordinate_recovery": [[p.text() for p in row] for row in recovery],
                      "extra_parameter_denominators": []},
        "simple_root": {"unit_diagonal_congruence": "diag(x^-1,1,1,y^-1,1)",
                        "common_factor_removed": "kappa-1", "unit_congruence": [[p.text() for p in row] for row in G],
                        "zero_middle_indices_zero_based": [1, 2, 3],
                        "cleared_two_by_three": [[[p.text() for p in a] for a in row] for row in rectangular],
                        "new_coordinate": "d=(4-t^2)*z/4+t*b/2+(4-t^2)*c/(2*(kappa-1))",
                        "canonical_matrix": [["a", "b", "c"], ["c", "d", "-a+t*c"]],
                        "canonical_ideal": ["a*d-b*c", "a^2-t*a*c+c^2", "a*b-t*b*c+c*d"],
                        "splitting": "I=(a,c) intersect (c-ell*a,d-ell*b) intersect (c-ell^-1*a,d-ell^-1*b)",
                        "etale_equation": "ell^2-t*ell+1=0"},
        "original_pfaffians": {"original_matrix": "Phi_ij=sum_k N_(i,j),k*v_k; (i,j) lexicographic, i<j",
                               "P_indices_zero_based": list(range(6)),
                               "F1_indices_zero_based": list(range(6))+[7, 10],
                               "F2_indices_zero_based": list(range(6))+[6, 7],
                               "central_P_identically_zero": True,
                               "outer_parameters": {"kappa": "r^3", "L": "ell^2-1", "H": "ell^2-kappa", "t": "ell+ell^-1",
                                                    "a": "(kappa-1)*L*A", "b": "(kappa-1)*L*B", "c": "ell*(kappa-1)*L*A",
                                                    "z": "-2*ell*L*A-2*ell*(kappa-1)*B"},
                               "P": "r^-3*ell^-2*(kappa-1)^3*L^4*H^3*A^2*(L*A-4*B)",
                               "F1": "-2*r^-4*ell^-1*(kappa-1)^4*L^5*H^3*A^3*(L*A+2*(kappa-1)*B)",
                               "U": "r^-2*ell^-2*(kappa-1)^2*L^5*H^3",
                               "F2": "U*A^2*(-(kappa^2+7)*L^2*A^2/2+(kappa-1)*(kappa-9)*L*A*B-4*(kappa-1)^2*B^2)",
                               "unit_identity": "F2+(r^4/2)*L^2*A*P=-U*A^2*(L*A+2*(kappa-1)*B)*((kappa+7)*L*A/2+2*(kappa-1)*B)",
                               "binary_coefficients_checked": 14,
                               "additional_coefficient_localizations": [],
                               "scheme_conclusion": "(Ar entries,Q15,F1,F2) becomes the unit ideal after inverting P on the stated base; descent/intersection proof is in the manuscript"},
        "negative_controls": {"kernel_V00_plus_one_rejected": True, "original_N_(0,1),0_plus_one_rejected": True},
        "limitations": ["The relation of Q15 to the new pencil depends on FINITE_CUBIC_ALTERNATING_DESCENT, whose certificate is an input.",
                        "The original cyclic-kernel derivation and global necessity of Q15 are not replayed here.",
                        "The result excludes rank0 only on the chosen original principal-Pfaffian chart, with xy!=0, kappa!=1, t^2!=4.",
                        "The rank2 stratum is the next task for this route. The loci xy=0, triple roots, t^2=4 and P=0 charts are not covered or re-audited here; consult the existing claims. No AS sufficiency or complete classification follows.",
                        "No expanded global Bezout vector is stored: the manuscript proves unit-ideal descent using explicit identities on the three exact components."]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent-certificate", type=Path, default=ROOT/PARENT)
    parser.add_argument("--family-input", type=Path, default=ROOT/FAMILY)
    parser.add_argument("--certificate", type=Path, default=ROOT/"certificates/first_I_double_root_rank_zero.json")
    parser.add_argument("--write-certificate", action="store_true")
    args = parser.parse_args()
    parent_bytes, family_bytes = args.parent_certificate.read_bytes(), args.family_input.read_bytes()
    result = verify(json.loads(parent_bytes), json.loads(family_bytes))
    result["inputs"] = {"source_commit": SOURCE_COMMIT,
                        "parent_certificate": {"path": PARENT, "sha256": hashlib.sha256(parent_bytes).hexdigest()},
                        "original_family": {"path": FAMILY, "sha256": hashlib.sha256(family_bytes).hexdigest()}}
    if args.write_certificate:
        args.certificate.parent.mkdir(parents=True, exist_ok=True)
        args.certificate.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    else:
        eq(json.loads(args.certificate.read_text(encoding="utf-8")), result, "Stored certificate differs")
    print(result["status"]+"; rank=8; kernel=4; canonical three minors; original P and two Pf8 identities exact; negative controls rejected")


if __name__ == "__main__":
    main()
