#!/usr/bin/env python3
"""Exact finite-cubic descent of the original Form-I Q15 pencil.

Python standard library only.  No repository mathematics helper is imported.
The default inputs are immutable pre-existing literals, not regenerated matrices.
Run from any directory.  --write-certificate replaces only the specified output.
Input hashes identify exact file bytes, including every trailing newline.
An input-identity mismatch remains a failure even when all mathematics agrees.
"""
from __future__ import annotations
import argparse
import ast
import hashlib
import json
import re
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE_COMMIT = "8179b63253534d9bd80bb05e00447ebd1de2b05a"
SYZYGY_PATH = "research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_cubic_syzygy_structure_literal.json"
QUADRICS_PATH = "research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json"
SEEDS = (0, 1, 3, 5, 7)


class Poly(dict):
    """Sparse QQ[x^{+-1},y^{+-1},t^{+-1}]; exact, no symbolic dependencies."""
    def __add__(self, other):
        if not isinstance(other, Poly):
            other = constant(other)
        out = Poly(self)
        for exponent, value in other.items():
            value = out.get(exponent, F(0)) + value
            if value:
                out[exponent] = value
            else:
                out.pop(exponent, None)
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly((exponent, -value) for exponent, value in self.items())

    def __sub__(self, other):
        return self + (-other if isinstance(other, Poly) else constant(-other))

    def __rsub__(self, other):
        return constant(other) - self

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = constant(other)
        out = Poly()
        for ea, va in self.items():
            for eb, vb in other.items():
                exponent = tuple(a + b for a, b in zip(ea, eb))
                value = out.get(exponent, F(0)) + va * vb
                if value:
                    out[exponent] = value
                else:
                    out.pop(exponent, None)
        return out

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Poly):
            other = constant(other)
        if len(other) != 1:
            raise ArithmeticError("Only a nonzero Laurent monomial may be divided out")
        eb, vb = next(iter(other.items()))
        return Poly((tuple(a-b for a, b in zip(ea, eb)), va/vb)
                    for ea, va in self.items())

    def __pow__(self, power):
        if not isinstance(power, int) or power < 0:
            raise ArithmeticError("Only nonnegative integral powers are accepted")
        value, base = constant(1), self
        while power:
            if power & 1:
                value = value * base
            base = base * base
            power //= 2
        return value

    def text(self):
        if not self:
            return "0"
        return " + ".join(str(value) + "".join(
            "*" + name + ("^" + str(e) if e != 1 else "")
            for name, e in zip(("x", "y", "t"), exponent) if e)
            for exponent, value in sorted(self.items()))

    def evaluate(self, point):
        return sum((value * point[0]**e[0] * point[1]**e[1] * point[2]**e[2]
                    for e, value in self.items()), F(0))


def constant(value):
    return Poly({(0, 0, 0): F(value)}) if value else Poly()


def parse(expression):
    def visit(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, int):
            return constant(node.value)
        if isinstance(node, ast.Name) and node.id in ("x", "y", "t"):
            index = ("x", "y", "t").index(node.id)
            return Poly({tuple(int(i == index) for i in range(3)): F(1)})
        if isinstance(node, ast.UnaryOp):
            if isinstance(node.op, ast.USub):
                return -visit(node.operand)
            if isinstance(node.op, ast.UAdd):
                return visit(node.operand)
        if isinstance(node, ast.BinOp):
            left, right = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            if isinstance(node.op, ast.Pow):
                if set(right) != {(0, 0, 0)}:
                    raise ValueError("Nonconstant exponent")
                exponent = right[(0, 0, 0)]
                if exponent.denominator != 1:
                    raise ValueError("Nonintegral exponent")
                return left ** exponent.numerator
        raise ValueError("Unsupported literal syntax: " + ast.dump(node))
    return visit(ast.parse(expression.replace("^", "**"), mode="eval").body)


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def multiply(left, right):
    return [[sum((a*b for a, b in zip(row, col)), constant(0))
             for col in zip(*right)] for row in left]


def identity(size):
    return [[constant(int(i == j)) for j in range(size)] for i in range(size)]


def require_equal(left, right, name):
    if left != right:
        raise AssertionError(name)


def invert_and_determinant(matrix):
    """Complete monomial pivoting; returns inverse, determinant, finite transcript.

    Intermediate t inverses are permitted here.  The caller separately verifies
    both inverse identities and that every *final* entry has nonnegative t degree.
    Therefore this procedure does not assume t is a unit in the theorem.
    """
    size = len(matrix)
    work = [row[:] for row in matrix]
    inverse = identity(size)
    permutation = list(range(size))
    determinant = constant(1)
    transcript = []
    for pivot_index in range(size):
        choices = [(len(work[i][j]), i, j) for i in range(pivot_index, size)
                   for j in range(pivot_index, size) if work[i][j]]
        if not choices:
            raise ArithmeticError("Singular matrix")
        terms, row_index, column_index = min(choices)
        if terms != 1:
            raise ArithmeticError("A non-monomial pivot would be needed")
        if row_index != pivot_index:
            work[pivot_index], work[row_index] = work[row_index], work[pivot_index]
            inverse[pivot_index], inverse[row_index] = inverse[row_index], inverse[pivot_index]
            determinant = -determinant
        if column_index != pivot_index:
            for row in work:
                row[pivot_index], row[column_index] = row[column_index], row[pivot_index]
            permutation[pivot_index], permutation[column_index] = permutation[column_index], permutation[pivot_index]
            determinant = -determinant
        pivot = work[pivot_index][pivot_index]
        determinant = determinant * pivot
        transcript.append({"index": pivot_index, "row_swap_with": row_index,
                           "column_swap_with": column_index, "pivot": pivot.text()})
        work[pivot_index] = [value/pivot for value in work[pivot_index]]
        inverse[pivot_index] = [value/pivot for value in inverse[pivot_index]]
        for i in range(size):
            if i == pivot_index or not work[i][pivot_index]:
                continue
            factor = work[i][pivot_index]
            work[i] = [a-factor*b for a, b in zip(work[i], work[pivot_index])]
            inverse[i] = [a-factor*b for a, b in zip(inverse[i], inverse[pivot_index])]
    out = [None]*size
    for i, original_row in enumerate(permutation):
        out[original_row] = inverse[i]
    require_equal(work, identity(size), "Gauss-Jordan result is not the identity")
    return out, determinant, transcript


def in_coefficient_ring(objects):
    """No final t denominator: ring is QQ[x,y,t,(xy)^-1]."""
    for obj in objects:
        if isinstance(obj, Poly):
            if any(exponent[2] < 0 for exponent in obj):
                return False
        elif not in_coefficient_ring(obj):
            return False
    return True


def coefficient_rows(original, corrupt=False):
    expressions = original["known_six_quadrics"] + [r["quadric"] for r in original["records"]] + [original["reflected_quadric"]]
    if len(expressions) != 15:
        raise AssertionError("Expected original Q0,...,Q14")
    pairs = [(i, j) for i in range(12) for j in range(i, 12)]
    pair_index = {pair: i for i, pair in enumerate(pairs)}
    out = []
    for expression in expressions:
        row = [constant(0) for _ in pairs]
        for term in re.findall(r"[+-]?[^+-]+", expression.replace(" ", "")):
            variables, scalar = [], []
            for factor in term.split("*"):
                sign = ""
                if factor.startswith(("+", "-")):
                    sign, factor = factor[0], factor[1:]
                match = re.fullmatch(r"v(\d+)(?:\^(\d+))?", factor)
                if match:
                    variables += [int(match[1])]*int(match[2] or "1")
                    if sign == "-":
                        scalar.append("-1")
                else:
                    scalar.append(sign+factor)
            if len(variables) != 2 or any(v < 0 or v >= 12 for v in variables):
                raise AssertionError("Input is not a quadratic form in v0,...,v11")
            i = pair_index[tuple(sorted(variables))]
            row[i] = row[i] + parse("*".join(scalar) if scalar else "1")
        out.append(row)
    if corrupt:
        out[0][0] = out[0][0] + 1
    return out, pairs


def rational_rank(matrix):
    work = [row[:] for row in matrix]
    rank = 0
    for col in range(len(work[0])):
        pivot = next((i for i in range(rank, len(work)) if work[i][col]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        value = work[rank][col]
        work[rank] = [x/value for x in work[rank]]
        for i in range(rank+1, len(work)):
            factor = work[i][col]
            if factor:
                work[i] = [a-factor*b for a, b in zip(work[i], work[rank])]
        rank += 1
        if rank == len(work):
            break
    return rank


def verify(syzygy, original):
    require_equal(syzygy["parameter_order"], ["x", "y", "t"], "Parameter order")
    require_equal(syzygy["syzygy_coefficient_order"], "Q0V0,...,Q14V11", "Syzygy order")
    pairings = [[[parse(value) for value in flat[15*i:15*(i+1)]]
                 for i in range(15)] for flat in syzygy["pairings"]]
    H0, H1, _ = pairings
    J = [[parse(value) for value in row] for row in syzygy["inverse_numerator_matrix"]]
    denominator = parse(syzygy["inverse_denominator"])
    scalar_identity = [[denominator*int(i == j) for j in range(15)] for i in range(15)]
    require_equal(multiply(H1, J), scalar_identity, "H1 J = D I")
    require_equal(multiply(J, H1), scalar_identity, "J H1 = D I")
    H_inverse = [[value/denominator for value in row] for row in J]
    R = [[2*value for value in row] for row in multiply(H0, H_inverse)]
    T = transpose(R)
    T2, x, y = multiply(T, T), parse("x"), parse("y")
    T3 = multiply(T2, T)
    require_equal([[T3[i][j]-y*T2[i][j]+x*T[i][j] for j in range(15)]
                   for i in range(15)], identity(15), "f(T)=0")
    syzygies = syzygy["syzygies"]
    if len(syzygies) != 15 or any(len(row) != 180 for row in syzygies):
        raise AssertionError("Syzygy dimensions")
    S = [[[parse(syzygies[col][row*12+k]) for col in range(15)]
          for row in range(15)] for k in range(12)]
    E = [multiply(H1, block) for block in S]
    for k, block in enumerate(E):
        require_equal(block, [[-value for value in row] for row in transpose(block)], "E alternating "+str(k))
        if any(block[i][i] for i in range(15)):
            raise AssertionError("Nonzero alternating diagonal")
        require_equal(multiply(R, block), multiply(block, T), "T self-adjoint "+str(k))
    columns = []
    for seed in SEEDS:
        columns.extend([[constant(int(i == seed)) for i in range(15)],
                        [row[seed] for row in T], [row[seed] for row in T2]])
    K = transpose(columns)
    K_inverse, determinant, transcript = invert_and_determinant(K)
    require_equal(determinant, parse("-2500/81*x^2*y^2"), "Krylov determinant")
    require_equal(multiply(K, K_inverse), identity(15), "K K^-1")
    require_equal(multiply(K_inverse, K), identity(15), "K^-1 K")
    transform = multiply(K_inverse, transpose(H_inverse))
    reverse_transform = multiply(transpose(H1), K)
    require_equal(multiply(transform, reverse_transform), identity(15), "Quadric transform inverse")
    require_equal(multiply(reverse_transform, transform), identity(15), "Inverse quadric transform")
    pencil = []
    for block in E:
        ET, ET2 = multiply(block, T), multiply(block, T2)
        pencil.append([[[x*block[i][j]-y*ET[i][j]+ET2[i][j],
                         -y*block[i][j]+ET[i][j], block[i][j]]
                        for j in SEEDS] for i in SEEDS])
    if not in_coefficient_ring([T, K, K_inverse, transform, reverse_transform, pencil]):
        raise AssertionError("A final denominator other than powers of x,y remains")
    for block in pencil:
        for i in range(5):
            for j in range(5):
                require_equal(block[i][j], [-v for v in block[j][i]], "B-valued alternation")
    powers = [[constant(1), constant(0), constant(0)],
              [constant(0), constant(1), constant(0)],
              [constant(0), constant(0), constant(1)],
              [constant(1), -x, y], [y, 1-x*y, y*y-x]]

    def bmul(left, right):
        out = [constant(0), constant(0), constant(0)]
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    out[k] = out[k] + left[i]*right[j]*powers[i+j][k]
        return out

    qrows, pairs = coefficient_rows(original)
    transformed = multiply(transform, qrows)
    pfaffians = []
    for i in range(5):
        a, b, c, d = [j for j in range(5) if j != i]
        row = []
        for k, ell in pairs:
            value = [constant(0), constant(0), constant(0)]
            for u, v in ([(k, ell)] if k == ell else [(k, ell), (ell, k)]):
                for aa, bb, cc, dd, sign in ((a, b, c, d, 1), (a, c, b, d, -1), (a, d, b, c, 1)):
                    product = bmul(pencil[u][aa][bb], pencil[v][cc][dd])
                    value = [q+sign*r for q, r in zip(value, product)]
            row.append([-v for v in value] if i % 2 else value)
        pfaffians.append(row)
    chi = [constant(0), constant(0), parse("-8/25*x*y")]
    scalar_inverse = constant(F(-25, 8))/(x*y)
    chi_inverse = [scalar_inverse*(x*x-y), scalar_inverse*(1-x*y), scalar_inverse*x]
    require_equal(bmul(chi, chi_inverse), [constant(1), constant(0), constant(0)], "chi is a unit")
    comparisons = 0
    for i in range(5):
        for monomial in range(78):
            coefficients = [transformed[3*i+j][monomial] for j in range(3)]
            require_equal(bmul(chi, coefficients), pfaffians[i][monomial], "Original Pfaffian identity %d,%d" % (i, monomial))
            comparisons += 3
    # A changed input quadric must fail the exact identity; no finite-point oracle.
    bad_rows, _ = coefficient_rows(original, corrupt=True)
    bad = multiply(transform, bad_rows)
    if all(bmul(chi, [bad[3*i+j][m] for j in range(3)]) == pfaffians[i][m]
           for i in range(5) for m in range(78)):
        raise AssertionError("Corrupted Q0 accepted")
    # A one-entry corruption of the action must fail its polynomial identity.
    bad_T = [row[:] for row in T]
    bad_T[0][0] = bad_T[0][0] + 1
    bad_T2, bad_T3 = multiply(bad_T, bad_T), multiply(multiply(bad_T, bad_T), bad_T)
    if [[bad_T3[i][j]-y*bad_T2[i][j]+x*bad_T[i][j] for j in range(15)] for i in range(15)] == identity(15):
        raise AssertionError("Corrupted T accepted")
    fiber_checks = []
    for point, repeated, simple in (((F(5), F(17, 4), F(7)), F(2), F(1, 4)),
                                    ((F(3), F(3), F(0)), F(1), None)):
        action = [[v.evaluate(point) for v in row] for row in T]
        nil = [[v-repeated*int(i == j) for j, v in enumerate(row)] for i, row in enumerate(action)]
        nil2 = [[sum(a*b for a, b in zip(row, col)) for col in zip(*nil)] for row in nil]
        record = {"point": list(map(str, point)), "repeated_root": str(repeated),
                  "rank_T_minus_root": rational_rank(nil), "rank_square": rational_rank(nil2),
                  "K_determinant": str(determinant.evaluate(point))}
        if simple is not None:
            record["simple_root"] = str(simple)
            record["rank_T_minus_simple"] = rational_rank([[v-simple*int(i == j) for j, v in enumerate(row)] for i, row in enumerate(action)])
        require_equal((record["rank_T_minus_root"], record["rank_square"]), (10, 5), "Repeated-root Jordan ranks")
        fiber_checks.append(record)
    return {
        "status": "PASS_EXACT_FINITE_CUBIC_ALTERNATING_DESCENT",
        "coefficient_ring": "QQ[x,y,t,(x*y)^-1]",
        "cubic": "h^3-y*h^2+x*h-1",
        "basis": {"zero_based_seeds": list(SEEDS), "column_order": "w0,Tw0,T^2w0,...,w4,Tw4,T^2w4",
                  "determinant": determinant.text(), "inverse_verified_both_sides": True,
                  "final_t_denominators": False, "monomial_elimination": transcript},
        "operator": {"definition": "T=(2 H0 H1^-1)^T", "cubic_entries_verified": 225,
                     "inverse_pairing_entries_verified": 450, "alternating_pencil_entries_verified": 2700,
                     "self_adjoint_entries_verified": 2700},
        "pfaffian_identity": {
            "formula": "signedPf(B)_i = chi * sum_(a=0)^2 h^a (K^-1 H1^-T Q)_(3i+a)",
            "chi": "-8/25*x*y*h^2", "chi_inverse_coefficients": [p.text() for p in chi_inverse],
            "coefficient_identities_verified": comparisons,
            "quadric_order": "known_six_quadrics, records[].quadric, reflected_quadric",
            "ideal_equality": "coefficients of five signed Pfaffians generate exactly (Q0,...,Q14) over the stated ring",
            "transform_matrix": [[p.text() for p in row] for row in transform],
            "Pfaffian_coefficient_terms": sum(len(p) for row in pfaffians for a in row for p in a)},
        "alternating_pencil": {"format": "12 coefficient matrices, each 5x5 over the ordered basis (1,h,h^2)",
                               "definition": "B=sum_(k=0)^11 v_k*coefficient_matrices[k]",
                               "coefficient_matrices": [[[[p.text() for p in a] for a in row] for row in block] for block in pencil],
                               "total_terms_including_skew_duplicates": sum(len(p) for block in pencil for row in block for a in row for p in a)},
        "rational_fibers": fiber_checks,
        "negative_controls": {"Q0_v0_squared_added_one_rejected": True, "T00_added_one_rejected": True},
        "limitations": [
            "The given literals define the inputs. Their original cyclic-kernel/full-Pfaffian derivation is not replayed here.",
            "The result is an exact presentation of the commutative Q15 ideal on x*y != 0; it is not AS regularity or sufficiency.",
            "No assertion on x*y=0, closed-fiber height/flatness/Gorenstein resolution, or complete L/B necessity.",
            "Double-root jet interpretation is proved in the manuscript; no generic diagonalization is specialized.",
            "Novelty and independent external audit remain unconfirmed."]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--syzygy-input", type=Path, default=ROOT/SYZYGY_PATH)
    parser.add_argument("--quadrics-input", type=Path, default=ROOT/QUADRICS_PATH)
    parser.add_argument("--certificate", type=Path, default=ROOT/"certificates/finite_cubic_descent.json")
    parser.add_argument("--write-certificate", action="store_true")
    args = parser.parse_args()
    syzygy_bytes, quadrics_bytes = args.syzygy_input.read_bytes(), args.quadrics_input.read_bytes()
    result = verify(json.loads(syzygy_bytes), json.loads(quadrics_bytes))
    result["schema_version"] = 1
    result["inputs"] = {"source_commit": SOURCE_COMMIT,
                        "syzygy": {"path": SYZYGY_PATH, "sha256": hashlib.sha256(syzygy_bytes).hexdigest()},
                        "quadrics": {"path": QUADRICS_PATH, "sha256": hashlib.sha256(quadrics_bytes).hexdigest()}}
    if args.write_certificate:
        args.certificate.parent.mkdir(parents=True, exist_ok=True)
        args.certificate.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    else:
        saved = json.loads(args.certificate.read_text(encoding="utf-8"))
        if saved != result:
            fields = sorted(key for key in set(saved) | set(result)
                            if saved.get(key) != result.get(key))
            detail = "Saved certificate differs in: " + ", ".join(fields)
            if fields == ["inputs"]:
                detail += (". Mathematical output agrees, but exact input-byte identity does not. "
                           "Check file provenance and trailing newlines before regenerating; "
                           "this mismatch is not accepted.")
            raise AssertionError(detail)
    print(result["status"] + "; determinant=-2500*x^2*y^2/81; original coefficient identities=1170; negative controls rejected")


if __name__ == "__main__":
    main()
