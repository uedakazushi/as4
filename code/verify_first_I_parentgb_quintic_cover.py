"""Exclude every simultaneous leading exception of the two original quintics.

Run with Python and python-flint from the project root. The Sylvester tests use
ordinary rational determinants on the restriction of scalars of a rank-four
algebra. Both k conjugates and both x roots are retained throughout.
"""
from hashlib import sha256
from pathlib import Path
from time import monotonic
import gzip
import json
import resource
import signal

from flint import fmpq, fmpq_mat, fmpq_mpoly, fmpq_mpoly_ctx


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "certificates/first_I_diagonal_qplus_closed_H_fifth_positive_parent_row_five_QQ_primitive_leading_unit_uniform_monic_n_six_all_base_parent_fibres_bounded.json.gz"
ORIGINAL = fmpq_mpoly_ctx.get(("n", "s", "r", "l", "k"))
PLANE = fmpq_mpoly_ctx.get(("x", "k"))
X, K = PLANE.gens()
F = K**2 + 2*K - 1


def mod_k(poly):
    return divmod(poly, F)[1]


def pencil(row, expected_low):
    # s=x*r leaves just the two adjacent powers of r indicated here.
    slices = {}
    for (n,s,r,l,k), c in row.to_dict().items():
        assert n == l == 0 and s+r in (expected_low, expected_low+1)
        slices.setdefault(s+r, {})[s,k] = c
    return tuple(PLANE.from_dict(slices[p]) for p in (expected_low+1, expected_low))


def exception_test(equation, r_value, pencil_row, sources):
    # Work in QQ[x,k]/(f(k), E(x,k)), free over QQ on 1,k,x,x*k.
    def red(poly):
        return mod_k(divmod(poly, equation)[1])

    basis = (PLANE.constant(1), K, X, X*K)
    def multiplication_block(poly):
        columns = [red(poly*v).to_dict() for v in basis]
        return [[col.get((j//2,j%2), 0) for col in columns] for j in range(4)]

    leading, constant = pencil_row
    assert fmpq_mat(multiplication_block(leading)).det() != 0
    assert not red(leading*r_value + constant)
    powers_r = [basis[0]]
    powers_x = [basis[0]]
    for value, powers, degree in ((r_value,powers_r,24), (X,powers_x,19)):
        for _ in range(degree):
            powers.append(red(powers[-1]*value))

    coefficients = []
    for source in sources:
        rows = [PLANE.constant(0) for _ in range(6)]
        for (n,s,r,l,k), c in source.to_dict().items():
            assert not l
            rows[n] += red(c * powers_r[s+r] * powers_x[s] * K**k)
        assert not rows[5]
        coefficients.append(rows[:5])

    # The ordinary 8 by 8 Sylvester map over the rank-four algebra becomes a
    # 32 by 32 rational matrix. Rational row scaling leaves its rank unchanged.
    matrix = [[fmpq(0) for _ in range(32)] for _ in range(32)]
    for j, polynomial in enumerate(coefficients):
        for i, coeff in enumerate(polynomial):
            block = multiplication_block(coeff)
            for shift in range(4):
                for a in range(4):
                    for b in range(4):
                        matrix[4*(i+shift)+a][4*(4*j+shift)+b] = block[a][b]
    # Use exact rational LU through rank. FLINT avoids determinant growth by
    # clearing denominators internally. Full rank proves surjectivity over QQ.
    assert fmpq_mat(matrix).rank() == 32


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (1536*1024**2,1536*1024**2))
    start = monotonic()
    assert sha256(SOURCE.read_bytes()).hexdigest() == '096ba6ba7f859965e0861ce16d9bfa87073fbdc6acad50bf56e42e697cb3185c'
    with gzip.open(SOURCE, "rt") as stream:
        record = json.load(stream)["fresh_five_parent_scalar_and_known_unit_primitive_n_leading_source"]
    sources = [fmpq_mpoly(t, ORIGINAL) for t in record["actual_five_original_parent_scalar_sources"][:2]]
    leading = [fmpq_mpoly(t, ORIGINAL) for t in record["actual_primitive_parent_n_leading_coefficients"][:2]]
    scales = [fmpq_mpoly(t, ORIGINAL) for t in record["actual_known_parent_unit_removed_from_each_LC"][:2]]
    for polynomial, a, scale in zip(sources, leading, scales):
        lc = ORIGINAL.from_dict({(0,s,r,l,k):c for (d,s,r,l,k),c in polynomial.to_dict().items() if d==5})
        assert polynomial.degrees()[0] == 5 and a*scale == lc
        assert set(scale.to_dict()) == {(0,5,5,0,0)}
    plus = pencil(leading[0] + leading[1], 7)
    minus = pencil(leading[0] - leading[1], 5)
    determinant = mod_k(plus[0]*minus[1] - minus[0]*plus[1])
    e1 = X**2 + (530+396*K)*X/193 + 1
    e2 = X**2 - 2*K*X + 1
    unit = (87172 - 210452*K)/19321
    assert mod_k(unit * (87172 - 210452*(-2-K))/19321).is_constant() and mod_k(unit * (87172 - 210452*(-2-K))/19321)
    assert determinant == mod_k(unit * X**2 * (X-1)**2 * (X+1)**2 * e1 * e2)
    roots = (
        (2366115705-77374221*K)*X/848069257 + (1244348015416+623703288585*K)/163677366601,
        -(129+100*K)*X/161 + (180-160*K)/161,
    )
    for equation, value in zip((e1,e2), roots):
        exception_test(equation, value, plus, sources)
    print("PASS two original quintics, both leading coefficients never vanish together on the AS domain; rational Sylvester ranks 32,32.", round(monotonic()-start,3), "seconds")


if __name__ == "__main__":
    main()
