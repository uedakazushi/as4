"""Exact graph-quotient growth and specialization checks for the cyclic secant pencil."""
from flint import fmpq
import sympy as sp


def relations(fixed):
    rows = [dict() for _ in range(7)]
    for i in range(4):
        for j in range(4):
            degree = i+j if fixed else i+3-j
            rows[degree][i, j] = (-1)**j if fixed else 1
    rows.append({(0, 1): 1, (1, 0): 1} if fixed else {(0, 0): 1})
    return rows


def add(row, j, amount):
    val = row.get(j, 0)+amount
    if val:
        row[j] = val
    else:
        row.pop(j, None)


def advance(dim, prev, images, rels):
    pivots = {}
    for prefix in range(prev):
        for rel in rels:
            row = {}
            for (i, j), c in rel.items():
                for k, value in images[4*prefix+i].items():
                    add(row, 4*k+j, c*value)
            while row:
                k = min(row)
                c = row[k]
                if k not in pivots:
                    pivots[k] = {p: v/c for p, v in row.items()}
                    break
                for p, v in pivots[k].items():
                    add(row, p, -c*v)
    columns = 4*dim
    outdim = columns-len(pivots)
    free = outdim
    out = [None]*columns
    for k in reversed(range(columns)):
        if k not in pivots:
            free -= 1
            out[k] = {free: fmpq(1)}
        else:
            row = {}
            for p, v in pivots[k].items():
                if p != k:
                    for j, t in out[p].items():
                        add(row, j, -v*t)
            out[k] = row
    assert free == 0
    return outdim, out


def check_nonunit_fibers():
    t, a, b, c = sp.symbols("t a b c")
    h = t - a
    e = t**3 + b*t + c
    p = h*e
    # No division by e(a): this also checks the collisions between h and e.
    assert sp.rem(e**2 - e.subs(t, a)*e, p, t) == 0
    matrix = sp.Matrix([[1+t, t**2], [t**2, 2-t**3]])
    assert (e*(matrix - matrix.subs(t, a))).applyfunc(
        lambda entry: sp.rem(entry, p, t)) == sp.zeros(2)
    # A length-two constant fiber on k[t]/(t-1)^4, with both isotropic
    # values of length two, or one value of length one on the excluded side.
    h = t-1
    p = h**4
    lam = sp.symbols("lam")
    generic = sp.Poly(h**2*(lam+h), t, domain=sp.QQ.frac_field(lam))
    assert generic.gcd(sp.Poly(p, t, domain=generic.domain)).monic().as_expr() == sp.expand(h**2)
    assert sp.rem(h**2*generic.as_expr()-1, p, t) == -1
    for diagonal, expected in ((h**2+h**3, 2), (h**3, 1)):
        matrix = sp.Matrix([[h**2, 1], [1, diagonal]])
        assert sp.gcd(p, matrix.det()) == 1
        assert [4-sp.degree(sp.gcd(p, f), t) for f in matrix.diagonal()] == [2, expected]
        coefficients = [matrix[0, 0], matrix[0, 1], matrix[1, 1]]
        span = sp.Matrix([[sp.expand(f).coeff(t, n) for f in coefficients] for n in range(4)])
        assert span.rank() == 3
        assert all(sp.degree(sp.rem(h**2*f, p, t), t) < 3 for f in coefficients)
    # At length one these two pencils respectively pass both tests and fail
    # only the second. The residue of G stays nonsingular in either case.
    x, y = sp.symbols("x y")
    first = 2*x*y
    slope = x**2+y**2
    assert sp.gcd(first, slope) == 1
    for extra, expected in ((x**2-y**2, 0), (x**2, 1)):
        assert sp.total_degree(sp.gcd(first, extra)) == expected
    print("PASS cyclic secant annihilator, coincident factors, and both nonunit fiber tests")


def quadratic_product(form, parameter, modulus):
    """Six product coordinates, in the basis 1,t,t²,t³ and two alternating lines."""
    inverse = sp.invert(parameter, modulus, parameter)
    columns = []
    for i in range(4):
        for j in range(4):
            left, row = divmod(i, 2)
            right, col = divmod(j, 2)
            weight = ((parameter, 1), (1, inverse))[left][right]
            f = sp.Poly(sp.rem(weight*form[row, col], modulus, parameter), parameter)
            alternating = (col-row) if left == right else 0
            columns.append([f.nth(n) for n in range(4)] +
                           [alternating if left == k else 0 for k in range(2)])
    return sp.Matrix(columns).T


def check_isomorphism_on_jets():
    t = sp.Symbol("t")
    source_root, target_root = 2, 1
    p, q = (t-source_root)**4, (t-target_root)**4
    h = t-source_root
    source = sp.Matrix([[h**2, 1], [1, h**2+h**3]])
    original = quadratic_product(source, t, p)
    assert original.rank() == 6
    basis = sp.Matrix([[1, 2], [1, 3]])
    unit = 1 + (t-target_root)
    for swapped in (False, True):
        target_parameter = sp.invert(t, q, t) if swapped else t
        substitution = 2*target_parameter
        assert sp.rem(p.subs(t, substitution), q, t) == 0
        target = basis.inv().T * (unit*source.subs(t, substitution)/2) * basis.inv()
        target = target.applyfunc(lambda entry: sp.rem(entry, q, t))
        block = sp.diag(2*basis, basis)
        if swapped:
            block = block[[2, 3, 0, 1], :]
        transported = quadratic_product(target, t, q)*sp.kronecker_product(block, block)
        assert transported.rank() == original.col_join(transported).rank() == 6
    print("PASS original six product coordinates under both block orders on a quadruple root")


def main():
    check_nonunit_fibers()
    check_isomorphism_on_jets()
    for fixed in (False, True):
        ds = [1, 4]
        im = [{k: fmpq(1)} for k in range(4)]
        for n in range(2, 10):
            d, im = advance(ds[-1], ds[-2], im, relations(fixed))
            ds.append(d)
        assert ds == [1, 4, 8, 13, 21, 34, 55, 89, 144, 233]
        assert ds[-1] > 220
        print("PASS", "fixed" if fixed else "nonfixed", ds)


if __name__ == "__main__":
    main()
