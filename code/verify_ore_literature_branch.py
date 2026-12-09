"""Compare BILN A2, p=1 with A1, p=zeta by an exact Fourier basis change.

This is a local literature-branch identity check; it does not reprove any
AS regularity or moduli component theorem. Requires Python 3 and SymPy.
"""
import sympy as s

z, a, b, c = s.symbols("z a b c")


def red(value):
    return s.rem(s.expand(value), z * z + z + 1, z)


y = [s.Matrix([1, 1, 1]), s.Matrix([1, z * z, z]), s.Matrix([1, z, z * z])]
cp = c + a + b
ap = c + z * z * a + z * b
bp = c + z * a + z * z * b
old = s.zeros(9, 3)
for j in range(3):
    old[3 * j + j, j] = c
    old[3 * ((j + 1) % 3) + (j + 2) % 3, j] = a
    old[3 * ((j + 2) % 3) + (j + 1) % 3, j] = b
new = s.zeros(9, 3)
for j in range(3):
    new[:, j] = (
        s.kronecker_product(y[j], y[j]) * cp
        + s.kronecker_product(y[(j + 1) % 3], y[(j + 2) % 3]) * ap
        + s.kronecker_product(y[(j + 2) % 3], y[(j + 1) % 3]) * bp
    )
change = 3 * s.Matrix([[1, 1, 1], [1, z, z * z], [1, z * z, z]])
assert all(red(t) == 0 for t in new - old * change)
assert red(change.det()) == -81 * (2 * z + 1)
cycle = s.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
basis = s.Matrix.hstack(*y)
assert all(red(t) == 0 for t in cycle * basis - basis * s.diag(1, z, z * z))
parameter_change = s.Matrix([[s.diff(t, x) for x in (a, b, c)] for t in (ap, bp, cp)])
assert red(parameter_change.det()) == 3 * (2 * z + 1)
print("PASS: 27 relation coefficients, cyclic action, and invertible parameter change")
