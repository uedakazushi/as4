"""Five-edge weighted limits and the centered ten-arrow chart over exact function fields."""
import sympy as sp

from exact_gaussian_hilbert import Gaussian, GaussianField
from verify_scalar_minus_zero_simple_five_six_binary import check_native
from verify_scalar_minus_zero_simple_four_binary_curves import (
    AUX, CONIC, DEN, OPEN_R, QUARTIC, R, check_algebra, core_coefficients, numerator,
)
from verify_scalar_minus_zero_simple_one_binary import (
    ARROWS, EDGES, FractionField, Q, U, Z, arrow, native_blocks, run_singular, strip_units,
)

V = sp.Symbol('v')


class CyclotomicEight:
    """Q(v)[i][r], using r^2=i and the existing quadratic-extension arithmetic."""

    def __init__(self):
        self.base = GaussianField([V])
        self.radicand = Gaussian(self.base, self.base.base.zero, self.base.base.one)
        self.zero = Gaussian(self, self.base.zero, self.base.zero)
        self.one = Gaussian(self, self.base.one, self.base.zero)

    def __call__(self, value):
        if isinstance(value, Gaussian) and value.K is self:
            return value
        return Gaussian(self, self.base(value), self.base.zero)

    def from_sympy(self, expr):
        def as_element(poly):
            remainder = sp.Poly(sp.rem(poly, QUARTIC, R), R)
            coefficients = [self.base.base.from_sympy(remainder.nth(j)) for j in range(4)]
            even = Gaussian(self.base, coefficients[0], coefficients[2])
            odd = Gaussian(self.base, coefficients[1], coefficients[3])
            return Gaussian(self, even, odd)
        num, den = sp.cancel(expr).as_numer_denom()
        return as_element(num)/as_element(den)


def five_edges():
    names, gram, mixed, curve = native_blocks(CONIC)
    base = core_coefficients()
    r_open = set(OPEN_R)
    for forward in (True, False):
        source, target = ((0, 1), (2, 3)) if forward else ((2, 3), (0, 1))
        extra_u = U[EDGES.index(source)]
        cross = [arrow((i, j)) for i in source for j in target]
        fixed = {sp.Symbol(n): 0 for n in names}
        fixed.update(base)
        fixed[extra_u] = V
        fixed.update(dict(zip(cross, [1]+cross[1:])))
        flat = gram.xreplace(fixed)*mixed.inv().T*curve.xreplace(fixed)-mixed
        factors = {V, *r_open, *cross[1:]}
        equations = [strip_units(f, factors) for f in flat if f]
        values = (1, -R-1/R, (R-1/R)/2, R**2) if forward else (1, V, R**2/DEN, V/DEN)
        targets = ([QUARTIC] if forward else []) + [numerator(a-b) for a, b in zip(cross[1:], values[1:])]
        run_singular(cross[1:]+[V, R, AUX], equations+[AUX*sp.prod(factors)-1], targets)
        params = base | {extra_u: V} | dict(zip(cross, values))
        if forward:
            field = CyclotomicEight()

            def zero_test(expr):
                num, den = sp.cancel(expr).as_numer_denom()
                assert sp.rem(den, QUARTIC, R) != 0
                return sp.rem(num, QUARTIC, R)

            check_algebra(CONIC, params, field, field.from_sympy, zero_test, [1, 4, 10, 20, 35, 59])
            # The same chart without the cross arrows is normalized to u01=1.
            check_algebra(CONIC, base | {U[0]: 1}, field, field.from_sympy, zero_test, [1, 4, 10, 20, 35, 59])
        else:
            field = FractionField([R, V])
            check_algebra(CONIC, params, field, field.from_sympy, sp.cancel, [1, 4, 10, 20, 37])


def centered_ten_values(sign):
    z, b, h, j = Z, Z-1, Z**2+(Z-1)**2, 2*Z-1
    i = sign*sp.I
    q1, q2 = i*z*z/b, i*b*b/z
    ternary = {(0, 1): 1, (0, 2): 1, (0, 3): 1, (1, 0): z*b*h*h/j**2,
               (1, 2): q1*h/j, (1, 3): -q2*h/j, (2, 0): -b*b*h/z**2,
               (2, 1): i*j/b, (3, 0): -z*z*h/b**2, (3, 1): -i*j/z}
    binary = [1, 1, 1, -h*h*b**4/(z*j)**2, -h*h*z**4/(b*j)**2, -h*j*j/(z*b)**2]
    return dict(zip(Q, (q1+q2, q1, q2))) | dict(zip(U, binary)) | {arrow(e): v for e, v in ternary.items()}


def centered_ten():
    roots = (0, 1, Z, 1-Z)
    graph = tuple(e for e in ARROWS if set(e) != {2, 3})
    targets = [Z**2*Q[2]**2+(Z-1)**4]
    targets.extend(v-sp.sympify(expr).xreplace({sp.I: Q[2]*Z/(Z-1)**2})
                   for v, expr in centered_ten_values(1).items() if v != Q[2])
    check_native(roots, 63, graph, forest_targets=targets)
    for sign in (1, -1):
        field = GaussianField([Z])
        check_algebra(roots, centered_ten_values(sign), field, field.from_sympy, sp.cancel, [1, 4, 10, 20, 37])


if __name__ == '__main__':
    five_edges()
    centered_ten()
    print('PASS: all two-cycle five-edge extensions in the two sparse charts and both centered ten-arrow curves')
