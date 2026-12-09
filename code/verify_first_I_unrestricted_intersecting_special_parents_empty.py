"""Exclude all special first parents on the intersecting-plane locus, at k²+1 nonzero."""
import resource
import signal
from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_ex283_common_line_exceptional_parents import one_chart, necessary_rows, identity, BASE, K, U as old_u, strip
from verify_first_I_unrestricted_double_parent_E_empty import original
from verify_first_I_unrestricted_final_phase_rank import RING as Old
R = fmpq_mpoly_ctx.get(('U', 'T', 'k'))
U, T, k = R.gens()
one, zero = (R.constant(1), R.constant(0))

def check_component(curve, factor_index, boundary, incidence, native_rows):
    P, Q = (-(k ** 3 + 3 * k), k * k + 1) if curve == 0 else (2 * (k ** 3 - 1), (k + 1) * (k * k + 1))
    if curve == 0:
        first, second = (k ** 3 + k * k + 2 * k * T + k + 1, 2 * k ** 3 * T * T - k ** 3 + 2 * k * k * T + k * k + 2 * k * T * T - 2 * k * T + k - 1)
    else:
        first, second = (k ** 3 - 2 * k * k * T + k * k - k - 2 * T - 1, k ** 3 * T - k ** 3 - 2 * k * k * T * T + k * k - k * T - k + 1)
    f = second if factor_index else first
    degree = f.degrees()[1]

    def coeff(h, i, j):
        return R.from_dict({m[:i] + (0,) + m[i + 1:]: a for m, a in h.to_dict().items() if m[i] == j})
    V = coeff(f, 1, degree)
    modulus_u = U * U - P * U + Q * Q
    modulus_t = sum((coeff(f, 1, j) * T ** j * V ** (degree - j) for j in range(degree + 1)), zero) // V

    # U=Qu and T=Vt satisfy monic equations, including at every admissible specialization.
    def red(h):
        return h % modulus_u % modulus_t

    def times(a, b):
        return red(a * b)

    class FractionElement:
        """A fraction in the two monic quotients, with a denominator nonzero at every candidate."""

        def __init__(self, n, d=one):
            n, d = (red(n), red(d))
            assert d
            g = n.gcd(d)
            self.n = n // g
            self.d = d // g

        def __add__(a, b):
            if not isinstance(b, FractionElement):
                b = FractionElement(one * b)
            return FractionElement(times(a.n, b.d) + times(b.n, a.d), times(a.d, b.d))
        __radd__ = __add__

        def __neg__(a):
            return FractionElement(-a.n, a.d)

        def __sub__(a, b):
            return a + -b

        def __rsub__(a, b):
            return -a + b

        def __mul__(a, b):
            if not isinstance(b, FractionElement):
                b = FractionElement(one * b)
            return FractionElement(times(a.n, b.n), times(a.d, b.d))
        __rmul__ = __mul__

        def __truediv__(a, b):
            if not isinstance(b, FractionElement):
                b = FractionElement(one * b)
            return FractionElement(times(a.n, b.d), times(a.d, b.n))

        def __pow__(a, i):
            if i == 0:
                return FractionElement(one)
            if i == 1:
                return a
            t = a ** (i // 2)
            return t * t * (a if i % 2 else FractionElement(one))
    u, t, k_value = (FractionElement(U, Q), FractionElement(T, V), FractionElement(k))

    def evaluate(h, coords):
        weights = tuple((max(0, j) for j in h.degrees()))

        def power(z, i):
            value = one
            p = z
            while i:
                if i % 2:
                    value = times(value, p)
                p = times(p, p)
                i //= 2
            return value
        powers = [[times(power(val.n, j), power(val.d, size - j)) for j in range(size + 1)] for val, size in zip(coords, weights)]

        def term(m):
            w = one
            for d, i in zip(powers, m):
                w = times(w, d[i])
            return w
        out = sum((c * term(m) for m, c in h.to_dict().items()), zero)
        den = one
        for v, i in zip(coords, weights):
            den = times(den, power(v.d, i))
        return FractionElement(out, den)

    def norm(h):
        a, b = (coeff(h, 0, 0), coeff(h, 0, 1))
        w = red(a * a + P * a * b + Q * Q * b * b)
        if degree == 1:
            return w
        a, b = (coeff(w, 1, 0), coeff(w, 1, 1))
        return a * a - coeff(modulus_t, 1, 1) * a * b + coeff(modulus_t, 1, 0) * b * b
    # The first row is affine in e, with a nonzero constant term on the actual t roots.
    coordinates = [u, FractionElement(one), k_value, t]
    const = evaluate(incidence[0].subs({'A': 0}), coordinates)
    slope = evaluate(incidence[0].derivative(1), coordinates)
    e_value = -const / slope
    eta = -(k_value ** 3 * u - k_value ** 2 * u ** 2 * t + k_value ** 2 * u - k_value ** 2 * t + 2 * k_value * u * t ** 2 - k_value * u + u ** 2 * t - u + t) / (t * (k_value + 1) ** 2)
    n_value = (eta * e_value / (u - 1) + u ** 2 + u + 1) / u
    C_value = (e_value - n_value * (u - 1) - u + 1) / (u * u - 1)
    z = evaluate(incidence[1], [u, e_value, k_value, t])
    # The numerator norm of the remaining incidence is a univariate necessary polynomial.
    initial_norm = norm(z.n)
    s = u * u
    x0 = -(s * (u + 1) + u * (u + s) * t) / (2 * u * (s * s - 1))
    x1 = (1 - t) / 2
    phases = (x0, x1, FractionElement(one), t)
    parent = [n_value, u, FractionElement(one), C_value, k_value]
    gates = [k, k - 1, k + 1, k * k + 1, k * k + 2 * k - 1]
    for trace_gate in (P, P - 2 * Q, P + 2 * Q):
        for factor, _ in trace_gate.factor()[1]:
            if factor not in gates:
                gates.append(factor)
    # Check both t factors cover the full cubic before any further restrictions.
    u0 = R.from_dict({(0, m[3], m[2]): c for m, c in boundary.to_dict().items() if m[0] == 0})
    u1 = R.from_dict({(0, m[3], m[2]): c for m, c in boundary.to_dict().items() if m[0] == 1})
    u2 = R.from_dict({(0, m[3], m[2]): c for m, c in boundary.to_dict().items() if m[0] == 2})
    assert u0 == u2 and boundary.degrees()[0] == 2 and (boundary.degrees()[1] == 0)

    def clean(h):
        if not h:
            return h
        for gate in gates:
            while not h % gate:
                h //= gate
        return h / h.leading_coefficient()
    complement, rem = divmod(P * u2 + Q * u1, first * second)
    assert not rem and clean(complement).is_one()
    assert clean(Q).is_one() and clean(V).is_one()
    g = clean(initial_norm)
    prior_rows = []
    degrees = []
    # All norms of the 2x2 minors are necessary at true roots; strip only proven k-units.
    for idx in (0, 1, 2):
        constant_part, linear_part = (FractionElement(zero), FractionElement(zero))
        for m, h in native_rows[idx].items():
            v = evaluate(h, parent)
            for val, i in zip(phases, m):
                v *= val ** i
            if m[2]:
                linear_part += v
            else:
                constant_part += v
        for Fi, Li in prior_rows:
            h = clean(norm((Fi * linear_part - Li * constant_part).n))
            if h:
                g = g.gcd(h) if g else h
        prior_rows.append((constant_part, linear_part))
        degrees.append(int(g.degrees()[2]))
        if g.is_constant() and g:
            break
    assert g.is_one() and degrees == ([12, 0] if factor_index else [-1, 23, 0])

def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    rows = original()['fresh_all15_literal_original_Q_in_physical_beta_unit_phase']['all15_literal_original_Q_in_physical_unit_phase']
    native_rows = [{tuple(m): fmpq_mpoly(q, Old) for m, q in row['actual_x0_x1_x2_b_quadric']} for row in rows[:3]]
    native = necessary_rows()
    b, forms, _, _ = one_chart(identity, [native[i] for i in (1, 3)])
    eliminant = b.resultant(forms[0].resultant(forms[1], 1), 3)
    gates = BASE + [K ** 2 + 2 * K - 1]
    poly = strip(eliminant, gates)
    traces = ((old_u ** 2 + 1) * (K ** 2 + 1) + old_u * (K ** 3 + 3 * K), (old_u ** 2 + 1) * (K + 1) * (K ** 2 + 1) - 2 * old_u * (K ** 3 - 1))
    comparison = traces[0] * traces[1]
    assert poly / poly.leading_coefficient() == comparison / comparison.leading_coefficient()
    for curve in (0, 1):
        for component in (0, 1):
            check_component(curve, component, b, forms, native_rows)
    print('PASS. All four exceptional intersecting parents outside k²=-1 are empty; both t factors on each trace curve replayed.')
if __name__ == '__main__':
    verify()
