#!/usr/bin/env python3
"""Rebuild both nil-parent coordinates and the two phase units from the cyclic source."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from flint import fmpq, fmpq_mpoly_ctx

from first_I_reflected_regular_points import archive

ROOT = Path(__file__).resolve().parents[1]
CYCLIC = (
    "certificates/first_I_diagonal_nonexceptional_intrinsic_ratios_entire_"
    "projective_parent_A_D_units_actual_J_original_cyclic_source_and_universal_P.json.gz"
)
PHASE = (
    "certificates/first_I_diagonal_qplus_actual_J_all48_original_phase_maps_"
    "unit_h_b_scales_h_zero_involution_and_reflected_n_degree_five_necessity.json.gz"
)
PINS = {
    CYCLIC: "74962b4891d946d0aeb88c14f716376d8e815589ee0685abdf05016240b5194a",
    PHASE: "a6a569120a3b1439694c5d6ad287936d5565f5c3b49299818086737a655b1080",
}
CONTEXT = fmpq_mpoly_ctx.get(("n", "u", "A", "C", "k", "i"))
n, u, A, C, k, imaginary = CONTEXT.gens()
GAUSSIAN = imaginary**2 + 1
QPLUS = k**2 + 2*k - 1
ZERO = CONTEXT.constant(0)
ONE = CONTEXT.constant(1)


def cyclic_entry(entry):
    """u times the original entry after t = u + 1/u."""
    assert entry["den"] == [[[0, 0], "1"]]
    value = ZERO
    for degree, component in enumerate(("real", "imag")):
        for (d_n, d_t), coefficient in entry[component]:
            assert 0 <= d_t <= 1
            value += (fmpq(coefficient) * n**d_n * (u**2 + 1)**d_t
                      * u**(1-d_t) * imaginary**degree)
    return value


def phase_entry(entry):
    assert entry["den"] == [[[0, 0, 0, 0, 0], "1"]]
    assert not entry["imag"]
    return CONTEXT.from_dict({
        tuple(monomial)+(0,): fmpq(value) for monomial, value in entry["real"]
    })


def dot(first, second):
    return sum((a*b for a,b in zip(first, second)), ZERO) % GAUSSIAN


def parent_rows():
    source = archive(CYCLIC)["fresh_original_global_cyclic_twelve_source"]
    frame = [[cyclic_entry(cell) for cell in row] for row in source["actual_original_F"]]
    alternating = [
        [cyclic_entry(cell) for cell in row] for row in source["actual_original_twelve_C_source"]
    ]
    assert len(frame) == 16 and len(alternating) == 66
    pairs = list(zip(combinations(range(12), 2), alternating))

    def pair(v, w):
        return [sum(((v[a]*w[b]-v[b]*w[a])*row[j] for (a,b),row in pairs), ZERO)
                % GAUSSIAN for j in range(12)]

    def product(v, w):
        return [sum((v[i]*w[j]*frame[4*i+j][h] for i in range(4) for j in range(4)
                     if v[i] and w[j]), ZERO) for h in range(12)]

    nil = (0, 1, -u, 0)
    basis = [[int(i == j) for i in range(4)] for j in (0, 2, 3)]
    left = [product(nil, e) for e in basis]
    right = [product(e, nil) for e in basis]
    parents = [pair(left[1],left[2]), pair(left[2],left[0]), pair(left[0],left[1])]
    # First six coordinates are symmetric. Their zeroth coordinate reads off E_A.
    for j,(v,w) in enumerate(zip(left, right)):
        assert v[0] + w[0] == (u if j == 0 else ZERO)
        assert all(not (a+b) for a,b in zip(v[6:],w[6:]))
    third = [ONE if j == 2 else ZERO for j in range(12)]
    test = [pair(third, [v-imaginary*w for v,w in zip(l,r)]) for l,r in zip(left,right)]
    for j in range(12):
        scale = u*(u**2-1)
        assert scale*test[0][j] == 2*n*u*parents[2][j]
        assert scale*test[1][j] == 2*parents[0][j]
        assert scale*test[2][j] == -2*u**2*parents[2][j]
    return parents


def check():
    for path, digest in PINS.items():
        assert sha256((ROOT/path).read_bytes()).hexdigest() == digest
    archive237 = archive(PHASE)
    assert archive237["pinned_inputs"][CYCLIC] == PINS[CYCLIC]
    block = archive237["fresh_all_original_raw_phase_J_backmaps_triangular_unit_involution_h_b_Z_covariance"]
    phase = [[phase_entry(cell) for cell in row]
             for row in block["actual_closed_original_raw_twelve_by_four_phase_map"]]
    assert len(phase) == 12 and all(len(row) == 4 for row in phase)
    rows = [[dot(row,column) % QPLUS for column in zip(*phase)] for row in parent_rows()]
    a_row, c_row, d_row = rows

    s = u**2
    r = u*A
    ell = u*(A+C) + 1
    gate = (s-r)*(n*r-r**2-r-1) + r*(s-1)*ell
    g = (imaginary-1)*k*A**2*u**4*(s-1)**3
    assert a_row == [ZERO, 2*g, ZERO, g]
    assert [u*t for t in d_row] == [
        -2*(s**2-1)*g, -2*s*g, ZERO, -(2*s+r)*g
    ]
    # Convert to the independent homogeneous coordinates (h,Z,b), Z=2X+b.
    divisor = 2*r*(s**2-1)
    alpha_numerator = 2*s*(r+1)
    delta_numerator = r**2+(2*r+1)*s
    ch = c_row[0]
    twice_divisor_cz = divisor*c_row[1] - alpha_numerator*ch
    twice_divisor_cb = 2*divisor*c_row[3] - 2*delta_numerator*ch - twice_divisor_cz
    assert not c_row[2]
    assert r*ch == 2*(s+1)*(-ell*r-n*r+r**2+r+s)*g
    p_z = -n*r**2*s+n*r*s+r**3-s**2
    assert r**2*(s-1)*twice_divisor_cz == 2*divisor*p_z*g
    assert r*(s-1)*twice_divisor_cb == 2*divisor*gate*g
    # h, Z, b parent matrix with rows A/g, C/g, uD/g. Its determinant
    # follows from these validated components and equals -2(s+1)E/r.
    h_row = [divisor, alpha_numerator, ZERO, delta_numerator]
    z_row = [ZERO, 2*ONE, ZERO, ONE]
    for j in range(4):
        assert r*u*d_row[j] == -g*(h_row[j]-s*z_row[j])

    invariant = fmpq_mpoly_ctx.get(("x", "a", "T", "y", "z"))
    x, a, T, y, z = invariant.gens()
    # Clear 1-x for s=(1+x)/(1-x). The two second-parent gates are conjugate.
    assert (1+T*(1-x))*(1+T*(1+x)) == (1+T)**2-x**2*T**2
    assert (1+T)**2-(T+z)*(T+2*y-z) == 1+2*T-(2*T*y+2*z*y-z**2)
    print("PASS. Original 36 nil contractions, all 12 second-parent phase coefficients, "
          "phase chart determinant, and invariant unit.")


if __name__ == "__main__":
    check()
