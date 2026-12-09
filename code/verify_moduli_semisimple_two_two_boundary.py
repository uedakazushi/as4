#!/usr/bin/env python3
"""Exact boundary and relative-automorphism identities for the semisimple (2,2) table.

This checks identities in the relation matrix, not AS regularity or all-degree
Koszulness.  The original all-parameter proof supplies those properties.
Requires Python 3 and SymPy; no network or external inputs.
"""
from itertools import permutations

import sympy as sp


PIVOT = [1, 4, 3, 12, 2, 8]  # xy, yx, xq, qx, xp, px


def zero(value):
    return sp.cancel(value) == 0


def equal(left, right, label):
    difference = left - right
    values = list(difference) if isinstance(difference, sp.MatrixBase) else [difference]
    assert all(zero(v) for v in values), label


from sem22_relations import common, first_table


def uniform(rho, sigma, tau, phi, C):
    M = common(C)
    M[2, 4] = M[8, 5] = 1
    M[7, :] = sp.Matrix([[rho, sigma, 0, 0, tau, phi]])
    M[13, :] = sp.Matrix([[sigma, -rho, 0, 0, phi, -tau]])
    return M


def transformed(M, permutation, diagonal):
    N = sp.zeros(16, 6)
    for i in range(4):
        for j in range(4):
            N[4 * permutation[i] + permutation[j], :] = diagonal[i] * diagonal[j] * M[4 * i + j, :]
    return N


def aut_residual(M, permutation, diagonal):
    N = transformed(M, permutation, diagonal)
    return N - M * N[PIVOT, :]


def main():
    U, V, lam, alpha, gamma, C = sp.symbols("U V lam alpha gamma C")
    F = first_table(U, V, lam, alpha, gamma, C)
    pivot_det = sp.factor(F[[1, 4, 3, 12, 2, 7], :].det())
    equal(pivot_det + 2 * lam, 1 + lam**2 - alpha * gamma, "global six-word minor")
    F = F.subs(gamma, (1 + lam**2) / alpha)
    normalized = F * F[PIVOT, :].inv()
    equal(normalized, uniform(-U / alpha, V - U * lam / alpha, 1 / alpha, lam / alpha, C),
          "all 96 entries of the common chart")
    print("PASS: global six-word minor and the complete normalized first table")

    t, u, v, A = sp.symbols("t u v A")
    D = A * t - u**2
    I = (A * v**2 + t * (1 + t**2 - 2 * u * v)) / D
    al, ga, la = A - u**2 / t, I - v**2 / t, t - u * v / t
    equal(al * ga, 1 + la**2, "boundary source constraint")
    curve = uniform(-u / D, (A * v - t * u) / D, t / D, (t**2 - u * v) / D, C)
    first_curve = first_table(u / t, v / t, la, al, ga, C)
    equal(first_curve * first_curve[PIVOT, :].inv(), curve, "complete boundary curve")
    endpoint = uniform(1 / u, -A * v / u**2, 0, v / u, C)
    equal(curve.subs(t, 0), endpoint, "second-table endpoint")
    equal(curve[PIVOT, :], sp.eye(6), "constant rank six")
    print("PASS: all-parameter rational curve, all relation rows, regular second-table endpoint")

    rho, sigma, tau, phi = sp.symbols("rho sigma tau phi")
    Q = tau**2 + rho * sigma * tau - rho**2 * phi
    UU, VV = -rho / tau, sigma - rho * phi / tau
    equal(1 - UU * VV, Q / tau**2, "inverse chart denominator")
    tt, uu, vv = phi * tau / Q, -rho * phi / Q, phi * (sigma * tau - rho * phi) / Q
    equal(tt - uu * vv / tt, phi / tau, "inverse original lambda")
    M = uniform(rho, sigma, tau, phi, C)
    B = M.subs(tau, 0)
    identity, sigma_a, sigma_b, sigma_c = (0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)
    for eps in (1, -1):
        equal(aut_residual(B, identity, [1, eps, eps, 1]), sp.zeros(16, 6), "boundary diagonal Aut")
        equal(aut_residual(B, sigma_c, [1, eps * sp.I / phi, -eps * sp.I, -1 / phi]),
              sp.zeros(16, 6), "boundary reverse-pair Aut")
        B0 = B.subs(sigma, 0)
        equal(aut_residual(B0, sigma_a, [1, eps * C / phi, eps * C, 1 / phi]),
              sp.zeros(16, 6), "boundary internal-pair Aut")
        equal(aut_residual(B0, sigma_b, [1, eps * sp.I * C, -eps * sp.I * C, -1]),
              sp.zeros(16, 6), "boundary plane-exchange Aut")
        equal(aut_residual(M, identity, [1, eps, eps, 1]), sp.zeros(16, 6), "constant diagonal lift")
    print("PASS: both signs in every boundary automorphism row and constant diagonal lifts")

    z = sp.symbols("z0:4")
    Rc = aut_residual(M, sigma_c, z)
    equal(Rc[7, 4], -2 * tau * phi * z[1] * z[3], "first vertical obstruction")
    Rb = aut_residual(M, sigma_b, z)
    equal(Rb[7, 4], -phi * (z[0] * z[2] - z[1] * z[3]), "second obstruction: difference")
    equal(Rb[7, 5], -tau * (z[0] * z[2] + z[1] * z[3]), "second obstruction: sum")
    allowed = {identity, sigma_a, sigma_b, sigma_c}
    for permutation in permutations(range(4)):
        if {permutation[0], permutation[1]} not in ({0, 1}, {2, 3}) or permutation in allowed:
            continue
        residual = aut_residual(B, permutation, z)
        target = rho * z[1] * z[3]
        assert any(zero(x - sign * target / denominator)
                   for x in residual for sign in (1, -1) for denominator in (1, C)), permutation
    print("PASS: vertical relative-Aut obstruction and the other four permutations excluded")

    w = sp.symbols("w")
    sigw = -rho * w
    tauw = 2 * phi * w / (1 - w**2)
    delta = phi * (1 + w**2) / (1 - w**2)
    equal(delta**2, phi**2 + tauw**2, "rational square root")
    equal((rho**2 - sigw**2) * tauw + 2 * rho * sigw * phi, 0, "lifting equation")
    Mw = uniform(rho, sigw, tauw, phi, C)
    for eps in (1, -1):
        diagonal = [1, eps * C / delta, eps * C, 1 / delta]
        equal(aut_residual(Mw, sigma_a, diagonal), sp.zeros(16, 6), "full simultaneous rational Aut lift")
    equal(Mw.subs(w, 0), B.subs(sigma, 0), "Aut-lift endpoint")
    equal(sp.diff(tauw, w).subs(w, 0), 2 * phi, "nonconstant lift")
    print("PASS: rational simultaneous lift of every internal-pair boundary automorphism")

    Mzero = first_table(0, 0, lam, alpha, gamma, C)
    H1, G1 = [1, -1, 1, -1], [-1, 1, 1, 1]
    equal(transformed(Mzero, identity, H1), Mzero * sp.diag(-1, -1, -1, -1, 1, 1),
          "additional diagonal is a full-parameter automorphism")
    twist_and_change = sp.diag(*[G1[i] * G1[j] * H1[j] for i in range(4) for j in range(4)]) * Mzero
    equal(twist_and_change, Mzero * sp.diag(1, -1, 1, -1, -1, -1),
          "additional diagonal twist equals the same usual algebra up to GL4")
    print("PASS: additional zero-mixed-coefficient diagonal twist is isomorphic to the same usual table")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
