#!/usr/bin/env python3
"""Finite projection onto the original n on the general qplus closed-H AS chart."""
import gzip
import hashlib
import json
import math
import signal
from collections import Counter
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_poly

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "certificates/first_I_diagonal_qplus_closed_H_fifth_positive_parent_row_five_QQ_primitive_leading_unit_uniform_monic_n_six_all_base_parent_fibres_bounded.json.gz"
SOURCE_HASH = "096ba6ba7f859965e0861ce16d9bfa87073fbdc6acad50bf56e42e697cb3185c"
PRIME, K_RESIDUE = 65537, 4079


def sources():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_HASH
    with gzip.open(SOURCE, "rt") as stream:
        record = json.load(stream)
    formulas = record["fresh_five_parent_scalar_and_known_unit_primitive_n_leading_source"]
    ctx = fmpq_mpoly_ctx.get(("n", "s", "r", "ell", "k"))
    result = []
    for formula in formulas["actual_five_original_parent_scalar_sources"][:4]:
        terms = fmpq_mpoly(formula, ctx).to_dict()
        scale = math.lcm(*(int(c.denominator) for c in terms.values()))
        assert all(ell == 0 and h <= 1 for (_, _, _, ell, h) in terms)
        result.append({(int(n), int(s), int(r), int(h)): int(c * scale)
                       for (n, s, r, _, h), c in terms.items()})
    return result


def reciprocal_and_weights(forms):
    # Each s-coefficient of a Sylvester row has known lower r-valuation.
    # These row and column shifts give termwise lower bounds for every
    # nonzero determinant summand, without constructing that determinant.
    for i, (form, si, ri, sign) in enumerate(zip(forms, (16,16,19,16), (17,17,18,15), (-1,1,1,-1))):
        assert max(m[0] for m in form) == (5,5,6,5)[i]
        assert max(m[1] for m in form) == si and max(m[2] for m in form) == ri
        assert all(form.get((n,si-s,ri-r,k), 0) == sign*c for (n,s,r,k),c in form.items())
        if i == 3:
            continue
        degree = si + 16
        cap = 28 if i < 2 else 31
        col = [-min(cap, (3*j)//2) for j in range(degree)]
        row = []
        for poly, shifts in ((form, 16), (forms[3], si)):
            for j in range(shifts):
                row.append(min(r-col[j+s] for _,s,r,_ in poly))
        assert sum(row) + sum(col) == (150,150,180)[i]


def jet(form, s_power, s_sign, r_power, ds, dr):
    # n=1+b+b^{-1}, s=s_sign*b^s_power, r=b^r_power.
    # Return the indicated Taylor coefficient as an exact Laurent polynomial
    # in b with unreplaced actual k. No fraction-field denominator is used.
    result = Counter()
    for (n,s,r,k), c in form.items():
        if ds > s or dr > r:
            continue
        v = c * math.comb(s,ds) * math.comb(r,dr) * s_sign**(s-ds)
        shift = s_power*(s-ds) + r_power*(r-dr)
        for plus in range(n+1):
            for minus in range(n-plus+1):
                result[shift+plus-minus,k] += v*math.comb(n,plus)*math.comb(n-plus,minus)
    return {m:c for m,c in result.items() if c}


def multiply(left, right):
    terms = Counter()
    for (b,k), c in left.items():
        for (a,h), d in right.items():
            if k+h == 2:
                terms[b+a,0] += c*d
                terms[b+a,1] -= 2*c*d
            else:
                terms[b+a,k+h] += c*d
    return {m:c for m,c in terms.items() if c}


def local_intersections(forms):
    # Each point is specified by (s exponent, s sign, r exponent).
    for point, orders in (
            ((0,-1,0),(1,2,1,1)), ((0,1,0),(1,2,2,1)),
            ((1,1,0),(2,2,2,2)), ((-1,1,0),(2,2,2,2)),
            ((0,1,1),(1,1,1,1)), ((1,1,1),(2,2,2,2)),
            ((2,1,1),(2,2,2,2))):
        for form, order in zip(forms,orders):
            for ds in range(order):
                for dr in range(order-ds):
                    assert not jet(form,*point,ds,dr)
    for form in forms:
        degree = max(m[1] for m in form)
        leading = {m:c for m,c in form.items() if m[1] == degree}
        for r_power in (0, 1):
            assert jet(leading, 0, 1, r_power, 0, 0)
    point = (0,1,0)
    assert multiply(jet(forms[0],*point,1,0),jet(forms[3],*point,0,1)) == multiply(
        jet(forms[3],*point,1,0),jet(forms[0],*point,0,1))
    for point, slope in (((1,1,0),1),((-1,1,0),-1),((1,1,1),0),((2,1,1),1)):
        for form in forms:
            direction = Counter()
            for ds in range(3):
                for (b,k),c in jet(form,*point,ds,2-ds).items():
                    direction[b+slope*ds,k] += c
            assert not any(direction.values())


def interpolate(xs, ys):
    result = nmod_poly([], PRIME)
    product = nmod_poly([1], PRIME)
    for x, y in zip(xs, ys):
        residue = (y-int(result(x))) * pow(int(product(x)),-1,PRIME) % PRIME
        result += residue * product
        product *= nmod_poly([-x,1], PRIME)
    return result


def projected_determinant(forms, n_value):
    assert (K_RESIDUE**2+2*K_RESIDUE-1) % PRIME == 0
    # After the forced factors are divided out in the formal determinant,
    # at most 90 distinct traces determine each residue polynomial exactly.
    xs, values = [], [[],[],[]]
    simplified = []
    for form in forms:
        coeffs = Counter()
        for (n,s,r,k), c in form.items():
            coeffs[s,r] += c * n_value**n * K_RESIDUE**k
        simplified.append(coeffs)
    for r in range(2, PRIME):
        a = (r + pow(r,-1,PRIME)) % PRIME
        M = (r*r-(n_value-1)*r+1) % PRIME
        if a in xs or not M:
            continue
        F = []
        for coeffs, degree in zip(simplified, (16,16,19,16)):
            by_s = [0]*(degree+1)
            for (s,h), c in coeffs.items():
                by_s[s] += c*pow(r,h,PRIME)
            F.append(nmod_poly([int(c%PRIME) for c in by_s], PRIME))
        if [p.degree() for p in F] != [16,16,19,16]:
            continue
        xs.append(a)
        for i, (center, order) in enumerate(((238,14),(238,14),(269,13))):
            divisor = pow(r,center,PRIME)*pow(r-1,order,PRIME)*pow(M,11,PRIME)
            values[i].append(int(F[i].resultant(F[3]))*pow(divisor,-1,PRIME)%PRIME)
        if len(xs) == 90:
            break
    assert len(xs) == 90
    H = [interpolate(xs, row) for row in values]
    assert [p.degree() for p in H] == [88,88,89]
    decision = H[0].resultant(H[1]+H[2])
    assert decision
    return int(decision)


def check():
    signal.alarm(120)
    forms = sources()
    reciprocal_and_weights(forms)
    local_intersections(forms)
    residues = [projected_determinant(forms, n) for n in (-2, 2)]
    assert residues == [50607, 30160]
    const = {m:c for m,c in forms[3].items() if m[1] == 0}
    assert set(const) == {(0,0,15,0),(0,0,15,1)}
    assert 6687*const[0,0,15,0] == -2770*const[0,0,15,1]
    print(f"PASS finite original n; n=-2,2 excluded; determinant residues {residues}")


if __name__ == "__main__":
    check()
