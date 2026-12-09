#!/usr/bin/env python3
"""Intersecting true nil parents: unrestricted k, the parent e-gate, phase bound two."""
from itertools import combinations

from verify_first_I_ex277_other_nil_phase_units import (
    A, C, CONTEXT, CYCLIC, GAUSSIAN, ONE, ZERO, archive, cyclic_entry, dot,
    imaginary, k, n, u,
)
from verify_first_I_ex279_two_nil_incidence import PHYSICAL, PHYSICAL_HASH, ROOT, PINS, phase_columns
from hashlib import sha256


def second_incidence():
    source = archive(CYCLIC)["fresh_original_global_cyclic_twelve_source"]
    frame = [[cyclic_entry(c) for c in row] for row in source["actual_original_F"]]
    cyclic = [[cyclic_entry(c) for c in row]
              for row in source["actual_original_twelve_C_source"]]
    s, r, ell = u**2, u*A, 1+u*(A+C)
    gate = (s-r)*(n*r-r**2-r-1)+r*(s-1)*ell
    denominator = r**2*(s-1)*(k**2-1)
    nil = [ZERO,ONE,-u,ZERO]
    # Coefficients of 1 and p=b/Z in the second parent, with D scaled by denominator.
    parents = [
        [A*denominator,ZERO,A*(-n*r**2*s+n*r*s+r**3-s**2)*(k**2-1),denominator],
        [ZERO,ZERO,-2*A*k*gate*r,ZERO],
    ]
    # h=0,Z=1 multiplied by 2r(s²-1); the Y coordinate cancels identically by r279.
    phase0 = [-s*(r+1),r*(s**2-1),ZERO,ZERO]
    phase1 = [-r*(r+s),-r*(s**2-1),ZERO,2*r*(s**2-1)]
    phase = [[dot(row,component) for row in phase_columns()] for component in (phase0,phase1)]
    matrices = []
    for component in phase:
        matrix = [[ZERO]*12 for _ in range(12)]
        for (i,j),row in zip(combinations(range(12),2),cyclic):
            matrix[i][j] = dot(row,component)
            matrix[j][i] = -matrix[i][j]
        matrices.append(matrix)
    words = []
    for parent in parents:
        # k'=(1-k)/(1+k) with both original multiplication orders.
        coefficients = [
            nil[i]*parent[j]*((1+k)-imaginary*(1-k))
            - parent[i]*nil[j]*((1+k)+imaginary*(1-k))
            for i in range(4) for j in range(4)
        ]
        words.append([dot(coefficients,column) for column in zip(*frame)])
    return [[dot(matrices[0][j],words[0]),
             dot(matrices[0][j],words[1])+dot(matrices[1][j],words[0]),
             dot(matrices[1][j],words[1])] for j in (0,1)]


def clear_e_zero(poly, degree):
    numerator = 1-u*A**3-n*A*(u-A)
    denominator = A*(u**2-1)
    value = ZERO
    for powers,coefficient in poly.to_dict().items():
        c_degree = powers[3]
        assert c_degree <= degree
        monomial = powers[:3]+(0,)+powers[4:]
        value += CONTEXT.from_dict({monomial:coefficient})*numerator**c_degree*denominator**(degree-c_degree)
    return value


def check():
    assert sha256((ROOT/PHYSICAL).read_bytes()).hexdigest() == PHYSICAL_HASH
    assert sha256((ROOT/CYCLIC).read_bytes()).hexdigest() == PINS[CYCLIC]
    rows = second_incidence()
    e = n*A*(u-A)+(u**2-1)*A*C+u*A**3-1
    r = u*A
    m = n*r-r**2-r-1
    N = n*r-u**2-r-A**2
    leading = 8*imaginary*(k**2-1)*(u**2+1)*k**2*(u**2-1)**3*A**5*u**8
    assert rows[0][2] == leading*e
    restricted = [[clear_e_zero(entry,i+1) for entry in row] for i,row in enumerate(rows)]
    assert not restricted[0][2] and not restricted[1][2]
    a,b = restricted
    determinant = (a[0]*b[1]-a[1]*b[0]) % GAUSSIAN
    unit = -32*k*(u**2+1)**2*(k**2-1)**3*A**9*(u**2-1)**9*u**12
    assert determinant == unit*(u-A)**2*N**2*(r-1)*m
    print("PASS. Unrestricted common-line e=0 exclusion and global phase degree at most two.")


if __name__ == "__main__":
    check()
