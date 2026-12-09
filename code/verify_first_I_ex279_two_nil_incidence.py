#!/usr/bin/env python3
"""Unrestricted second nil parent and both exact phase slopes; no k specialization."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from flint import fmpq_mpoly

from verify_first_I_ex277_other_nil_phase_units import (
    A, C, CONTEXT, CYCLIC, GAUSSIAN, ONE, PINS, ROOT, ZERO, archive,
    cyclic_entry, dot, imaginary, k, n, parent_rows, u,
)

PHYSICAL = (
    "certificates/first_I_diagonal_global_nonexceptional_parent_physical_beta_AS_unit_"
    "all15_original_Q_main_P_beta_square_linear_affine_three_phase_qplus_closed_units.json.gz"
)
PHYSICAL_HASH = "edad38f6403bb1ab1641cf8cd0cf8ac4263ae47a0303285b4c87bf3210419c9b"


def phase_columns():
    block = archive(PHYSICAL)["fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps"]
    return [
        [fmpq_mpoly(value,CONTEXT) for value in row]
        for row in block["actual_original_raw_twelve_phase_map_in_x0_x1_x2_b"]
    ]


def unrestricted_chart(frame):
    parent = [[dot(row,column) for column in zip(*frame)] for row in parent_rows()]
    a_row, c_row, d_row = parent
    s, r, ell = u**2, u*A, 1+u*(A+C)
    gate = (s-r)*(n*r-r**2-r-1)+r*(s-1)*ell
    base = (imaginary-1)*A**2*u**4*(s-1)**3
    g = -(k**2-1)*base/2
    assert a_row == [ZERO,2*g,ZERO,g]
    assert [u*t for t in d_row] == [-2*(s**2-1)*g,-2*s*g,ZERO,-(2*s+r)*g]
    divisor = 2*r*(s**2-1)
    alpha_n = 2*s*(r+1)
    delta_n = r**2+(2*r+1)*s
    ch = c_row[0]
    cz = divisor*c_row[1]-alpha_n*ch
    cb = 2*divisor*c_row[3]-2*delta_n*ch-cz
    assert not c_row[2]
    assert r*ch == 2*(s+1)*(-ell*r-n*r+r**2+r+s)*g
    assert r**2*(s-1)*cz == 2*divisor*(-n*r**2*s+n*r*s+r**3-s**2)*g
    assert r*(s-1)*cb == 2*divisor*base*k*gate
    for j,h in enumerate([divisor,alpha_n,ZERO,delta_n]):
        assert s*(A*d_row[j]-a_row[j]) == -g*h


def last_phase(frame):
    content = (k**2-1)*A*u*(u**2+1)*(u**2-1)**2
    physical = [-2,0,2*A**2,2*A,0,0,A,1,0,A**2,-2*A**4,-2*A**3]
    assert [row[2] for row in frame] == [content*v for v in physical]
    source = archive(CYCLIC)["fresh_original_global_cyclic_twelve_source"]
    original = [[cyclic_entry(cell) for cell in row] for row in source["actual_original_F"]]
    tensor = [[ZERO]*12 for _ in range(12)]
    for (a,b), row in zip(combinations(range(12),2), source["actual_original_twelve_C_source"]):
        tensor[a][b] = dot(physical,[cyclic_entry(cell) for cell in row])
        tensor[b][a] = -tensor[a][b]

    def column(j,reverse):
        def coord(i):
            return original[4*j+i if reverse else 4*i+j]
        v = [a-u*b for a,b in zip(coord(1),coord(2))]
        return [dot(row,v) for row in tensor]

    left, right = [[column(j,reverse) for j in (0,2,3)] for reverse in (False,True)]
    for side in (left,right):
        assert all(not entry for entry in side[1])
        assert all(not (A*a+d) for a,d in zip(side[0],side[2]))
    assert left[0][0] == (imaginary+1)*A*u**3
    assert right[0][0] == (1-imaginary)*A*u**3
    assert left[0][6] == (imaginary-1)*A*u**3/2
    assert right[0][6] == -(imaginary+1)*A*u**3/2
    assert (left[0][0]*right[0][6]-left[0][6]*right[0][0]) % GAUSSIAN == -2*imaginary*A**2*u**6


def check():
    assert sha256((ROOT/PHYSICAL).read_bytes()).hexdigest() == PHYSICAL_HASH
    assert sha256((ROOT/CYCLIC).read_bytes()).hexdigest() == PINS[CYCLIC]
    frame = phase_columns()
    unrestricted_chart(frame)
    last_phase(frame)
    print("PASS. Unrestricted k. Second-parent chart, intersection determinant, "
          "Y slopes and constant nonzero 2 by 2 minor.")


if __name__ == "__main__":
    check()
