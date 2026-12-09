#!/usr/bin/env python3
"""Exclude fixed points of the generator reflection in the nonexceptional diagonal chart."""
import gzip
import hashlib
import json
from itertools import combinations

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_gdim280_unrestricted_parent import NATIVE, ROOT, SOURCE, source_matrix

n, u, A, C, k = NATIVE.gens()
zero, one = NATIVE.constant(0), NATIVE.constant(1)
r = u*A
qminus = k*k-2*k-1
# k is nonzero at a fixed point by the exclusion of two zero intrinsic ratios.
units = [n, n-1, n+1, n-3, u, u-1, u+1, u*u+1, A, k-1, k+1, k*k+2*k-1]
reflection = ROOT / "research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json"


def primitive(p, include_k=False):
    """Remove only known units on the genuine fixed-point locus."""
    if not p:
        return p
    for gate in (units+[k] if include_k else units):
        while not p % gate:
            p //= gate
    return p / p.leading_coefficient()


def fixed_rows():
    assert hashlib.sha256(reflection.read_bytes()).hexdigest() == "4051b5db8ac70438b70302352a6606ebd914a0efd3d60008449c58a91f0ab165"
    small = fmpq_mpoly_ctx.get(("x", "y", "t"))
    T = json.loads(reflection.read_text())["reflection_T"]
    with gzip.open(ROOT / SOURCE, "rt") as stream:
        packet = json.load(stream)
    chart = packet["fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps"]
    R = [[fmpq_mpoly(p, NATIVE) for p in row]
         for row in chart["actual_original_raw_twelve_phase_map_in_x0_x1_x2_b"]]
    directions = [[row[2] for row in R], [row[3]-row[1] for row in R]]

    def reflected_row(i):
        row = []
        for j, p in enumerate(T[i]):
            coeff = zero
            for (a,b,t), value in fmpq_mpoly(p, small).to_dict().items():
                assert t <= 1
                coeff += value*n**(a+b)*(u*u+1)**t*u**(1-t)
            row.append(coeff-u*(i==j))
        return [sum((a*b for a,b in zip(row, v)), zero) for v in directions]

    pivot, constant = reflected_row(2)
    assert primitive(pivot) == one

    def eliminate(row):
        linear, offset = row
        return primitive(pivot*offset - constant*linear)

    # source_matrix checks the physical source hash and all nine monomials.
    Q = source_matrix()[10]
    rows = [eliminate(reflected_row(i)) for i in (1,9,3)]
    rows.append(eliminate((Q[1]-Q[3],Q[0]-Q[2]+Q[4])))
    gamma = packet["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    coeff = [fmpq_mpoly(p,NATIVE) for p in gamma["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]]
    return rows, eliminate((coeff[2], coeff[3]-coeff[1]))


def common_point(p):
    """Evaluate at n=(r²+r+1)/r, C=-(r+1)/u with a unit common denominator."""
    d = max(i+j for (i,_,_,j,_) in p.monoms())
    return sum((a*(r*r+r+1)**i*(-A*(r+1))**j*r**(d-i-j)*u**b*A**c*k**e
                for (i,b,c,j,e),a in p.to_dict().items()), zero)


def at_r_one(p):
    d = p.degrees()[2]
    return sum((a*u**(b+d-h)*k**e for (_,b,h,_,e),a in p.to_dict().items()), zero)


def verify():
    polys, gamma = fixed_rows()
    assert gamma and not common_point(gamma)
    coefficients = []
    for p in polys:
        assert all(i+j<=1 for i,_,_,j,_ in p.monoms()) and not common_point(p)
        coefficients.append((p.derivative(0), p.derivative(3)))
    minors = [primitive(a*d-b*c) for (a,b),(c,d) in combinations(coefficients,2)]
    assert minors[0] == k*(r-1)*qminus and primitive(at_r_one(minors[2]), True) == one
    # At qminus=0 all four specialized minors listed in the proof are necessary.
    L = 5*r*r*k+2*r*r+u*u*k-A*A*k-5*k-2
    for index, expected in zip((1,2,3,4), ((r-1)*L,(r+1)*L,(r-1)*(A*A-1),(r+1)*(A*A-1))):
        assert primitive(minors[index] % qminus, True) == primitive(expected, True)
    for a in (one,-one):
        assert L.compose(n,u,a,C,k) == (u*u-1)*(6*k+2)
    assert qminus.compose(n,u,A,C,-one/3) == -2*one/9
    print("PASS: reflection fixed locus empty; four native affine rows of rank two force the main Pfaffian to vanish.")


if __name__ == "__main__":
    verify()
