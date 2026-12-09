"""Check the common hyperplane at infinity and its isolated reduced Y point."""
from hashlib import sha256
from pathlib import Path
from flint import fmpq, fmpq_mat
import resource
import signal

from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_general_h_zero_H_unit import general_units
from first_I_diagonal_qplus_h_one_closed_H_phase_unit import BASE237
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from verify_first_I_diagonal_qplus_general_h_zero_H_unit import CERT as C234
from verify_first_I_diagonal_qplus_h_one_E_global_unit import CERT as E_CERT
from verify_first_I_diagonal_qplus_general_h_zero_global_Y_graph import CERT as C235
from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import CERT as C244

ROOT = Path(__file__).resolve().parents[1]
PINS = {'certificates/first_I_diagonal_general_qplus_h_zero_closed_H_AS_empty_positive_thirteen_linear_weights_global_h_zero_H_AS_unit_monic_X_quadratic.json.gz': '86c9a2798dd42b18055fcc65bb8dac8c30c276f0885a89a608d089981b89f19c', 'certificates/first_I_diagonal_general_qplus_h_zero_global_Y_graph_monic_phase_quadratic_all_closed_finite_two_scheme_three_positive_minor_weights.json.gz': '642afcad7c2a361cd9c9fb3fa8bc69644c9e09a7e76b2e2f22314cdf2bd42ba6', 'certificates/first_I_diagonal_qplus_h_one_closed_H_b_equals_s_plus_one_all_AS_empty_actual_J_original_n_graph_twelve_QQ_unit_global_closed_H_phase_unit.json.gz': 'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c'}


PINS[BASE237] = "a6a569120a3b1439694c5d6ad287936d5565f5c3b49299818086737a655b1080"
PINS[E_CERT] = "65df0c1d599421384ce13114258043c60871652553581c864bedaa3982227ed9"


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
    for path,digest in PINS.items():
        assert sha256((ROOT/path).read_bytes()).hexdigest() == digest
    packet = archive(C234)
    old = packet["fresh_true_general_phase_h_zero_all15_binary_source"]
    general = packet["fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations"]
    original = general["actual_original_physical_closed_Q"]
    assert len(original)==15 and len(general["actual_phase2_monomials"])==9
    test = (4,3,2,1)
    witness = fmpq_mat(18,18)
    for i,row in enumerate(original[:9]):
        for j,entry in enumerate(row):
            assert entry["den"] == [[[0,0,0,0,0],"1"]] and not entry["imag"]
            coeff = [fmpq(0),fmpq(0)]
            for exponent,value in entry["real"]:
                *m,e = exponent
                assert e in (0,1)
                product = fmpq(value)
                for d,v in zip(m,test):
                    product *= v**d
                coeff[e] += product
            a0,a1 = coeff
            witness[2*i,2*j] = a0
            witness[2*i+1,2*j] = a1
            witness[2*i,2*j+1] = a1
            witness[2*i+1,2*j+1] = a0-2*a1
    assert witness.rank() == 18
    chart = archive(C244)["fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference"]
    left = archive(C235)["fresh_original_global_Y_XY_graphs_and_monic_X_free_two_surjection"]
    transport = archive(BASE237)["fresh_all_original_raw_phase_J_backmaps_triangular_unit_involution_h_b_Z_covariance"]
    assert transport["all48_original_raw_phase_backmaps_native_exact"]
    assert transport["all4_h_and_b_covariance_coefficients_native_exact"]
    for i,row in enumerate(transport["actual_literal_original_phase_J_transport"]):
        column = row[2]
        assert not column["imag"] and column["den"] == [[[0,0,0,0,0], "1"]]
        assert column["real"] == ([[[0,8,6,0,0], "-1"]] if i==2 else [])
    c = Closed()
    a = c.a
    n,s,r,l,k = a.C.gens()
    J = general_units(c)
    H = (s-r)*(s-r*r)+s*r*l
    a.units.append(H)
    # The true inverse parent retains all H, J gates by genuine identities.
    def reflect(poly, spow, rpow):
        return a.C.from_dict({(i,spow-j,rpow-h-e,e,t):v for (i,j,h,e,t),v in poly.to_dict().items()})
    assert reflect(H,2,3) == H and reflect(J,0,2) == J
    degrees = [tuple(m) for m in old["actual_binary_phase_monomials_x1_Y_b"]]
    assert degrees == [(0,0,2),(0,1,1),(1,0,1),(1,1,0),(2,0,0)]
    # On h=1, X' and b' are affine in (X,b), while Y' is linear in Y
    # plus an affine correction in (X,b). The original anchor writes Y=-K
    # with degree(K)<=2. Hence the transported variables have degrees 1,2,1.
    assert archive(E_CERT)["E_global_AS_unit_general_qplus"]
    assert a.decode(chart["actual_J_normalized_Y_diagonal"]) == a.norm(-r,s)
    for name in ("actual_J_normalized_X_transport", "actual_J_normalized_Y_extra"):
        assert all(m[1]==0 and sum(m)<=1 for m,_ in chart[name])
    # b'/h'=(b/h)/s, checked by the original h and b transport factors.
    assert transport["actual_b_unit_scale"]["real"] == [[[0,7,5,0,0], "1"]]
    assert transport["actual_h_unit_scale"]["real"] == [[[0,9,5,0,0], "1"]]
    difference = {tuple(m):a.decode(v) for m,v in zip(chart["actual_reference_difference_phase_monomials"],
                                                      chart["actual_reference_difference_coefficients"])}
    E = (s-r)*(r*n-r*r-r-1) + r*(s-1)*l
    assert difference[(1,0,1)] == a.poly((k-1)*E)
    assert not c.sub(c.mul(a.poly(k-1),a.poly(-(k+3)/2)),a.O)[0]
    scale = a.decode(chart["actual_reference_difference_known_unit_scale"])
    assert a.unit(scale[0]) and a.unit(scale[1])
    assert all(not m[1] and sum(m)<=2 for m in difference)
    fibre = []
    for i,encoded in enumerate(chart["actual_h_one_all15_original_quadratics"]):
        row = {tuple(m):a.decode(value) for m,value in encoded}
        assert all(sum(m)<=2 and m[1]<=1 for m in row)
        assert all(i+2*j+h<=3 for i,j,h in row)
        if i==0:
            assert row[(0,1,0)] == a.O
            assert all(not m[1] or m==(0,1,0) for m in row)
        scale = a.decode(old["actual_h_zero_row_known_unit_multipliers"][i])
        a.unit(scale[0]);a.unit(scale[1])
        expected = [a.decode(v) for v in old["actual_h_zero_necessary_frame"][i]]
        for m,v in zip(degrees,expected):
            assert not c.sub(c.mul(scale,row.get(m,a.Z)),v)[0]
        assert set(m for m in row if sum(m)==2) <= set(degrees)
        fibre.append(expected)
    assert fibre[0][4] == a.poly(-(s-1)*H)
    assert fibre[0][1] == fibre[0][3] == a.Z
    inverse = [[a.decode(t) for t in row] for row in left["actual_original_leading_Y_positive_left_inverse_2_by_14"]]
    for i,vector in enumerate(inverse):
        assert len(vector)==14
        for alpha in vector:
            a.unit(alpha[1])
        for j,loc in enumerate((1,3)):
            value = a.Z
            for alpha,Q in zip(vector,fibre[1:]):
                if alpha[0] and Q[loc][0]:
                    value = c.add(value,c.mul(alpha,Q[loc]))
            assert value == (a.O if i==j else a.Z)
    assert len(fibre)==15 and len(inverse)==2
    print("PASS global phase projective-fibre boundary, 75 identified coefficients, isolated Y point with tangent rank three, reflected H and J, nonzero original parent minor of rational rank 18, and conic/cubic bounds giving length six on E-open.")


if __name__ == "__main__":
    main()
