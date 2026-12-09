"""Verify the order-twenty 991 chart, its conjugates and its full Grassmann tangent."""
from math import gcd

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_order_ten_dense_components import evaluate
from verify_semisimple_order_twenty import ORB, W, indices, parameters, u


def check_conjugates():
    t_weights = (0,1,-1,2)
    # Subtract the common multidegree before normalizing the two independent rows.
    degrees = [sp.Matrix(orbit[0])-sp.ones(4,1) for orbit in ORB]
    basis = sp.Matrix.hstack(degrees[0],degrees[1])
    phases = []
    for _, _, orbit in ORB:
        word = orbit[0][0]
        phases.append(-sum(k*t_weights[axis] for k,axis in enumerate(word)))
    fixed = {j:phases[j]-phases[2] for j in (0,1)}
    final = {}
    for j in indices(991):
        assert degrees[j].dot(t_weights) == 0
        a, b = basis.gauss_jordan_solve(degrees[j])[0]
        final[j] = phases[j]-phases[2]-a*fixed[0]-b*fixed[1]
    assert final == {0:0, 1:0, 2:0, 3:3, 4:-2, 6:-1, 7:4, 8:2, 9:4}

    # Choose u=xi^4, t=xi^(2*(b-1)) for a primitive 80th root xi.
    for b in range(1,20):
        if gcd(b,20) != 1:
            continue
        exponent = 2*(b-1)
        assert all((4*(b-1)*n+exponent*(4*w-sum(t_weights)))%80 == 0
                   for n,w in zip(W,t_weights))
        for j, power in ((3,19),(4,1),(6,0),(7,18),(8,19),(9,18)):
            # The canonical parameter is s'=s/t, with exponent -1 in c6, +1 in c3.
            shift = {3:1,6:-1}.get(j,0)
            assert (4*(b-1)*power+exponent*(final[j]-shift))%80 == 0


def check_tangent():
    field = sp.QQ.alg_field_from_poly(sp.Poly(sp.cyclotomic_poly(20,u),u), "u")
    entries = {}
    for j, formula in parameters(991).items():
        coefficient = evaluate({sp.Symbol("s"):2},formula,field)
        for (a,b,c,d), phase in ORB[j][2]:
            entries[4*c+d,4*a+b] = coefficient*field.unit**(phase//2)
    top = DomainMatrix.from_dok(entries, (16,16), field)
    pivots = top.rref()[1]
    assert len(pivots) == 6
    assert theta_ranks(top.extract(range(16),pivots)) == (44,44)


if __name__ == "__main__":
    check_conjugates()
    check_tangent()
    print("PASS: order-twenty 991 conjugates at all parameters and exact ranks (44,44).")
