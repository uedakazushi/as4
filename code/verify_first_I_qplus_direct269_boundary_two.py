"""Exclude the second zero-jet divisor on the true general q-plus orbit chart."""
from hashlib import sha256
import gzip
import json
import resource
import signal

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_qplus_direct269_boundary import (
    ROOT, CERT, DIGEST, archive, invariant_equations, original_equations, remove_units,
)


def substitute_fraction(poly, index, numerator, denominator):
    """Clear the single denominator to the known degree of the polynomial."""
    ring = poly.context()
    degree = int(poly.degrees()[index])
    result = ring.constant(0)
    for exponents,scalar in poly.to_dict().items():
        power = exponents[index]
        rest = exponents[:index]+(0,)+exponents[index+1:]
        result += ring.from_dict({rest:scalar})*numerator**power*denominator**(degree-power)
    return result


def second_branch_minors(polynomials, final_ring):
    # Intermediate t=(a_old^2+theta)/(2*a_old). The final letters represent
    # T,z,omega,m_hat+1. Every step is an isomorphism on the specified units.
    ring = polynomials[0].context()
    t,a,v,m,k = ring.gens()
    one = ring.constant(1)
    before_blowup = [2*t-a,1-2*a*t+a*a,a-t,v-1,v+1,v,m,a,t-1]
    after_blowup = [t,a-1,1+a*t,2+2*a*t-a*a*t,1+(2-a)*t]
    after_inversion = [t,a-1,t+a,2*t+2*a-a*a,t+2-a]
    phase_units = [v,v-1,1-2*v]
    linear_rows = []
    for poly in polynomials:
        poly = remove_units(poly.compose(2*a*t-a*a,a,v,m,k),before_blowup)
        poly = remove_units(poly.compose(1+t,1+a*t,v,m,k),after_blowup)
        poly = remove_units(substitute_fraction(poly,0,one,t),after_inversion)
        poly = remove_units(substitute_fraction(poly,2,one,1-2*v),phase_units)
        poly = poly.compose(t,a,v,m-1,k)
        constant = poly.compose(t,a,v,m*0,k)
        coefficient,remainder = divmod(poly-constant,m)
        assert not remainder and coefficient.degrees()[3]==0
        linear_rows.append((coefficient,constant))
    # The other six equations are unnecessary for this positive identity.
    selected = [(0,1),(0,2),(1,3),(1,7),(0,6),(3,7),(0,3),(1,2),
                (0,7),(2,6),(1,6),(2,3),(3,6),(6,7),(2,7)]
    minors = []
    for i,j in selected:
        x,y = linear_rows[i]
        z,w = linear_rows[j]
        minor = remove_units((x*w-z*y)%(k*k+2*k-1),after_inversion+phase_units)
        assert minor and minor.degrees()[3]==0
        minors.append(final_ring.from_dict({g[:3]+g[4:]:c for g,c in minor.to_dict().items()}))
    return minors


def positive_identity(equations, path, target, field_equation, expected_terms, degree_bound):
    ring = target.context()
    with gzip.open(ROOT/"certificates"/path,"rt") as handle:
        proof = json.load(handle)
    assert fmpq_mpoly(proof["target"],ring) == target
    weights = [fmpq_mpoly(value,ring) for value in proof["weights"]]
    assert len(equations) == len(weights)
    products = [weight*equation for weight,equation in zip(weights,equations)]
    error = sum(products)-target
    assert not error % field_equation
    assert sum(map(len,weights)) == expected_terms
    assert max(sum(g[:-1]) for product in products for g in product.to_dict()) <= degree_bound
    assert max(max(abs(int(c.p)).bit_length(),int(c.q).bit_length())
               for product in products for c in product.coeffs()) <= 40000


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
    assert sha256((ROOT/CERT).read_bytes()).hexdigest() == DIGEST
    packet = archive(CERT)["fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference"]
    rows = packet["actual_h_one_all15_original_quadratics"]
    ring = fmpq_mpoly_ctx.get(("t","a","v","m","k"))
    final_ring = fmpq_mpoly_ctx.get(("t","a","v","k"))
    T,z,w,k = final_ring.gens()
    equations = invariant_equations(original_equations(rows,2),2,ring)
    minors = second_branch_minors(equations,final_ring)
    target = (z-1)**3*(T+z)**2*(T+2-z)*(w-1)**2*(w-z)**2
    positive_identity(minors,"first_I_qplus_direct269_boundary_two.json.gz",
                      target,k*k+2*k-1,1810,23)
    print("PASS second invariant zero-jet divisor is empty, exact fifteen-minor identity of degree at most 23.")


if __name__ == "__main__":
    main()
