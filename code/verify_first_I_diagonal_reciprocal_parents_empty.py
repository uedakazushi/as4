"""Exclude the open Mobius reciprocal trace and conclude that Aa=1 is empty."""
from flint import nmod_poly

from verify_first_I_diagonal_mobius_reciprocal_closed_trace_empty import trace_data
from verify_first_I_diagonal_shifted_reciprocal_parents_empty import specialize_field, polynomial_w
from verify_first_I_unrestricted_reciprocal_ratio_finite import (
    t, k, D, one, trace_rows, scaled_trace_units, value_at_trace, reduce_open,
    original_data, restrict,
)


def residue_at(polynomial, prime, root):
    value = 0
    for c in reversed(polynomial.coeffs()):
        value = (value*root + int(c.p)*pow(int(c.q),-1,prime)) % prime
    return value


def verify_fibre(factor, anchor, equations, denominator, base):
    field = specialize_field(factor)
    degree = field.q.degree()
    prime,root,expected = {4:(109,87,7),10:(109,98,9),34:(107,88,9)}[degree]
    quartic_gate = k*k*D*D+2*k-D*D
    gate = quartic_gate if degree == 4 else denominator
    assert degree != 4 or quartic_gate in base
    allowed = field.sat(polynomial_w(anchor,field),polynomial_w(gate,field))
    assert len(allowed)-1 == expected
    assert residue_at(field.q,prime,root) == 0

    def specialize(coefficients):
        return nmod_poly([residue_at(c,prime,root) for c in coefficients],prime)

    # The first polynomial retains its leading coefficient, so common roots
    # cannot all escape to infinity on reduction of the homogeneous system.
    reduced = specialize(allowed)
    assert reduced.degree() == expected
    for p in equations:
        reduced = reduced.gcd(specialize(polynomial_w(p,field)))
    assert reduced.is_constant()


def main():
    coords,units,_,cubic,numerator,denominator,minor = trace_data()
    base = scaled_trace_units(units,numerator,denominator)
    base += [k*k-2*k+3,k*k+1]

    def at_trace(poly):
        return reduce_open(value_at_trace(poly,numerator,denominator),base)

    even,odd = [at_trace(q) for q in trace_rows(cubic)]
    assert not even and odd.degrees() == (0,0,18,10)
    rows,_ = original_data()
    b0,a0 = restrict(rows[10],coords)
    assert reduce_open(a0,units) == one
    native = []
    for row in rows[:2]:
        b,a = restrict(row,coords)
        native.append(reduce_open(a0*b-b0*a,units))
    equations = [at_trace(q) for q in trace_rows(minor(*native))]
    assert [q.degrees() for q in equations] == [(0,0,48,26),(0,0,48,25)]
    left,right = [odd.resultant(q,3) for q in equations]
    projection = reduce_open(left.gcd(right),base)
    factors = [h for h,_ in projection.factor()[1]]
    assert sorted(h.degrees()[2] for h in factors) == [4,10,34]
    for h in factors:
        verify_fibre(h,odd,equations,denominator,base)
    print("PASS. Open Mobius trace empty over the three fields of degrees 4, 10 and 34. Both reciprocal-parent correspondences are empty.")


if __name__ == "__main__":
    main()
