"""Exclude kj=-1 globally from native matching and original physical Q1,Q2,Q10."""
from collections import defaultdict
from functools import reduce

from flint import fmpq_poly

import verify_first_I_diagonal_direct294_two_ratio_curves as ratio
import verify_first_I_strategy293_equal_ratios_empty as cayley
from exact_number_field_polynomial import NumberFieldPolynomial
from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_strategy292_equal_ratio_quadric import (
    R, n, L, l, s, r, H, k, d, one, zero, qm, units, det3, linear_row, projected_forms,
)

# In the invariant chart the slots n,s,H,d represent U,t,w,v, respectively.
U, t, w, v = n, s, H, d
invariant_units = (U, t, w, v, v-1, k, k-1, k+1)
physical_units = (
    1-U*t*t, U*(w+1)**2-4, U*(w-1)**2-4,
    U*((w-1)**2*v**3-(w+1)**2)-4*(v**3-1),
)


def specialize(p):
    """Remove the second ratio slot, setting j=2-k in the true ratio field."""
    p = p.compose(ratio.n, ratio.L, ratio.l, ratio.s, ratio.r, ratio.H,
                  ratio.k, 2-ratio.k, ratio.d) % (ratio.k**2-2*ratio.k-1)
    return R.from_dict({a[:7]+a[8:]: c for a, c in p.to_dict().items()})


def cofactor_vector():
    rows = ratio.rows()
    matrix = [linear_row(specialize(rows[i])) for i in (0, 1, 3)]
    vector = [(-1)**j*det3([row[:j]+row[j+1:] for row in matrix]) % qm for j in range(4)]
    degree = max(p.degrees()[5] for p in vector)
    vector = [cayley.root2(p, degree) for p in vector]
    common = reduce(lambda a, b: a.gcd(b), vector)
    assert cayley.strip(common, cayley.endpoint_gates) == one
    vector = [p//common for p in vector]
    assert cayley.monic(vector[3]) == r*(r-1)-H*(H-1)*d**3
    return vector


def matching_rows(vector):
    row = specialize(ratio.chart(projected_forms()[1]))
    row = cayley.root2(cayley.strip(row, units))
    bag = cayley.coeffs(row, (0, 1, 2))
    degree = max(sum(a) for a in bag)
    p0, p1, p2, den = vector
    value = sum((c*p0**a*p1**b*p2**j*den**(degree-a-b-j)
                 for (a,b,j),c in bag.items()), zero)
    even, odd = cayley.involution_parts(cayley.strip(value % qm, cayley.endpoint_gates))
    at_one = even.compose(n, L, l, s, r, H, k, one)
    assert cayley.strip(at_one, (U,t,w,k,k-1,k+1)) == one
    f, g = [cayley.strip(p % qm, invariant_units) for p in (even, odd)]
    co_g, co_f = [cayley.coeffs(p, (0,3)) for p in (g,f)]
    a, b = co_g[1,1], co_g[0,0]
    c, e, h = co_f[1,1], co_f[0,1], co_f[0,0]
    assert g == a*U*t+b and f == c*U*t+e*t+h
    return a, b, c, e, h


def physical_rows(vector):
    sources, _ = original_data()
    n_val, L_val, _, den = vector
    ell_val = L_val+(r+1)*den

    def transform(source):
        degree = max(m[0]+m[3] for m in source.monoms())
        terms = defaultdict(dict)
        for (a,b,c,e,delta,Z,Y,ex), val in source.to_dict().items():
            assert Y in (0,1)
            # Z=delta*r_2, with H here representing r_2.
            mon = (0,0,0,b,c,Z,ex,delta+Z)
            co = terms[a,e,Y]
            co[mon] = co.get(mon,0)+val
        pair = [zero,zero]
        for (a,e,Y),co in terms.items():
            part = (R.from_dict(co) % qm)*n_val**a*ell_val**e*den**(degree-a-e)
            pair[Y] = (pair[Y]+part) % qm
        common = pair[0].gcd(pair[1])
        for gate in cayley.endpoint_gates:
            while not common % gate:
                common //= gate
                pair = [p//gate for p in pair]
        return pair

    pivot = transform(sources[10])
    rows = []
    for i in (1,2):
        pair = transform(sources[i])
        value = (pair[0]*pivot[1]-pair[1]*pivot[0]) % qm
        rows.extend(cayley.involution_parts(cayley.strip(value, cayley.endpoint_gates)))
    return rows


def conjugate(p):
    return p.compose(n,L,l,s,r,H,2-k,d)


def norm(p):
    return (p*conjugate(p)) % qm


def exact_strip(p, gates):
    """Only divide by the physical embedding of each unit in Q(k)[w,v]."""
    assert p
    for gate in gates:
        den, bar = norm(gate), conjugate(gate)
        while True:
            multiple = (p*bar) % qm
            if multiple % den:
                break
            p = multiple//den
    return cayley.monic(p)


def generic_rows(affine, native):
    a,b,c,e,h = affine
    numerator = (c*b-h*a) % qm
    u_num, t_den = (-b*e) % qm, (a*e) % qm

    def substitute(p):
        coeff = cayley.coeffs(p, (0,3))
        du = max(i for i,j in coeff)
        dt = max(j for i,j in coeff)
        value = sum((co*u_num**i*numerator**(du-i+j)*t_den**(dt-j)
                     for (i,j),co in coeff.items()), zero)
        return cayley.strip(value % qm, invariant_units)

    gates = [a,b,e,numerator]+[substitute(x) for x in physical_units]
    rows = [exact_strip(substitute(p), gates) for p in native]
    return rows, gates


def univariate(p):
    return fmpq_poly([p.to_dict().get((0,0,0,0,0,0,0,i),0)
                      for i in range(p.degrees()[7]+1)])


def fiber_fields(h):
    """Represent each component of (qminus(k),h(v)) by z=v+ck."""
    for shift in (1,2,3,5,7):
        p = h.compose(n,L,l,s,r,H,k,v-shift*k) % qm
        coeff = cayley.coeffs(p, (6,))
        c0, c1 = [univariate(coeff.get((i,),zero)) for i in (0,1)]
        polynomial = univariate(norm(p))
        if polynomial.gcd(c1).degree() == 0:
            break
    else:
        raise AssertionError("separating element not found")
    for factor, exponent in polynomial.factor()[1]:
        assert exponent == 1
        modulus = factor/factor.leading_coefficient()
        field = NumberFieldPolynomial(modulus)
        kval = ((-c0)*field.iv(c1 % modulus)) % modulus
        vval = (fmpq_poly([0,1])-shift*kval) % modulus
        assert not (kval**2-2*kval-1) % modulus
        assert not univariate(h)(vval) % modulus
        yield field, kval, vval


def at_fiber(p, fiber):
    """Specialize k,v into their compositum and retain w."""
    field, kval, vval = fiber
    out = [fmpq_poly([]) for i in range(p.degrees()[5]+1)]
    powers = [fmpq_poly([1])]
    for _ in range(p.degrees()[7]):
        powers.append(powers[-1]*vval % field.q)
    for (a,b,c,e,f,deg,ki,vi),co in p.to_dict().items():
        assert (a,b,c,e,f) == (0,0,0,0,0) and ki in (0,1)
        out[deg] += co*powers[vi]*(kval if ki else 1)
    return field.trim([q % field.q for q in out])


def factors(p):
    assert p and p.degrees()[:7] == (0,0,0,0,0,0,0)
    p = cayley.strip(p, (v,v-1))
    return [q for q,e in p.factor()[1]]


def check_open(rows, gates):
    first = rows[0]
    projections = [norm(first.resultant(p,5) % qm) for p in rows[1:3]]
    candidates = factors(projections[0].gcd(projections[1]))
    assert sorted(q.degrees()[7] for q in candidates) == [1,2,2,2,4,4,6]
    for h in candidates:
        for fiber in fiber_fields(h):
            field = fiber[0]
            common = reduce(field.gcd, [at_fiber(p,fiber) for p in rows])
            assert common
            for gate in gates+[w]:
                common = field.sat(common, at_fiber(gate,fiber))
            assert len(common) == 1


def value_at_w(p, fiber, ww):
    result = fmpq_poly([])
    for c in reversed(at_fiber(p, fiber)):
        result = (result*ww+c) % fiber[0].q
    return result


def on_line(p, fiber, ww, denominator, product):
    """Substitute U=product(t)/(denominator*t); only t and a scalar are cleared."""
    field = fiber[0]
    bag = cayley.coeffs(p, (0,3))
    degree = max(i for i,j in bag)
    result = []
    for (i,j), coefficient in bag.items():
        scalar = value_at_w(coefficient,fiber,ww)*denominator**(degree-i) % field.q
        term = [scalar]
        for _ in range(i):
            term = field.mul(term, product)
        offset = degree-i+j
        while len(result) < offset+len(term):
            result.append(fmpq_poly([]))
        for index,c in enumerate(term,offset):
            result[index] = (result[index]+c) % field.q
    return field.trim(result)


def check_closed(affine, native):
    a,b,c,e,h = affine
    count = 0
    for pair in ((a,b),(e,(c*b-h*a) % qm)):
        projection = norm(pair[0].resultant(pair[1],5) % qm)
        for factor in factors(projection):
            for fiber in fiber_fields(factor):
                field = fiber[0]
                roots = field.gcd(*[at_fiber(p,fiber) for p in pair])
                assert 1 <= len(roots) <= 2
                if len(roots) == 1:
                    continue
                ww = -roots[0]
                if not ww:
                    continue
                av,bv,cv,ev,hv = [value_at_w(p,fiber,ww) for p in affine]
                if av:
                    den, product = av, [-bv]
                else:
                    assert cv
                    den, product = cv, [-hv,-ev]
                residual = reduce(field.gcd, [on_line(p,fiber,ww,den,product) for p in native])
                assert len(residual) == 4
                for gate in (U,t,*physical_units):
                    residual = field.sat(residual, on_line(gate,fiber,ww,den,product))
                assert len(residual) == 1
                count += 1
    assert count == 3


def main():
    vector = cofactor_vector()
    affine = matching_rows(vector)
    native = physical_rows(vector)
    rows, gates = generic_rows(affine,native)
    check_open(rows, gates)
    check_closed(affine, native)
    print("PASS global kj=-1 empty: seven open projection factors, three closed orbits, all exact")


if __name__ == "__main__":
    main()
