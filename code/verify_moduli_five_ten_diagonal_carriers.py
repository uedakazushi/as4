"""Verify diagonal twist identifications in the complete order-five/ten atlas."""
from functools import cache
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_semisimple_orders_five_ten import indices, normalize, source, WEIGHTS

MASKS = (953,956,957,1017,1020,1983,10175)
TWO_ROOTS = (956,957,1020,10175)


def coefficients(n, mask, sign, b, roots, free):
    """Constants use u=zeta40^4 and the four choices of its conjugate; free entries are unchanged."""
    e = 1 if n == 5 else -1
    one = roots[0]
    def root(power):
        return roots[(b*power)%40]

    r, s, z = free
    rho = root(16)
    if mask in (953,957,1983,10175):
        s = rho
    if mask in (956,957,1020):
        r = sign*root(16 if n == 5 else 6)
    if mask == 10175:
        r = sign*root(6 if n == 5 else 16)
    if mask == 1017:
        r = s = rho
    if mask == 1020:
        s = r
    if mask in (1983,10175):
        z = -e*root(8)
    data = dict.fromkeys(indices(mask), one)
    data.update({4:z/r, 5:z/s, 7:r, 8:s, 9:z})
    if mask in (1983,10175):
        data[10] = rho
    if mask == 1983:
        data[2] = 2*r/(r**2+e*root(12))
    if mask == 10175:
        data.update({2:-e*root(8)*r, 13:2*r})
    return data


@cache
def normalization_weights(mask):
    orbits = source(5)[0]
    degrees = [sp.Matrix(orbit[0])-sp.ones(4,1) for orbit in orbits]
    independent = [j for j in normalize(orbits, mask) if j != 3]
    matrix = sp.Matrix.hstack(*(degrees[j] for j in independent))
    words = [orbit[2][0][0] for orbit in orbits]
    phases = [sp.Matrix([sum(k for k, a in enumerate(word) if a == axis)
                         for axis in range(4)]) for word in words]
    weights = {}
    for j in indices(mask):
        relation, _ = matrix.gauss_jordan_solve(degrees[j])
        assert all(v.is_Integer for v in relation)
        # Applying h^{-1},h^{-2},h^{-3} at the final slots, then normalizing the independent rows.
        weights[j] = tuple(map(int, phases[3]-phases[j]+sum(
            (v*(phases[i]-phases[3]) for i,v in zip(independent,relation)), sp.zeros(4,1))))
    return degrees, weights


def possible_twists(n, mask, b):
    degrees, weights = normalization_weights(mask)
    delta = [(8*v-(40//n)*b*w)%40 for v,w in zip(WEIGHTS[5], WEIGHTS[n])]
    for tail in product(*(range(((v-delta[0])%40)//4, 40, 10) for v in delta[1:])):
        h = (0, *tail)
        if any((4*h[a]-sum(h)-delta[a])%40 for a in range(4)):
            continue
        if any(sum(int(d)*t for d,t in zip(degrees[j],h))%40 for j in indices(mask)):
            continue
        yield {j:sum(t*k for t,k in zip(h,weight))%40 for j,weight in weights.items()}


def matches(data, phase, roots, mask):
    twisted = {j:v*roots[phase[j]] for j,v in data.items()}
    free = (twisted[7], twisted[8], twisted[9])
    sign = -1 if mask in (957,1020) else 1
    target = coefficients(5, mask, sign, 1, roots, free)
    return all(not (twisted[j]-target[j]) for j in target)


def align_every_branch(field):
    # A finite-field evaluation discards trial phases. Only an identity over the
    # characteristic-zero rational function field is accepted.
    prime = sp.GF(241)
    primitive = next(a for a in range(2,241) if sp.n_order(a,241) == 40)
    residues = [prime(primitive)**j for j in range(40)]
    ring = field.frac_field(*sp.symbols("r s z"))
    roots = [ring.convert(field.unit**j, field) for j in range(40)]
    for n, b, mask in product((5,10), (1,3,7,9), MASKS):
        for sign in ((1,-1) if mask in TWO_ROOTS else (1,)):
            specialization = coefficients(n,mask,sign,b,residues,tuple(map(prime,(2,3,5))))
            generic = coefficients(n,mask,sign,b,roots,ring.gens)
            assert any(matches(specialization,phase,residues,mask) and matches(generic,phase,roots,mask)
                       for phase in possible_twists(n,mask,b)), (n,mask,sign,b)


def tangent_checks(field):
    roots = [field.unit**j for j in range(40)]
    for mask, expected in zip(MASKS, (43,43,44,44,44,44,45), strict=True):
        n = 10 if mask == 1017 else 5
        sign = -1 if mask in (957,1020) else 1
        values = coefficients(n,mask,sign,1,roots,tuple(map(field.convert,(2,3,5))))
        entries = {}
        for j, coefficient in values.items():
            for (a,b,c,d), phase in source(n)[0][j][2]:
                entries[4*c+d, 4*a+b] = coefficient*roots[(4*phase//(n//5))%40]
        top = DomainMatrix.from_dok(entries, (16,16), field)
        pivots = top.rref()[1]
        assert len(pivots) == 6
        assert theta_ranks(top.extract(range(16),pivots)) == (44,expected)


if __name__ == "__main__":
    w = sp.Symbol("w")
    field = sp.QQ.alg_field_from_poly(sp.Poly(sp.cyclotomic_poly(40,w),w), "w")
    align_every_branch(field)
    tangent_checks(field)
    print("PASS: all 88 conjugate/sign branches in characteristic zero and seven exact Grassmann tangents.")
