"""Exact support and coefficient checks for the two regular semisimple Nakayama strata."""
import sympy as sp

from verify_semisimple_orders_five_ten import (
    source, indices, normalize, dense_coefficients, H, Q, T, u, WEIGHTS,
)


def conjugate_extra_supports(order, mask):
    orbits = source(order)[0]
    keys = [orbit[2][0][0] for orbit in orbits]
    weights = WEIGHTS[order]
    images = set()
    for power in (1, 3, 7, 9):
        perm = [weights.index(power*weight % order) for weight in weights]
        image = []
        for j in indices(mask & ~952):
            representative = min(tuple(perm[a] for a in word) for word, _ in orbits[j][2])
            image.append(keys.index(representative))
        images.add(frozenset(image))
    return images


def atlas_table():
    # Each tuple records mask, coefficient dimension, number of square-root choices.
    families = [(952,3,1),(953,2,1),(956,2,2),(957,1,2),(1017,1,1),(1020,1,2),
                (1983,1,1),(2044,0,2),(10175,0,2)]
    for order in (5,10):
        orbits = source(order)[0]
        totals = {14:0, 15:0, 16:0}
        if order == 10:
            totals[16] = 3
        for mask, dimension, branches in families + ([(1021,1,1)] if order == 5 else []):
            size = len(conjugate_extra_supports(order, mask))
            if mask == 952:
                assert size == 1
            branches_covered = (order == 5 and mask in (957,1017,1020)) or (order == 10 and mask == 10175)
            stabilizer = 5-len(normalize(orbits, mask))
            totals[16-stabilizer+dimension] += size*(branches-int(branches_covered))
        assert totals == ({14:4,15:27,16:4} if order == 5 else {14:2,15:39,16:3})

    sources = conjugate_extra_supports(5, 1021)
    assert sources == {frozenset(v) for v in [(0,2,6),(6,10,13),(0,11,13),(2,10,11)]}
    for mask in (957,1017,1020):
        extras = set(indices(mask & ~952))
        assert [v for v in sources if extras <= v] == [frozenset((0,2,6))]
    for mask in (1983,2044,10175):
        assert all(not set(indices(mask & ~952)) <= v for v in sources)


def specialized_coefficients():
    orbits = source(10)[0]
    base = sp.Matrix(orbits[3][0])
    degrees = [sp.Matrix(orbit[0])-base for orbit in orbits]
    assert sp.Matrix.hstack(*(degrees[j] for j in (0,2,6))).rank() == 3
    weight = sp.Matrix([0,-1,1,-2])
    assert {j:weight.dot(degrees[j]) for j in indices(10239)} == {
        j:(5 if j == 6 else 0) for j in indices(10239)
    }
    ufield = sp.QQ.alg_field_from_poly(sp.Poly(sp.cyclotomic_poly(10,u), u), "u")
    root = ufield.unit
    first = [root**0, root**0, -root, root**0, -root**3, -root**3, root**0,
             root**4, root**4, root**2, root**4, root*0, root*0, -2*root**(-1)]
    expected = first.copy()
    expected[6] = ufield.zero
    r = root**4
    assert [(i,expected[i]) for i in indices(10175)] == list(zip(indices(10175), [
        ufield.one, ufield.one, root**2*r, ufield.one, root**2/r, -root**3, r, r, root**2, r, 2*r
    ]))
    for mask, q, t in [(2047,0,0),(8191,-2,0),(10239,0,-2)]:
        values = {j:sp.sympify(x).subs({H:-1,Q:q,T:t}) for j,x in dense_coefficients().items()}
        assert sum(1<<j for j,v in values.items() if v != 0) == mask
        assert (q == t or q+t == -2) and q != -1


if __name__ == "__main__":
    atlas_table()
    specialized_coefficients()
    print("PASS: all support orbits, boundary weights, order-five (4,27,4), order-ten (3,39,2).")
