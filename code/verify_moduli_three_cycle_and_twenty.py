"""Support counts, stabilizer lattices, and dimensions at orders 7, 14, 20, 28."""
from itertools import combinations
from math import gcd

from flint import fmpz_mat
from verify_semisimple_direct322_three_cycle_ore import allowed_supports, check_ore
from verify_semisimple_order_twenty import (
    ACCEPT, ORB, W, enumerate_support, indices, orbit, parameters, u,
)


def conjugates(order, weights):
    return {tuple(sorted(v*k % order for v in weights))
            for k in range(1, order) if gcd(k, order) == 1}


def smith(rows):
    if not rows:
        return []
    normal = fmpz_mat(rows).snf()
    return [int(normal[j, j]) for j in range(normal.rank())]


def three_cycles():
    check_ore()
    tail_weights = [(1, 0, 1, -2), (-2, 1, 1, 0), (0, -2, 1, 1)]
    for order, size in ((7, 2), (14, 2), (28, 4)):
        assert len(conjugates(order, (1, 9, -7, -3))) == size
        allowed_supports(order)
        for k in range(4):
            for chosen in combinations(tail_weights, k):
                factors = smith(chosen)
                assert factors == ([1]*k if k < 3 else [1, 1, 7])
                assert 16-(4-len(factors))+(3-k) == 15


def twenty():
    assert len(conjugates(20, W)) == 2
    enumerate_support()
    counts, rigid = set(), set()
    for mask, expected in zip(ACCEPT, (1, 4, 4, 2, 4)):
        images = set(orbit(mask))
        assert len(images) == expected and counts.isdisjoint(images)
        counts.update(images)
        free = set().union(*(v.free_symbols for v in parameters(mask).values()))-{u}
        for image in images:
            rows = [ORB[j][0] for j in indices(image)]
            factors = smith([tuple(a-b for a, b in zip(row, rows[0])) for row in rows[1:]])
            assert factors == ([1]*(3-len(free)) if free else [1, 1, 5])
            assert 16-(4-len(factors))+len(free) == 15
            if not free:
                rigid.add(image)
    assert len(counts) == 15 and rigid == set(orbit(1023))
    print(f"Order twenty, four finite-stabilizer supports in each spectrum: {sorted(rigid)}")


if __name__ == "__main__":
    three_cycles()
    twenty()
    print("PASS: 94 relative components of dimension 15; 16 ambient finite-stabilizer orbits")
