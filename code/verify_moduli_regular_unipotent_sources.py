"""Regular Jordan operator on each cyclic quartic eigenspace, over QQ(i)."""
from collections import Counter
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def rotations(word):
    return tuple(dict.fromkeys(word[j:] + word[:j] for j in range(4)))


def source_dimensions():
    words = list(product(range(4), repeat=4))
    index = {word: i for i, word in enumerate(words)}
    orbits = [rotations(w) for w in words if w == min(rotations(w))]
    zero_weight = [orbit for orbit in orbits if sum(orbit[0]) == 6]
    assert Counter(map(len,zero_weight)) == {2:2, 4:10}
    field = sp.QQ_I
    for root, expected in [(1,12),(-1,12),(sp.I,10),(-sp.I,10)]:
        admitted = [orbit for orbit in orbits if root**len(orbit) == 1]
        entries = {}
        for j, orbit in enumerate(admitted):
            for power, word in enumerate(orbit):
                for pos, height in enumerate(word):
                    if height:
                        lowered = word[:pos]+(height-1,)+word[pos+1:]
                        key = index[lowered], j
                        entries[key] = entries.get(key,0) + root**power
        matrix = DomainMatrix.from_dok(
            {k: field.from_sympy(sp.sympify(v)) for k,v in entries.items() if v},
            (len(words),len(admitted)),field)
        assert len(admitted)-matrix.rank() == expected
        assert sum(root**len(orbit)==1 for orbit in zero_weight) == expected


if __name__ == "__main__":
    source_dimensions()
    print("PASS four Jordan kernels over QQ(i): 12,12,10,10; independent weight-zero count.")
