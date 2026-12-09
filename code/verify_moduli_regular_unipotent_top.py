"""Highest layers of a cyclic quartic annihilated by one regular nilpotent."""
from itertools import combinations, permutations, product
import sympy as sp


def rotation_orbit(word):
    return list(dict.fromkeys(word[j:]+word[:j] for j in range(4)))


def highest_layer(total, phase):
    """Flatten a basis of ker J on one cyclic eigenspace and index sum."""
    words = [w for w in product(range(4), repeat=4) if sum(w) == total]
    targets = {w:k for k,w in enumerate(w for w in product(range(4), repeat=4)
                                          if sum(w) == total-1)}
    orbits = [rotation_orbit(w) for w in words if w == min(rotation_orbit(w))]
    orbits = [orbit for orbit in orbits if phase**len(orbit) == 1]
    lowering = sp.zeros(len(targets), len(orbits))
    for j,orbit in enumerate(orbits):
        for power,w in enumerate(orbit):
            for slot,letter in enumerate(w):
                if letter:
                    target = w[:slot]+(letter-1,)+w[slot+1:]
                    lowering[targets[target], j] += phase**power
    result = []
    for vector in lowering.nullspace():
        matrix = sp.zeros(16)
        for c,orbit in zip(vector,orbits):
            for power,(a,b,d,e) in enumerate(orbit):
                matrix[4*a+b,4*d+e] = c*phase**power
        result.append(matrix)
    return result


def check_layer_six(phase, expected_rank):
    basis = highest_layer(6,phase)
    if phase == sp.I:
        assert not basis
        return
    assert len(basis) == 2
    kernel = sp.Matrix([[m[0,15] for m in basis]]).nullspace()
    assert len(kernel) == 1
    matrix = sum((c*m for c,m in zip(kernel[0],basis)),sp.zeros(16))
    assert matrix.rank() == expected_rank
    if phase == -1:
        volume = sp.zeros(16)
        for w in permutations(range(4)):
            inversions = sum(w[i]>w[j] for i,j in combinations(range(4),2))
            volume[4*w[0]+w[1],4*w[2]+w[3]] = (-1)**inversions
        assert matrix == matrix[1,11]*volume


if __name__ == '__main__':
    for phase,rank in [(1,9),(-1,6),(sp.I,0)]:
        check_layer_six(phase,rank)
        print(f'phase {phase}: index-six rank after setting w0033=0: {rank}')
    print('PASS: primitive phases are conjugate and only the alternating volume survives.')
