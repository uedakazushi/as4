"""Enumerate torus weight spaces and unipotent strata of six relations."""
from collections import Counter
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd


def normal(first, second):
    a, b, c = first
    x, y, z = second
    weights = [b*z-c*y, c*x-a*z, a*y-b*x, 0]
    divisor = reduce(gcd, weights)
    if divisor == 0:
        return None
    weights = sorted((v-min(weights))//divisor for v in weights)
    opposite = tuple(weights[-1]-v for v in reversed(weights))
    return min(tuple(weights), opposite)


def relation_weights(weights):
    """Use Frobenius weight symmetry and the second moment of the Euler identity."""
    top = sum(weights)
    ambient = Counter(x+y for x, y in product(weights, repeat=2))
    second_moment = 2*sum(x*x for x in weights)+top**2
    possible = []
    for terms in combinations_with_replacement(sorted(ambient), 6):
        if list(terms) != [top-v for v in reversed(terms)]:
            continue
        if sum(v*v for v in terms) != second_moment or Counter(terms)-ambient:
            continue
        possible.append(terms)
    exterior = tuple(sorted(x+y for x, y in combinations(weights, 2)))
    assert possible == [exterior], (weights, possible)
    multiplicities = Counter(exterior)
    dimension = sum(m*(ambient[v]-m) for v, m in multiplicities.items())
    return exterior, dimension


def integer_rank(matrix):
    """Exact elimination over Q, clearing pivots by integer multiplication."""
    row = 0
    for column in range(len(matrix[0])):
        pivot = next((j for j in range(row,len(matrix)) if matrix[j][column]), None)
        if pivot is None:
            continue
        matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        for j in range(row+1,len(matrix)):
            a, b = matrix[row][column], matrix[j][column]
            if b:
                matrix[j] = [a*y-b*x for x, y in zip(matrix[row],matrix[j])]
        row += 1
    return row


def tensor_sum_partition(partition):
    # Use the binomial expansion of (N⊗1+1⊗N)^d on each pair of chains.
    chains = [(size, level) for size in partition for level in range(size)]
    ranks = [16]
    for d in range(1,2*max(partition)):
        matrix = [[0]*16 for _ in range(16)]
        for i, (_, p) in enumerate(chains):
            for j, (_, q) in enumerate(chains):
                for a in range(max(0,d-q),min(p,d)+1):
                    matrix[4*(i-a)+j-(d-a)][4*i+j] = comb(d,a)
        ranks.append(integer_rank(matrix))
    ranks.append(0)
    return tuple(d for d in reversed(range(1,len(ranks)-1))
                 for _ in range(ranks[d-1]-2*ranks[d]+ranks[d+1]))


def module_hom(source, target):
    return sum(min(i,j) for i in source for j in target)


def unipotent_strata():
    expected = {
        (2,1,1): ((3,2,2,2,2,1,1,1,1,1),6,30,35),
        (2,2): ((3,3,3,3,1,1,1,1),7,22,29),
        (3,1): ((5,3,3,3,1,1),10,16,25),
        (4,): ((7,5,3,1),9,10,21),
    }
    for partition, check_values in expected.items():
        ambient = tensor_sum_partition(partition)
        dimensions = []
        for length in range(1,min(6,len(ambient))+1):
            for parts in combinations_with_replacement(range(1,7),length):
                shape = parts[::-1]
                if sum(shape) == 6 and all(x <= y for x, y in zip(shape,ambient)):
                    dimensions.append(module_hom(shape,ambient)-module_hom(shape,shape))
        line_orbit = 15-module_hom(partition,partition)
        values = (ambient,len(dimensions),max(dimensions),line_orbit+max(dimensions))
        assert values == check_values, (partition, values)
        print(f"{partition}: tensor Jordan type {ambient}, {len(dimensions)} strata, "
              f"maximum dimension {max(dimensions)}, saturation at most {values[-1]}")


def check():
    rows = {tuple(word.count(j)-1 for j in range(3))
            for word in combinations_with_replacement(range(4), 4)}
    assert len(rows) == 35
    assert {(1, 0, 0), (0, 1, 0), (0, 0, 1)} <= rows
    result = {normal(a, b) for a, b in combinations(rows, 2)} - {None}
    expected = {"0001", "0011", "0012", "0013", "0112", "0123", "0124", "0125"}
    assert {"".join(map(str, item)) for item in result} == expected
    dimensions = []
    for weights in sorted(result):
        terms, dimension = relation_weights(weights)
        dimensions.append(dimension)
        print(f"{weights}: relation weights {terms}, Grassmann product dimension {dimension}")
    assert dimensions == [27,22,14,12,16,10,8,7]
    clifford = []
    for weights in sorted(result-{(0,0,1,3),(0,1,2,5)}):
        multiplicities = Counter(weights)
        quadrics = Counter(x+y for x, y in combinations_with_replacement(weights, 2))
        fixed = sum(m*(quadrics[2*h]-m) for h, m in multiplicities.items())
        saturated = fixed+16-sum(m*m for m in multiplicities.values())
        clifford.append((fixed,saturated))
    assert clifford == [(9,15),(4,12),(4,14),(4,14),(2,14),(2,14)]
    print(f"Basepoint-free Clifford systems: (fixed dimension, saturation bound) {clifford}")
    unipotent_strata()
    print("PASS: 35 quartic multidegrees, unique relation weights, 32 unipotent strata")


if __name__ == "__main__":
    check()
