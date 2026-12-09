"""Character lattice of the order-three marked central-binary branch."""
from itertools import combinations, product


rows = [(-i, -j, 0) for i, j in product((-1, 1), repeat=2)]
rows.extend((0, j, 1) for j in (-1, 1))


def determinant(a, b, c):
    return sum(a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3]
                       - b[(i + 2) % 3] * c[(i + 1) % 3]) for i in range(3))


assert {abs(determinant(*basis)) for basis in combinations(rows, 3)} == {0, 2}
print("PASS all 20 central-binary character determinants, absolute values 0,2.")
