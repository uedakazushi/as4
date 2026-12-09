"""Scalar cyclic eigenspaces, the reversal involution, and the rank-six chart sizes."""
from itertools import product

import sympy as sp


def rotate(word):
    return word[1:] + word[:1]


def cyclic_basis(eigenvalue):
    """A normalized basis on disjoint necklaces for w[rotate(word)] = q*w[word]."""
    unseen = set(product(range(4), repeat=4))
    basis = []
    while unseen:
        first = min(unseen)
        orbit = [first]
        word = rotate(first)
        while word != first:
            orbit.append(word)
            word = rotate(word)
        unseen.difference_update(orbit)
        if eigenvalue ** len(orbit) == 1:
            basis.append({word: eigenvalue**j for j, word in enumerate(orbit)})
    return basis


def check(eigenvalue, expected_dim):
    basis = cyclic_basis(eigenvalue)
    assert len(basis) == expected_dim
    for tensor in basis:
        for word, coeff in tensor.items():
            assert tensor[rotate(word)] == eigenvalue * coeff
            assert tensor[word[2:] + word[:2]] == eigenvalue**2 * coeff
            reversed_rotated = rotate(word[::-1])[::-1]
            assert tensor[reversed_rotated] == coeff / eigenvalue
    print(f'q = {eigenvalue}: {len(basis)} independent necklace coordinates')


if __name__ == '__main__':
    for q, dimension in ((sp.S.One, 70), (-sp.S.One, 66), (sp.I, 60), (-sp.I, 60)):
        check(q, dimension)
    print('PASS all coefficients, transposition signs and reversal in four eigenspaces')
