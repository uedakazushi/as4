"""Invariant scalar cyclic quartics for the eleven abelian square-zero Lie spaces."""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_scalar_sections import cyclic_basis


def unit(i, j):
    matrix = sp.zeros(4)
    matrix[i, j] = 1
    return matrix


def models():
    a,b,c,d = (unit(i, j) for i,j in product((2,3),(0,1)))
    yield 'invertible line', [a+d]
    yield 'diagonal pencil', [a,d]
    yield 'Jordan pencil', [a+d,b]
    yield 'rank-one hyperplane', [a,b,c]
    yield 'trace-zero hyperplane', [a-d,b,c]
    yield 'matrix space', [a,b,c,d]
    for size in (1,2,3):
        yield f'common image {size}', [unit(3,j) for j in range(size)]
    for size in (2,3):
        yield f'common kernel {size}', [unit(j,0) for j in range(1,size+1)]


def stacked_actions(basis, generators):
    """Stack the tensor derivations on disjoint necklace coordinates over Q(i)."""
    entries = {}
    for a, generator in enumerate(generators):
        for (i,j), value in generator.todok().items():
            for col, tensor in enumerate(basis):
                for word, coeff in tensor.items():
                    for pos in range(4):
                        if word[pos] != j:
                            continue
                        target = word[:pos]+(i,)+word[pos+1:]
                        row = 256*a + sum(x*4**(3-k) for k,x in enumerate(target))
                        key = (row,col)
                        entries[key] = entries.get(key,0)+value*coeff
    stacked = sp.MutableSparseMatrix(256*len(generators), len(basis), entries)
    return stacked


def invariant_dimension(basis, generators):
    stacked = stacked_actions(basis, generators)
    return len(basis)-DomainMatrix.from_Matrix(stacked).to_field().rank()


def hyperplane_leading_terms(bases, generators, square_word):
    for q, basis in zip((1,-1,sp.I,-sp.I), bases):
        # Restrict to words with two letters in the common image plane.
        for n in (0, 1, 2):
            block = [t for t in basis if sum(i >= 2 for i in next(iter(t))) == n]
            K = stacked_actions(block, generators).nullspace()
            if n < 2 or q in (sp.I,-sp.I):
                assert not K
                continue
            assert len(K) == (1 if q == 1 else 2)
            rows = []
            for z in K:
                coeffs = {w: h*c for t,c in zip(block,z) for w,h in t.items()}
                rows.append([coeffs.get((1,1,i,j),0) for i,j in product(range(4),repeat=2)])
            values = sp.Matrix(rows)
            assert values.rank() == 1
            assert all(values[:,k].is_zero_matrix for k in range(16) if k != square_word)


def main():
    bases = [cyclic_basis(q) for q in (1,-1,sp.I,-sp.I)]
    expected = [(26,26,22), (16,16,14), (16,16,14), (12,10,10), (12,10,10),
                (10,5,7), (34,32,30), (17,16,15), (10,10,6), (27,22,21), (24,22,18)]
    rectangular = {
        'common image 3': ({3}, [(0,0,9,0,1),(0,1,6,3,0),(0,0,3,3,0)]),
        'matrix space': ({2,3}, [(0,0,0,4,6),(0,0,1,0,4),(0,0,0,4,3)]),
        'common kernel 3': ({1,2,3}, [(0,0,0,0,24),(0,0,0,1,21),(0,0,0,0,18)]),
    }
    for row, (name, generators) in enumerate(models()):
        assert all(A*B == sp.zeros(4) for A,B in product(generators,repeat=2))
        assert sp.Matrix.hstack(*(A.reshape(16,1) for A in generators)).rank()==len(generators)
        dims = [invariant_dimension(basis,generators) for basis in bases]
        assert dims[2] == dims[3]
        assert tuple(dims[:3]) == expected[row]
        if 'hyperplane' in name:
            hyperplane_leading_terms(bases, generators, square_word=10)
        if name in rectangular:
            image, by_degree = rectangular[name]
            for basis, target in zip(bases[:3], by_degree):
                for degree, wanted in enumerate(target):
                    block = [t for t in basis
                             if sum(i in image for i in next(iter(t))) == degree]
                    assert (invariant_dimension(block, generators) if block else 0) == wanted
        print(name, *dims, flush=True)


if __name__ == '__main__':
    main()
