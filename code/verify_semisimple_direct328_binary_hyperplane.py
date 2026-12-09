"""Right-cyclic signs, character ranks and graph determinant for each binary hyperplane."""

import sympy as sp

from verify_semisimple_direct321_bounded_spectra import quadratic_characters, koszul_positive


def verify():
    m = (3, 1)
    for eps, values in [(1, (0, 1)), (-1, (1, 0))]:
        assert [r for r in quadratic_characters(m, 2, values) if koszul_positive(m, 2, values, r)] == [((0, 4), (1, 2))]
        Q = sp.Matrix(3, 3, sp.symbols('q0:9'))
        k = sp.symbols('k0:3')
        K = sp.Matrix([[0, k[0], k[1]], [-k[0], 0, k[2]], [-k[1], -k[2], 0]])
        w = {}
        for i in range(3):
            for j in range(3):
                for seed, coeff in [((i,j,3,3), Q[i,j]), ((i,3,j,3), K[i,j])]:
                    word = seed
                    value = coeff
                    for _ in range(4):
                        assert w.get(word, value) == value
                        w[word] = value
                        value *= eps if word[-1] == 3 else -eps
                        word = word[-1:] + word[:-1]
        pairs = [(i,3) for i in range(3)] + [(3,i) for i in range(3)]
        odd = sp.Matrix(6, 6, lambda i,j: w.get(pairs[i]+pairs[j], 0))
        assert odd == K.row_join(-eps*Q.T).col_join((eps*Q).row_join(eps*K))
        assert sp.Matrix(3,3,lambda i,j: w[3,3,i,j]) == Q
    h = sp.Matrix(2, 2, sp.symbols('h0:4'))
    alt = sp.Matrix([[0, 1], [-1, 0]])
    assert (h*alt*h.T - h.det()*alt).applyfunc(sp.expand) == sp.zeros(2)
    print('PASS both binary hyperplane signs, unique quadratic character, exact cyclic blocks and graph determinant')


if __name__ == '__main__':
    verify()
