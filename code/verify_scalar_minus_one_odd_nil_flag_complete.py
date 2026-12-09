"""Universal flattening, mixed relations, normalizing extensions and ternary dual."""
from itertools import product
from functools import cache

import sympy as sp
from verify_scalar_minus_one_odd_nil_flag_pairing import native
from verify_scalar_minus_one_odd_nil_flag_vertical import COEFFICIENTS, flag_basis, gram, signs, SKEW


def check_flattening():
    a, b, c, d, e, f, g, h, i, j, k, l, m, n, o = COEFFICIENTS
    A, C, Z = sp.symbols("A C Z")
    J = sp.Matrix([[m, n], [n, m*A]])
    v, w = J*sp.Matrix([C, Z])
    delta = w**2 - A*v**2
    assert sp.expand(delta + J.det()*(C**2-A*Z**2)) == 0
    q, r = sp.diag(A, C), sp.diag(0, Z)
    matrix = native(q, r, sp.eye(3)[:, 1])
    chart = {d: 0, e: 0, h: 0, i: 0, k: 0, l: 0, o: m*A}
    matrix = matrix.subs(chart)
    gram_chart = gram().subs(chart)
    forms = flag_basis() + [sp.diag(0, A, C, 1), sp.diag(0, 0, Z, 0)]
    forms[4][1, 3] = forms[4][3, 1] = 1
    embeddings = forms.copy()
    for p, q in SKEW:
        skew = sp.zeros(4)
        skew[p, q], skew[q, p] = 1, -1
        embeddings.append(skew)
    words = list(product(range(4), repeat=2))
    basis = sp.Matrix([[form[p, q] for form in embeddings] for p, q in words])
    even = basis[:, :5]*gram_chart*basis[:, :5].T

    def tensor(p, q, u, z):
        word = (p, q, u, z)
        odd = sum((-1)**index*signs.get(word[:index]+(3,)+word[index+1:], 0)
                  for index, letter in enumerate(word) if letter == 0)
        return even[4*p+q, 4*u+z]+even[4*p+z, 4*q+u]-even[4*p+u, 4*q+z]+odd

    full = sp.Matrix([[tensor(p, q, u, z) for u, z in words] for p, q in words])
    assert (basis*matrix*basis.T-full).applyfunc(sp.expand).is_zero_matrix
    assert all(sp.expand(tensor(p, q, u, z)-tensor(z, p, q, u)) == 0
               for p, q, u, z in product(range(4), repeat=4))
    S = sp.Matrix([[f, g], [g, j]])
    four = S.row_join(-sp.eye(2)).col_join((-sp.eye(2)).row_join(S.adjugate()))
    three = sp.Matrix([[a, -2, 0], [-2, -A*v, w], [0, w, -v]])
    expected = sp.zeros(11)
    for indices, block in [([3, 4], J), ([1, 2, 6, 7], four), ([0, 5, 10], three)]:
        for row, p in enumerate(indices):
            for col, q in enumerate(indices):
                expected[p, q] = block[row, col]
    expected[0, 1] = expected[1, 0] = b
    expected[0, 2] = expected[2, 0] = c
    assert (matrix - expected).applyfunc(sp.expand).is_zero_matrix
    assert sp.expand(three.det() - 4*v + a*delta) == 0
    assert sp.expand(four.det() - (S.det()-1)**2) == 0
    assert (sp.Matrix([1, 2*v/delta, 2*w/delta]).T *
            three.subs(a, 4*v/delta)).applyfunc(sp.cancel).is_zero_matrix
    skew = sp.Matrix([[0, 1], [-1, 0]])
    scaled_map = -(S+skew).adjugate()*(S-skew)
    assert sp.expand(scaled_map.trace()-2*(1-S.det())) == 0
    assert sp.expand(scaled_map.det()-(S.det()+1)**2) == 0


def check_weighted_extension():
    """Reduce words in B to h^a y^b z^c for indeterminate commutator scales."""
    lam, mu, Z = sp.symbols("lambda mu Z")
    rules = {"yh": (-1, "hy"), "zh": (-1, "hz")}

    @cache
    def reduce_word(word):
        for j in range(len(word)-1):
            pair = word[j:j+2]
            replacements = [rules[pair]] if pair in rules else []
            if pair == "zy":
                replacements = [(1, "yz"), (-lam, "h")]
            if replacements:
                result = {}
                for factor, replacement in replacements:
                    for target, value in reduce_word(word[:j]+replacement+word[j+2:]).items():
                        result[target] = result.get(target, 0) + factor*value
                return result
        return {word: 1}

    theta = {"y": -1, "z": 1, "h": -1}
    derivation = {"y": (-Z, "zz"), "z": (-mu, "h"), "h": (0, "")}

    def differential(terms):
        result = []
        for coeff, word in terms:
            sign = 1
            for j, letter in enumerate(word):
                scalar, replacement = derivation[letter]
                result.append((coeff*sign*scalar, word[:j]+replacement+word[j+1:]))
                sign *= theta[letter]
        return result

    def vanishes(terms):
        collected = {}
        for scalar, word in terms:
            for key, coefficient in reduce_word(word).items():
                collected[key] = collected.get(key, 0) + scalar*coefficient
        return all(sp.expand(value) == 0 for value in collected.values())

    for terms in [[(1, "yh"), (1, "hy")], [(1, "zh"), (1, "hz")],
                  [(1, "yz"), (-1, "zy"), (-lam, "h")],
                  [(1, "yy")], [(1, "zz")]]:
        assert vanishes(differential(terms))
    for ch in theta:
        assert vanishes(differential(differential([(1, ch)])))
        coeff, word = derivation[ch]
        assert coeff*(theta[ch]+sp.prod(theta[c] for c in word)) == 0


def check_ternary_dual():
    D, E, F, alpha = sp.symbols("D E F alpha")
    discriminant = F**2+E*D**2
    assert sp.resultant(alpha**2+E, F+D*alpha, alpha) == discriminant
    assert sp.Matrix([[D, F], [-F, D*E]]).det() == discriminant
    s = sp.Symbol("s")
    base_series = 1/((1-s)**2*(1-s**2))
    assert sp.cancel(base_series*(1+s)/(1-s) - 1/(1-s)**4) == 0


def check_special_fibres():
    from flint import fmpq
    from math import comb
    from verify_scalar_minus_two_even_secant_twisted_cubic_growth import advance

    # The two zero commutator coefficients and a point with both nonzero.
    for A, C, Z, m, n in [(0, 1, 0, 0, 1), (1, 1, 0, 1, 0), (0, 1, 1, 0, 1)]:
        v, w = m*C+n*Z, n*C+m*A*Z
        delta = w*w-A*v*v
        lam, mu = fmpq(2*v, delta), fmpq(2*w, delta)
        rels = [
            {(3, 3): 1, (1, 1): A, (2, 2): C},
            {(3, 1): 1, (1, 3): 1, (2, 2): Z},
            {(1, 2): 1, (2, 1): -1, (0, 0): -lam},
            {(2, 3): 1, (3, 2): -1, (0, 0): -mu},
            {(0, 1): 1, (1, 0): 1, (2, 0): -1, (0, 2): 1},
            {(0, 2): 1, (2, 0): 1, (0, 1): -1, (1, 0): 1},
        ]
        dims = [1, 4]
        images = [{k: fmpq(1)} for k in range(4)]
        for degree in range(2, 8):
            dim, images = advance(dims[-1], dims[-2], images, rels)
            assert dim == comb(degree+3, 3)
            dims.append(dim)


if __name__ == "__main__":
    check_flattening()
    check_weighted_extension()
    check_ternary_dual()
    check_special_fibres()
    print("PASS: native 16x16 tensor, six relations, weighted derivation, dual, Hilbert identities and three special fibres through degree seven")
