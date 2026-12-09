"""Exact candidate and rank-block certificate for the a^4=-1 double Jordan exclusion.

All identities are in Q[a,u]/(a^4+1); no root sampling is used.
The rank inequality and growth argument are proved in DOUBLE_JORDAN22.tex.
"""
from itertools import product
import json
from pathlib import Path
import sympy as sp
from verify_resonance22 import WORDS, INDEX


def candidates(ju, jv):
    a = sp.Symbol('a', nonzero=True)
    red = lambda value: sp.rem(sp.expand(value), a**4+1, a)
    bits = list(product(range(2), repeat=4))
    reps, kernels = [], []
    for typ in (0, 1):
        lowering = sp.zeros(16)
        for col, word in enumerate(bits):
            reps.append((word[3]+2,)+word[:3] if typ == 0 else
                        (word[0],)+tuple(i+2 for i in word[1:]))
            for slot, bit in enumerate(word):
                group = (0 if slot < 3 else 1) if typ == 0 else (0 if slot == 0 else 1)
                if bit and (ju if group == 0 else jv):
                    new = word[:slot]+(0,)+word[slot+1:]
                    lowering[bits.index(new), col] += 1
        basis = lowering.nullspace()
        assert lowering*sp.Matrix.hstack(*basis) == sp.zeros(16, len(basis))
        kernels.append(basis)
    dim = sum(map(len, kernels))
    u = sp.symbols('u:'+str(dim))
    coefficients, cursor = [], 0
    for basis in kernels:
        vector = sp.zeros(16, 1)
        for value in basis:
            vector += u[cursor]*value
            cursor += 1
        coefficients += list(vector)
    eigenvalues = (a, a, -a, -a)
    w0 = sp.zeros(256, 1)
    used = set()
    for rep, coefficient in zip(reps, coefficients):
        word, value = rep, coefficient
        for _ in range(4):
            assert word not in used
            used.add(word)
            w0[INDEX[word]] = red(value)
            value *= -eigenvalues[word[-1]]
            word = word[-1:]+word[:-1]
        assert red(value-coefficient) == 0
    assert len(used) == 128
    # Independently count compatible cyclic orbits on all 256 words.
    seen, compatible = set(), []
    for rep in WORDS:
        if rep in seen:
            continue
        word, value = rep, sp.Integer(1)
        while True:
            seen.add(word)
            value = red(-eigenvalues[word[-1]]*value)
            word = word[-1:]+word[:-1]
            if word == rep:
                break
        if red(value-1) == 0:
            compatible.append(rep)
    assert len(compatible) == 32
    w = sp.zeros(256, 1)
    for word, value in zip(WORDS, w0):
        options = []
        for slot, letter in enumerate(word):
            opt = [(letter, sp.Integer(1))]
            if (letter == 1 and ju) or (letter == 3 and jv):
                opt.append((letter-1, -sp.Rational(slot, 4)))
            options.append(opt)
        for parts in product(*options):
            new = tuple(x[0] for x in parts)
            w[INDEX[new]] += value*sp.prod(x[1] for x in parts)
    w = w.applyfunc(red)
    nu = sp.diag(*eigenvalues)
    nu[0, 1], nu[2, 3] = a*ju, -a*jv
    cyclic = sp.zeros(256, 1)
    for word, value in zip(WORDS, w):
        rotated = word[-1:]+word[:-1]
        for i in range(4):
            cyclic[INDEX[(i,)+rotated[1:]]] += nu[i, rotated[0]]*value
    assert (cyclic+w).applyfunc(red) == sp.zeros(256, 1)
    flattening = sp.Matrix(16, 16, list(w))
    assert (flattening-sp.kronecker_product(nu, nu)*flattening.T).applyfunc(red) == sp.zeros(16)
    even, odd = [0, 1, 4, 5, 10, 11, 14, 15], [2, 3, 6, 7, 8, 9, 12, 13]
    assert flattening[even, even] == flattening[odd, odd] == sp.zeros(8)
    return a, u, w, flattening, flattening[even, odd], kernels


def main():
    reports = []
    for ju, jv, expected in ((0, 0, 32), (1, 0, 14), (1, 1, 12)):
        a, u, w, flattening, matrix, kernels = candidates(ju, jv)
        assert len(u) == expected
        reports.append({'Jordan_blocks': [ju, jv], 'dimension': len(u),
                        'kernel_dimensions': list(map(len, kernels)),
                        'cyclic_identity': 'all 256 coefficients zero',
                        'flattening_identity': 'F=(nu tensor nu) F^T'})
    p, q, r, s = u[4], u[5], u[10], u[11]
    low, mid, high = [0, 4], [1, 2, 5, 6], [3, 7]
    A = sp.Matrix([[-a**3*q, -a**2*(p+q)], [a**2*s, -a**3*(r+s)]])
    C = sp.Matrix([[-a**3*(2*p+q), a**2*(p-q)],
                   [a**2*(2*r+s), a**3*(r-s)]])
    assert (matrix[low, high]-A).applyfunc(sp.expand) == sp.zeros(2)
    assert (matrix[high, low]-A).applyfunc(sp.expand) == sp.zeros(2)
    assert matrix[mid, high] == sp.zeros(4, 2)
    assert matrix[high, mid] == sp.zeros(2, 4)
    assert matrix[high, high] == sp.zeros(2)
    T = sp.diag(sp.Matrix([[1, 1], [1, -1]]), sp.Matrix([[1, 1], [1, -1]]))
    B = (T.inv()*matrix[mid, mid]*T).applyfunc(sp.expand)
    order = [0, 2, 1, 3]
    assert (B[order, order]-sp.diag(-A, C)).applyfunc(sp.expand) == sp.zeros(4)
    coefficient_map = sp.Matrix(list(C)).jacobian([p, q, r, s])
    determinant = sp.factor(coefficient_map.det())
    assert determinant == -9*a**10
    zero = {p: 0, q: 0, r: 0, s: 0}
    # All quadratic contractions disappear in the quotient x1=x3=0.
    high_pairs = [5, 7, 13, 15]  # 22,24,42,44 in one-based word notation
    assert flattening[high_pairs, :].subs(zero) == sp.zeros(4, 16)
    assert flattening[:, high_pairs].subs(zero) == sp.zeros(16, 4)
    report = {'status': 'PASS', 'ring': 'Q[a,u]/(a^4+1)',
              'scope': 'No AS4 target has two nontrivial size-two Jordan blocks with eigenvalues a,-a and a^4=-1.',
              'candidate_spaces': reports, 'M': str(matrix), 'A': str(A), 'C': str(C),
              'linear_C_map_determinant': str(determinant),
              'rank_argument': 'rank(M)>=2rank(A)+rank(B)=3rank(A)+rank(C); rank(M)=3 forces A=C=0.',
              'growth_quotient': 'All contractions vanish after x1=x3=0, giving k<x2,x4>.',
              'limitations': 'Semisimple and single-Jordan classification remain; separate-reader audit pending.'}
    path = Path(__file__).resolve().parents[1]/'certificates/double_jordan22_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: 32/14/12 candidates, double-Jordan rank obstruction and free quotient')


if __name__ == '__main__':
    main()
