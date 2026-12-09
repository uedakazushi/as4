"""Monic central-square basis and finite module for the two-square projected pencil."""
from functools import lru_cache

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_scalar_minus_ternary_one_square_projection import add, scale

p, d, f = sp.symbols('p d f')
rules = {
    'xx': {'': p}, 'yy': {'xz': 1, 'zx': -1, '': d*p},
    'yx': {'xy': 1, 'zz': -1, '': f*p},
    'yzx': {'xzy': -1, 'zxy': 1, 'zzz': -1, 'xyz': 1, 'z': f*p},
    'yzz': {'xzx': -2, 'z': 2*p, 'zzy': -1, 'y': 2*f*p},
    'zzx': {'xzz': -1, 'x': 2*f*p},
}
centers = [
    {'xzxz': 1, 'zxzx': 1},
    {'xzxy': -2, 'xzzz': 2, 'yzyz': 1, 'zyzy': 1}, {'zzzz': 1},
]


def reducer(table):
    @lru_cache(None)
    def reduce(word):
        for left, right in table.items():
            i = word.find(left)
            if i >= 0:
                return add(*(scale(c, reduce(word[:i]+w+word[i+len(left):]))
                             for w,c in right.items()))
        return {word: 1}

    def normal(poly):
        return add(*(scale(c, reduce(w)) for w,c in poly.items()))

    return normal


def ambiguities(table):
    for left in table:
        for right in table:
            for length in range(1, min(len(left), len(right))):
                if left[-length:] == right[:length]:
                    first = {w+right[length:]: c for w,c in table[left].items()}
                    second = {left[:-length]+w: c for w,c in table[right].items()}
                    yield add(first, scale(-1, second))


def basis_check():
    # Verify each extra rule is in the ideal of the three original relations.
    table = {w: rules[w] for w in ['xx','yy','yx']}
    # The temporary ambiguity has a leading word divisible by the final zzx.
    for word in ('yzx','yzz','zzzx','zzx'):
        normal = reducer(table)
        for ambiguity in ambiguities(table):
            row = normal(ambiguity)
            if word in row and max(row, key=word_order) == word:
                scalar = row.pop(word)
                assert scalar in (-2,-1,1,2)
                rhs = scale(-sp.S.One/scalar, row)
                if word in rules:
                    assert not add(rhs, scale(-1,rules[word]))
                table[word] = rhs
                break
        else:
            raise AssertionError(word)
    normal = reducer(rules)
    assert not normal(add({'zzzx': 1},scale(-1,table['zzzx'])))
    for left, right in rules.items():
        assert all(word_order(w) < word_order(left) for w in right)
        assert all(left not in w for w in rules if w != left)
    assert all(not normal(row) for row in ambiguities(rules))


def word_order(word):
    return len(word), tuple('xzy'.index(w) for w in word)


@lru_cache(None)
def basis(n):
    if n == 0:
        return ['']
    return [w+c for w in basis(n-1) for c in 'xyz' if all(u not in w+c for u in rules)]


def hilbert_series():
    prefixes = sorted({w[:i] for w in rules for i in range(len(w))})
    matrix = sp.zeros(len(prefixes))
    for i,w in enumerate(prefixes):
        for c in 'xyz':
            candidate = w+c
            if not any(candidate.endswith(u) for u in rules):
                state = max((s for s in prefixes if candidate.endswith(s)),key=len)
                matrix[i,prefixes.index(state)] += 1
    t = sp.symbols('t')
    series = (sp.eye(len(prefixes))-t*matrix).inv()[prefixes.index(''),:]*sp.ones(len(prefixes),1)
    assert sp.cancel(series[0] - (1-t)**-3) == 0


def finite_module():
    table = {left: {w: sp.sympify(v).subs(p,0) for w,v in right.items()
                    if sp.sympify(v).subs(p,0) != 0} for left,right in rules.items()}
    normal = reducer(table)
    quartics = centers
    for central in quartics:
        for letter in 'xyz':
            assert not normal(add({letter+w: c for w,c in central.items()},
                                  {w+letter: -c for w,c in central.items()}))
    values = []
    for degree in range(11):
        words = basis(degree)
        rows = [normal({w+suffix: c for w,c in central.items()})
                for central in quartics for suffix in (basis(degree-4) if degree >= 4 else [])]
        matrix = DomainMatrix.from_Matrix(sp.Matrix([[r.get(w,0) for w in words] for r in rows]))
        values.append(len(words)-matrix.rank())
    t = sp.symbols('t')
    assert values[-1] == 0
    assert sum(value*t**i for i,value in enumerate(values)) == sp.expand((1+t+t**2+t**3)**3)


if __name__ == '__main__':
    basis_check()
    hilbert_series()
    finite_module()
    print('PASS monic basis, Hilbert series, free module over three central quartics')
