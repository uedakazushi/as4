"""Exact degree-three reductions for the one-square projection theorem."""
from functools import lru_cache
from itertools import product
import sympy as sp

a, b, c, m, n, e, g, L, M, N, d = sp.symbols('a b c m n e g L M N d')


def add(*polynomials):
    result = {}
    for poly in polynomials:
        for word, value in poly.items():
            result[word] = result.get(word, 0) + value
    expanded = {word: sp.expand(value) for word, value in result.items()}
    return {word: value for word, value in expanded.items() if value != 0}


def scale(scalar, poly):
    return {word: scalar*value for word, value in poly.items()}


def multiply(left, right):
    return add(*({u+v: coeff*other} for u, coeff in left.items()
                 for v, other in right.items()))


def bracket(left, right):
    return add(multiply(left, right), scale(-1, multiply(right, left)))


def projected_line_rows():
    x, y, z = [{letter: 1} for letter in 'xyz']
    yz, zx, xy = bracket(y,z), bracket(z,x), bracket(x,y)
    delta = {
        'x': add(scale(a,yz), scale(m,zx), scale(n,xy)),
        'y': add(scale(m,yz), scale(b,zx), scale(e,xy)),
        'z': add(scale(n,yz), scale(e,zx), scale(c,xy)),
    }
    def derivative(poly):
        return add(*({word[:i]+pair+word[i+1:]: value*coeff*(-1)**i}
                     for word, coeff in poly.items() for i, letter in enumerate(word)
                     for pair, value in delta[letter].items()))
    rules = {'xy': {'yx': -1}, 'zy': {'yz': 1, 'yy': g, 'yx': -L, 'xz': M, 'zx': N, 'xx': d}}

    @lru_cache(None)
    def reduce_word(word):
        for i in range(len(word)-1):
            replacement = rules.get(word[i:i+2])
            if replacement is not None:
                return add(*(scale(v, reduce_word(word[:i]+w+word[i+2:])) for w,v in replacement.items()))
        return {word: 1}

    def normal(poly):
        return add(*(scale(value, reduce_word(word)) for word,value in poly.items()))

    first = {'xy': 1, 'yx': 1}
    second = add(yz, {'yy': g, 'xy': L, 'xz': M, 'zx': N, 'xx': d})
    return [normal(derivative(poly)) for poly in ({'xx':1}, first, second)]


def jordan_branch():
    square_row, first_row, second_row = projected_line_rows()
    assert square_row == {'xxz': M*a+m, 'xzx': -M*a+N*a-2*m,
                          'zxx': -N*a+m, 'yxx': 2*L*a-4*n}
    for word, expected in [('yxz',2*(M*a+m)), ('yzx',2*(N*a-m)),
                           ('yyx',-2*L*a+g*(-M*a+N*a-2*m)+4*n)]:
        assert sp.expand(first_row[word]-expected) == 0
    proportional = {N:M+2*m/a, L:2*n/a}
    assert 'yyy' not in first_row
    assert sp.cancel(second_row['yyy'].subs(proportional)-2*g**2*(M*a+m)) == 0
    special = {M:-m/a, N:m/a, L:2*n/a}
    B, E = b-m**2/a, e-m*n/a
    expected_first = {'xxz':B, 'xzx':-2*B, 'zxx':B, 'yxx':-4*E}
    for word,value in first_row.items():
        assert sp.cancel(value.subs(special)-expected_first.get(word,0)) == 0
    assert expected_first.keys() <= first_row.keys()
    assert sp.cancel(second_row['xzz'].subs(special)+B) == 0
    assert sp.cancel(second_row['yxz'].subs(special)-2*(g*B-E)) == 0
    for row in [first_row, second_row]:
        assert all(sp.cancel(value.subs(special).subs({b:m**2/a, e:m*n/a})) == 0 for value in row.values())


def binary_pencils():
    y,z = ({i:1} for i in 'yz')
    words = [''.join(w) for w in product('yz',repeat=3)]
    cases = [
        ([{'yy':1},{'yz':1}],2), ([{'yy':1},{'zy':1}],2),
        ([{'yy':1},{'zz':1}],2), ([{'yz':1},{'zy':1}],2),
        ([{'yy':1},{'yz':1,'zy':3}],2),
        ([{'yy':1},{'zy':1,'zz':1}],1),
        ([{'yz':1},{'zy':1,'zz':1}],1),
        ([{'yy':1,'yz':1},{'zy':1,'zz':2}],0),
    ]
    for net, expected in cases:
        rows = [multiply(left,right) for rel in net for letter in (y,z)
                for left,right in [(rel,letter),(letter,rel)]]
        rank = sp.Matrix([[row.get(word,0) for word in words] for row in rows]).rank()
        assert 8-rank == expected


if __name__ == '__main__':
    binary_pencils()
    jordan_branch()
    print('PASS binary pencil overlaps and all symbolic Jordan cubic rows, including the terminal zero rows')
