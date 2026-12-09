"""Exact cubic obstructions for the two rank-one projected lines."""
from itertools import product
import sympy as sp
from verify_scalar_minus_ternary_one_square_projection import add, bracket, multiply, scale


def cubic_leading_rows():
    u, v, x = ({w: 1} for w in 'uvx')
    alpha, beta, rho = sp.symbols('alpha beta rho')
    y = {'u': alpha, 'v': beta}
    uv = multiply(u, v)
    r = add(multiply(x, y), multiply(y, x))
    rows = [multiply(lhs, rhs) for letter in (u,v) for lhs,rhs in [(letter,r),(r,letter)]]
    rows += [multiply(x, uv), multiply(uv, x)]
    words = sorted(set().union(*rows))
    matrix = sp.Matrix([[row.get(word, 0) for word in words] for row in rows])
    # These two minors cover both standard charts of the direction of y.
    for chart in ('u', 'v'):
        indices = matrix.subs({alpha: int(chart=='u'), beta: int(chart=='v')}).rref()[1]
        determinant = sp.factor(matrix[:, indices].det())
        assert sp.simplify(determinant**2-(alpha if chart=='u' else beta)**8) == 0
    D = bracket(u, v)
    assert sp.factor(sp.Matrix([[0,1-rho],[-1,0]]).det()) == 1-rho
    comm = {w: c for w,c in bracket(D,y).items() if 'uv' not in w}
    assert comm == {'vuu': -alpha, 'vvu': beta}


def ore_extension():
    L, M, N = sp.symbols('L M N')
    sigma = {'x': {'x': -1}, 'z': {'x': -L}}
    deriv = {'x': {}, 'z': {'xz': -M, 'zx': -N}}

    def image(word):
        value, delta = {'': 1}, {}
        for letter in word:
            delta = add(multiply(delta, {letter: 1}), multiply(value, deriv[letter]))
            value = multiply(value, sigma[letter])
        return value, delta

    def normal(poly):
        return {word: c for word,c in poly.items() if 'xx' not in word and 'xzx' not in word}

    for word in ('xx','xzx'):
        assert all(not normal(row) for row in image(word))
    for length in range(1, 8):
        words = {''.join(factors) for factors in product(('xzz','xzzz'), repeat=length)}
        assert len(words) == 2**length and all(normal({word: 1}) for word in words)


def reduce_word(word, rules):
    for i in range(len(word)-1):
        pair = word[i:i+2]
        if pair in rules:
            return add(*(scale(v, reduce_word(word[:i]+w+word[i+2:], rules))
                         for w,v in rules[pair].items()))
    return {word: 1}

def transverse_square_overlap():
    b, c, d = sp.symbols('b c d')
    rules = {'xz': {'zx': -1}, 'yy': {'xy': -b, 'yx': b, 'zx': c, 'xx': -d}}
    y, z, x = ({w: 1} for w in 'yzx')
    tail = {'xy': b, 'yx': -b, 'xz': c, 'xx': d}

    def two_horizontal(poly):
        reduced = add(*(scale(value, reduce_word(word, rules)) for word, value in poly.items()))
        return {w: v for w, v in reduced.items() if w.count('x') == 1}

    assert two_horizontal(bracket(tail, y)) == {'yxy': -2*b, 'zxy': -c, 'yzx': c}
    assert two_horizontal(bracket(bracket(y,z),x)) == {'yzx': 1, 'zyx': -1, 'xyz': -1, 'zxy': -1}


def square_line_minor():
    x,y,z = ({letter: 1} for letter in 'xyz')
    a,m,n,b,e,c = sp.symbols('a m n b e c')
    commutators = [bracket(y,z), bracket(z,x), bracket(x,y)]
    matrix = [[a,m,n],[m,b,e],[n,e,c]]
    deriv = {letter: add(*(scale(v, row) for v,row in zip(vector, commutators)))
             for letter,vector in zip('xyz',matrix)}
    rules = {'yx': {'xy': -1}, 'zx': {'xz': -1, 'yy': -1}}

    rows = []
    for rel in [('xx',), ('xy','yx'), ('yy','xz','zx')]:
        delta = {}
        for left, right in rel:
            delta = add(delta, multiply(deriv[left], {right: 1}),
                        scale(-1, multiply({left: 1}, deriv[right])))
        rows.append(add(*(scale(value, reduce_word(word, rules)) for word, value in delta.items())))
    minor = sp.Matrix([[row.get(w,0) for row in rows] for w in ('yyy','yzy','yzz')])
    assert minor == sp.Matrix([[-2*a,-2*m,0],[0,2*a,2*m],[0,0,a]])
    assert sp.factor(minor.det()) == -4*a**3


if __name__ == '__main__':
    cubic_leading_rows()
    ore_extension()
    transverse_square_overlap()
    square_line_minor()
    print('PASS product-line cubic charts and Ore relations, and the square-line cubic minor')
