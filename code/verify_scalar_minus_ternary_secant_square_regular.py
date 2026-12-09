"""Exact finite-degree regularity certificate at a normalized secant-square point."""
import argparse
from functools import lru_cache
from itertools import product
import sympy as sp

from verify_scalar_minus_ternary_one_square_projection import add, bracket, multiply, scale
from verify_scalar_minus_ternary_secant_square_core import basis, rules, d, f, p

ALPHABET = 'xyzv'


def relation_data(a, B, C, h, k):
    x,y,z,v = ({i: 1} for i in ALPHABET)
    delta = {'x': scale(a,bracket(y,z)),
             'y': add(scale(B,bracket(z,x)),scale(-a,bracket(x,y))),
             'z': add(scale(-a,bracket(z,x)),scale(C,bracket(x,y)))}
    square = {'xx': 1+B*C-a*a, 'yy': a*C, 'zz': a*B, 'yz': a*a, 'zy': a*a}
    rels = [add({'yy': 1,'xx': -h},scale(-1,bracket(x,z))),
            add({'zz': 1,'xx': -k},scale(-1,bracket(x,y)))]
    rels.extend(add(multiply(v,{w: 1}), multiply({w: 1},v), scale(-1,delta[w])) for w in 'xyz')
    rels.append(add({'vv': 1},scale(-1,square)))
    return rels, delta, {w:c for w,c in square.items() if c}


def words(n):
    return [''.join(w) for w in product(ALPHABET, repeat=n)]


def koszul_spaces(rels):
    two = words(2)
    perpendicular = sp.Matrix([[r.get(w,0) for w in two] for r in rels]).nullspace()
    annihilators = [{w:c for w,c in zip(two,col) if c} for col in perpendicular]
    spaces = [[{'': 1}], [{w: 1} for w in ALPHABET]]
    differentials = [[], [[(0,w,1)] for w in ALPHABET]]
    for n in range(2,6):
        columns = [(i,w) for i in range(len(spaces[-1])) for w in ALPHABET]
        prefixes = words(n-2)
        slots = {(w,j): t for t,(w,j) in enumerate(product(prefixes,range(len(annihilators))))}
        constraints = sp.zeros(len(slots),len(columns))
        for col,(i,w) in enumerate(columns):
            for monomial,c in spaces[-1][i].items():
                for j,ann in enumerate(annihilators):
                    constraints[slots[monomial[:-1],j],col] += c*ann.get(monomial[-1]+w,0)
        new, differential = [], []
        for vector in constraints.nullspace():
            expansion = [(i,w,c) for (i,w),c in zip(columns,vector) if c]
            new.append(add(*({u+w: v*c for u,v in spaces[-1][i].items()} for i,w,c in expansion)))
            differential.append(expansion)
        spaces.append(new)
        differentials.append(differential)
    return spaces, differentials


def cyclic_top_check(spaces):
    assert list(map(len,spaces)) == [1,4,6,4,1,0]
    top = spaces[4][0]
    assert top == {w[-1]+w[:-1]: c for w,c in top.items()}
    for i in (1,2):
        matrix = sp.Matrix([[top.get(u+v,0) for v in words(4-i)] for u in words(i)])
        assert matrix.rank() == len(spaces[i])


def top_check(spaces):
    cyclic_top_check(spaces)
    top = spaces[4][0]
    # The alternating contractions have precisely v times the horizontal space as symmetric image.
    images = []
    pairs = words(2)
    for i,u in enumerate(ALPHABET):
        for v in ALPHABET[i+1:]:
            odd = [top.get(u+v+w,0)-top.get(v+u+w,0) for w in pairs]
            images.append([odd[j]+odd[pairs.index(w[::-1])] for j,w in enumerate(pairs)])
    image = sp.Matrix(images)
    assert image.rank() == 3
    assert all(not any(image[:,j]) for j,w in enumerate(pairs) if w.count('v') != 1)


@lru_cache(None)
def algebra_basis(n):
    if n < 0:
        return []
    return [(j,w,eps) for eps in (0,1) for j in range((n-eps)//2+1)
            for w in basis(n-eps-2*j)]


def left_action(delta, square, h, k):
    # Weight restores the power of p from the decrease in word length.
    def specialize(coefficient):
        value = sp.sympify(coefficient).subs({d:h,f:k,p:1})
        return int(value) if value.is_Integer else value

    table = {u: {w:val for w,c in row.items() if (val := specialize(c)) != 0}
             for u,row in rules.items()}

    @lru_cache(None)
    def normal(word):
        for left,row in table.items():
            i = word.find(left)
            if i >= 0:
                ans = {}
                for w,c in row.items():
                    for v,b in normal(word[:i]+w+word[i+len(left):]).items():
                        ans[v] = ans.get(v,0)+c*b
                return {v:b for v,b in ans.items() if b}
        return {word:1}

    @lru_cache(None)
    def act(letter, term):
        j,w,eps = term
        ans = {}

        def include(word, coeff, v_power):
            length = len(word)
            for v,b in normal(word).items():
                key = (j+(length-len(v))//2,v,v_power)
                ans[key] = ans.get(key,0)+coeff*b

        if letter != 'v':
            include(letter+w,1,eps)
        else:
            for i,l in enumerate(w):
                for u,b in delta[l].items():
                    include(w[:i]+u+w[i+1:], (-1)**i*b, eps)
            if eps:
                for u,b in square.items():
                    include(w+u, (-1)**len(w)*b, 0)
            else:
                include(w,(-1)**len(w),1)
        return {t:int(c) if isinstance(c,sp.Integer) else c for t,c in ans.items() if c}

    return act


def modular(value, prime):
    numerator,denominator = sp.fraction(value)
    return int(numerator)*pow(int(denominator),-1,prime) % prime


def sparse_rank(columns, prime):
    pivots = {}
    for row in columns:
        while row:
            i = min(row)
            c = row[i]
            if i not in pivots:
                inv = pow(c,-1,prime)
                pivots[i] = {j:v*inv % prime for j,v in row.items()}
                break
            for j,v in pivots[i].items():
                t = (row.get(j,0)-c*v) % prime
                if t:
                    row[j] = t
                else:
                    row.pop(j,None)
    return len(pivots)


def differential_rank(expansions, act, i, degree, prime=None, basis_fn=algebra_basis):
    target = basis_fn(degree-i+1)
    positions = {v:t for t,v in enumerate(target)}

    def columns():
        for expansion in expansions:
            entries = [(idx,w,modular(c,prime) if prime else c) for idx,w,c in expansion]
            for term in basis_fn(degree-i):
                col = {}
                for idx,w,c in entries:
                    for v,b in act(w,term).items():
                        pos = idx*len(target)+positions[v]
                        if prime:
                            residue = b if isinstance(b,int) else modular(b,prime)
                            col[pos] = (col.get(pos,0)+c*residue) % prime
                        else:
                            col[pos] = col.get(pos,0)+c*b
                yield {j:k for j,k in col.items() if k}

    if prime:
        return sparse_rank(columns(),prime)
    from sympy.polys.matrices import DomainMatrix
    data = {j:{k:sp.QQ.convert(v) for k,v in row.items()} for j,row in enumerate(columns())}
    width = 1+max((k for row in data.values() for k in row), default=-1)
    return DomainMatrix.from_dod(data,(len(data),width),sp.QQ).rank()


def regular(parameters):
    a,B,C,h,k = parameters
    if not a:
        return False
    rels,delta,square = relation_data(a,B,C,h,k)
    spaces,differentials = koszul_spaces(rels)
    try:
        top_check(spaces)
    except AssertionError:
        return False
    act = left_action(delta,square,h,k)
    prime = 101
    coefficients = [sp.Rational(value) for value in parameters]
    coefficients.extend(c for row in differentials for expansion in row for _,_,c in expansion)
    while any(sp.denom(c) % prime == 0 for c in coefficients):
        prime = int(sp.nextprime(prime))
    for degree in range(1,15):
        sizes = [len(spaces[i])*len(algebra_basis(degree-i)) for i in range(5)]
        for modulus in (prime,None):
            ranks = [0]+[differential_rank(differentials[i],act,i,degree,modulus)
                         for i in range(1,5)]+[0]
            if all(ranks[i]+ranks[i+1] == size for i,size in enumerate(sizes)):
                break
        else:
            return False
    return True


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parameters', nargs=5, metavar=('a','B','C','d','f'),
                        type=sp.Rational, help='decide a normalized rational parameter tuple')
    args = parser.parse_args()
    if args.parameters is None:
        assert regular((2,0,0,0,0))
        print('PASS cyclic Frobenius top, sector and exact ranks through 14 at (2,0,0,0,0)')
    else:
        print('REGULAR IN THIS STRATUM' if regular(args.parameters) else 'EXCLUDED FROM THIS STRATUM')
