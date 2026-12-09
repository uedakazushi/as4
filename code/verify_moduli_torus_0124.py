"""Support, growth, and overlap certificates for the four distinct weights 0,1,2,4."""
from itertools import permutations, product

import sympy as sp


def rotations(word):
    return {word[j:] + word[:j] for j in range(4)}


def weight(pair):
    weights = {'a': 0, 'b': 1, 'c': 2, 'd': 4}
    return sum(weights[letter] for letter in pair)


def rectangles(words):
    """Each complementary nonzero 2|2 block is the outer product of two vectors."""
    for degree in range(1, 7):
        block = {(w[:2],w[2:]) for w in words if weight(w[:2]) == degree}
        if not block:
            return False
        rows = {p for p,q in block}
        columns = {q for p,q in block}
        if len(block) != len(rows)*len(columns):
            return False
    return True


def has_exponential_quotient(words):
    letters = 'abcd'
    forbidden = {w[:2] for w in words}
    edges = {(a,b) for a,b in product(letters,repeat=2) if a+b not in forbidden}
    paths = edges | {(a,a) for a in letters}
    for k in letters:
        paths |= {(a,b) for a,b in product(letters,repeat=2)
                  if (a,k) in paths and (k,b) in paths}
    return any(sum((a,b) in edges and (b,a) in paths for b in letters) >= 2
               for a in letters)


def support_certificate():
    necklaces = ['a'+''.join(p) for p in permutations('bcd')] + ['bbbd','bccc']
    assert all(sum({'a':0,'b':1,'c':2,'d':4}[a] for a in w) == 7 for w in necklaces)
    assert set.union(*(rotations(w) for w in necklaces)) == {
        ''.join(word) for word in product('abcd',repeat=4)
        if weight(word[:2])+weight(word[2:]) == 7}
    survivors = []
    rect = 0
    for mask in product((0,1),repeat=8):
        words = set().union(*(rotations(w) for w,used in zip(necklaces,mask) if used))
        if not rectangles(words):
            continue
        rect += 1
        if not has_exponential_quotient(words):
            survivors.append(mask)
    assert set(survivors) == {(1,)*6 + tails for tails in product((0,1),repeat=2)}
    print('PASS: 256 masks,',rect,'nonempty rectangular supports, 4 admissible supports')


def overlap_certificate():
    A,B,C,D,E,F,h,k = sp.symbols('A B C D E F h k')
    rules = {'ba':{'ab':A}, 'ca':{'ac':B,'bb':h}, 'da':{'ad':C,'cc':k},
             'cb':{'bc':D}, 'db':{'bd':E}, 'dc':{'cd':F}}
    def reduce_at(word, j):
        total = {}
        for replacement, coefficient in rules[word[j:j+2]].items():
            child = word[:j]+replacement+word[j+2:]
            for out, val in normal(child).items():
                total[out] = total.get(out,0)+coefficient*val
        return total
    def normal(word):
        for j in range(len(word)-1):
            if word[j:j+2] in rules:
                return reduce_at(word,j)
        return {word:1}
    expected = {'cba':{'bbb':h*(D-A)}, 'dba':{'bcc':k*(E-A*D**2)},
                'dca':{'bbd':h*(F*C-E**2),'ccc':k*(F-B)}, 'dcb':{}}
    for word, residual in expected.items():
        left,right = reduce_at(word,0),reduce_at(word,1)
        for out in left.keys() | right.keys() | residual.keys():
            assert sp.expand(left.get(out,0)-right.get(out,0)-residual.get(out,0)) == 0
    print('PASS: four exact cubic ambiguities and both independent tail conditions')


if __name__ == '__main__':
    support_certificate()
    overlap_certificate()
