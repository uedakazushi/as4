"""Scalar-minus (3,1) block ranks, the pure-square obstruction and graph twists."""
from itertools import product

import sympy as sp


def invariant_quartics():
    words = list(product(range(3), repeat=4))
    index = {word: i for i, word in enumerate(words)}

    def rotations(word):
        return [word[i:] + word[:i] for i in range(4)]

    def representative(word):
        return min(rotations(word) + rotations(word[::-1]))

    representatives = sorted(set(map(representative, words)))
    dihedral = sp.zeros(81, len(representatives))
    differential = sp.zeros(81)
    for j, word in enumerate(words):
        dihedral[j, representatives.index(representative(word))] = 1
        for i, letter in enumerate(word):
            if letter:
                target = word[:i] + (letter - 1,) + word[i + 1:]
                differential[index[target], j] += 1
    invariant = dihedral * sp.Matrix.hstack(*(differential * dihedral).nullspace())
    assert invariant.cols == 5
    return words, invariant

def check_star():
    words, invariant = invariant_quartics()
    A, B, C, D, E = sp.symbols("A B C D E")
    b, d, f, e, l, r = sp.symbols("b d f e l r")
    free = [(0,)*4, (0,0,1,1), (0,1,0,1), (0,2,0,2), (1,)*4]
    coordinates = invariant[[words.index(word) for word in free], :]
    quartic = invariant * coordinates.inv() * sp.Matrix([A,B,C,D,E])

    def tensor(word):
        count = word.count(3)
        horizontal = tuple(sorted(x for x in word if x < 3))
        if count == 4:
            return r
        if count == 3:
            return l if horizontal == (0,) else 0
        if count == 2:
            return {(0,0): b, (0,2): -d, (1,1): d}.get(horizontal, 0)
        if count == 1:
            j = word.index(3)
            alternating = sp.LeviCivita(*(word[j+1:] + word[:j]))
            symmetric = {(0,0,0): f, (0,0,2): -2*e, (0,1,1): e}
            return alternating + symmetric.get(horizontal, 0)
        return quartic[words.index(word)]

    pairs = list(product(range(4), repeat=2))
    gram = sp.Matrix([[tensor(a+c) for c in pairs] for a in pairs])
    half = sp.Rational(1,2)
    basis = [{(3,i): 1} for i in range(3)]
    for i, j in [(1,2), (2,0), (0,1)]:
        basis.append({(i,j): half, (j,i): -half})
    basis.append({(3,3): 1})
    for i in range(3):
        for j in range(i,3):
            basis.append({(i,i): 1} if i == j else {(i,j): half, (j,i): half})
    change = sp.zeros(16,13)
    for j, column in enumerate(basis):
        for pair, value in column.items():
            change[pairs.index(pair), j] = value
    gram = change.T * gram * change
    leading = gram[:6,:6]
    assert sp.factor(leading.det()) == (3*D*d-2*E*d-4)**3 / 64
    remainder = gram[6:,6:] - gram[6:,:6] * leading.inv() * gram[:6,6:]
    assert [remainder[i,j] for i,j in [(0,0),(0,4),(3,4),(4,4)]] == [r,d,-D/2,E]
    remainder = remainder.subs({r:0,d:0,D:0,E:0})
    assert [remainder[i,j] for i,j in [(0,1),(1,4),(2,2)]] == [b,B,(B+C)/2]
    assert remainder.subs({b:0,B:0,C:0}) == sp.diag(0,A,0,0,0,0,0)

    singular = gram.subs(d,1).subs(E,(3*D-4)/2)
    weight_zero = singular.subs({e:0,f:0,b:0,l:0,A:0,B:0,C:0})
    assert weight_zero[7,12] == D-2
    assert weight_zero.extract([0,8], [2,11]).det() == D/2-1
    assert weight_zero.extract([1,6], [1,9]).det() == -1
    singular = singular.subs(D,2)
    K = singular[:3,:3]
    assert K.det() == -1
    gram = singular[3:,3:] - singular[3:,:3]*K.inv()*singular[:3,3:]
    assert gram[:3,:3] == sp.diag(0,0,b+(C-B)/2)
    assert sp.factor(gram[:3, [4,5,7]].det()) in (-2*e**3, 2*e**3)
    gram = gram.subs(e,0)
    columns = [4,5,6,7]
    assert sp.factor(gram.extract(columns, columns).det()) == -(B+C)**3/2
    # Kill the three alternating outputs before recording the symmetric columns.
    singular = singular.subs({e:0,C:-B})
    eliminate = sp.eye(13)[:,3:]
    eliminate[:3,:3] = -singular[3:6,3:6]
    pure = eliminate.T * singular
    assert pure[:,3:6] == sp.zeros(10,3)
    assert pure[:,[1,2,8,11,12]] == sp.zeros(10,5)
    assert pure[:,9] == -pure[:,10]


def check_graph_twists():
    a, b, s = sp.symbols("a b s")
    degree = sp.diag(1,0,-1)
    jordan = sp.Matrix([[0,1,0], [0,0,1], [0,0,0]])
    derivation = jordan+s*degree

    def cayley(matrix):
        return (sp.eye(3)+matrix/2) * (sp.eye(3)-matrix/2).inv()

    frame = sp.Matrix([[1,1,1], [0,-s,-2*s], [0,0,2*s**2]])
    assert derivation*frame == frame*s*degree
    assert cayley(jordan/3)**3 == jordan.exp()
    logarithm = a*jordan+b*jordan**2
    assert (cayley(a*jordan)*(sp.eye(3)+b*jordan**2)-sp.eye(3)
            - logarithm-logarithm**2/2).applyfunc(sp.expand).is_zero_matrix
    weights = sp.symbols("u", nonzero=True)
    k = [weights, 1, 1/weights]
    f, g, volume, line = sp.symbols("f g v l")

    def cyclic_cubic(i,j,l):
        return (volume*sp.LeviCivita(i,j,l) + f*int(sorted([i,j,l]) == [0,1,2])
                + g*int(i == j == l == 1))

    def cubic(i,j,l):
        return k[j]*k[l]**2*cyclic_cubic(i,j,l)

    for i,j,l in product(range(3), repeat=3):
        assert sp.expand(cubic(j,l,i)-k[i]**3*cubic(i,j,l)) == 0

    def top(word):
        if word.count(3) == 3 and 1 in word:
            return line
        if word.count(3) == 1:
            q = word.index(3)
            return cubic(*(word[q+1:] + word[:q]))
        return 0

    for i in range(3):
        for j,l in product(range(4), repeat=2):
            assert sp.expand(top((i,3,j,l))-k[i]**3*top((3,i,j,l))) == 0


if __name__ == "__main__":
    check_star()
    check_graph_twists()
    print("PASS: the scalar-minus (3,1) invariant blocks, pure-square obstruction and graph twists.")
