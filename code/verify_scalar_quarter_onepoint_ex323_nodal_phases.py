"""Exact remaining top tensors and parent-translation quotient for the nodal cubic."""
from itertools import combinations, product

from sympy import I, Matrix, expand, eye, zeros


def cubic():
    g = {(1,1,1):1,(2,2,2):1}
    for word,coefficient in [((0,1,2),1),((0,2,1),-I)]:
        for j in range(3):
            g[word[j:]+word[:j]] = coefficient
    return g


def check():
    words = list(product(range(3),repeat=2))
    ix = {w:j for j,w in enumerate(words)}
    g = cubic()
    relations = Matrix([[g.get((j,)+w,0) for w in words] for j in range(3)])
    annihilator = relations.nullspace()
    pivots = relations.rref()[1]
    right_inverse = eye(9)[:,pivots]*relations[:,pivots].inv()
    assert relations*right_inverse == eye(3)
    reps,forms,visited = [],[],set()
    for word in product(range(3),repeat=4):
        orbit = [word[j:]+word[:j] for j in range(4)]
        if len(set(orbit)) != 4 or word in visited:
            continue
        visited.update(orbit)
        z = zeros(9)
        for j,w in enumerate(orbit):
            z[ix[w[:2]],ix[w[2:]]] = I**j
        reps.append(word)
        forms.append(z)
    assert len(forms)==18
    matrix = Matrix([[expand(v.dot(z*w)) for z in forms] for v,w in combinations(annihilator,2)])
    shears = Matrix([[expand(sum((-I)**j*g.get(w[j+1:]+w[:j],0) for j in range(4) if w[j]==letter))
                      for letter in range(3)] for w in reps])
    assert (matrix*shears).applyfunc(expand) == zeros(matrix.rows,3)
    assert shears.rank()==3
    # These evaluate each quadratic correction at the singular point b*=1,c*=d*=0.
    evaluations = Matrix.hstack(*[(right_inverse.T*z)[:,ix[(0,0)]] for z in forms])
    assert (evaluations[1:,:]*shears).applyfunc(expand)==zeros(2,3)
    for character in range(3):
        ids = [j for j,w in enumerate(reps) if sum((2,0,1)[a] for a in w)%3==character]
        kernel = Matrix.hstack(*matrix[:,ids].nullspace())
        assert kernel.cols == 2 and shears[ids,:].rank()==1
        result = (evaluations[:,ids]*kernel).applyfunc(expand)
        assert result[2,:].is_zero_matrix
        assert bool(result[1,:].rank()) == (character==1)
    representatives = [
        {(1,2,2,2):1},
        {(0,0,0,2):-2*I,(0,0,1,1):2,(0,1,2,2):-1,(0,2,1,2):I,(0,2,2,1):1},
        {(0,1,1,1):-1,(1,1,2,2):1},
    ]
    lifted = Matrix([[v.get(w,0) for v in representatives] for w in reps])
    assert (matrix*lifted).applyfunc(expand)==zeros(matrix.rows,3)
    assert shears.row_join(lifted).rank()==6
    corrections = [
        [{(2,2):1},{},{}],
        [{(0,2):-I,(2,0):-I},{(0,0):-2,(1,2):-1,(2,1):I},{(1,0):2*I,(2,2):-1}],
        [{(2,1):I},{},{(1,1):-1}],
    ]
    for j,expected in enumerate(corrections):
        z = sum((lifted[a,j]*m for a,m in enumerate(forms)),zeros(9))
        assert (right_inverse.T*z).applyfunc(expand) == Matrix([[r.get(w,0) for w in words] for r in expected])
    print('PASS. Nodal phases have dimension six, with three distinct quotient characters and one reduced-point gate.')


if __name__=='__main__':
    check()
