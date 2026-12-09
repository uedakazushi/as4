"""The 10 Heisenberg-invariant anticyclic quartics and their rank-six locus."""
from itertools import product

import sympy as sp

WORDS = list(product(range(4), repeat=4))
WEIGHTS = (-1,0,0,1)
ACTION = ({0:(1,1),2:(3,1)}, {0:(2,1),1:(3,-1)})


def basis_at_weight(weight, eigenvalue=-1):
    orbits = []
    for word in WORDS:
        terms = tuple(dict.fromkeys(word[i:]+word[:i] for i in range(4)))
        if (word == min(terms) and eigenvalue**len(terms) == 1
                and sum(WEIGHTS[i] for i in word) == weight):
            orbits.append(terms)
    source = sp.zeros(256,len(orbits))
    actions = sp.zeros(512,len(orbits))
    for j,terms in enumerate(orbits):
        for i,word in enumerate(terms):
            source[WORDS.index(word),j] = eigenvalue**i
            for n,action in enumerate(ACTION):
                for pos,letter in enumerate(word):
                    if letter in action:
                        target,coeff = action[letter]
                        lowered = word[:pos]+(target,)+word[pos+1:]
                        actions[256*n+WORDS.index(lowered),j] += coeff*eigenvalue**i
    kernel = actions.nullspace()
    return source*sp.Matrix.hstack(*kernel) if kernel else sp.zeros(256,0)


def check():
    blocks = [basis_at_weight(w) for w in range(-4,5)]
    assert [B.cols for B in blocks] == [0,0,0,0,2,2,4,2,0]
    assert blocks[4][WORDS.index((0,0,3,3)),1] == 1
    assert all(blocks[4][i,0] == -sp.LeviCivita(*w) for i,w in enumerate(WORDS))
    for eigenvalue, dims in ((1, [0,0,0,0,1,4,4,0,1]),
                             (sp.I, [0,0,0,0,0,2,2,2,0]),
                             (-sp.I, [0,0,0,0,0,2,2,2,0])):
        spaces = [basis_at_weight(w, eigenvalue) for w in range(-4, 5)]
        assert [B.cols for B in spaces] == dims
        if eigenvalue == 1:
            assert spaces[4][:,0].reshape(16,16).rank() == 16
    a,b,c,d,e,f,g,h = sp.symbols("a b c d e f g h")
    tensor = (blocks[4][:,0]+sp.Matrix.hstack(*blocks[5:8])*sp.Matrix([a,b,c,d,e,f,g,h])).reshape(16,16)
    unit = sp.eye(16)
    alt = sp.Matrix.hstack(*[unit[:,4*i+j]-unit[:,4*j+i] for i in range(4) for j in range(i+1,4)])
    sym = sp.Matrix.hstack(*alt.T.nullspace())
    K = alt.T*tensor*alt
    assert sp.factor(K.det()) == -4096
    mixed = sym.T*tensor*alt
    schur = (sym.T*tensor*sym-mixed*K.inv()*mixed.T).applyfunc(sp.expand)
    variables = (a,b,c,d,e,f,g,h)
    actual = sp.groebner(list(schur),*variables,domain=sp.QQ)
    expected = sp.groebner([a,b,c,e-d,f,d*d],*variables,domain=sp.QQ)
    assert actual == expected
    seed = tensor.subs({a:0,b:0,c:0,d:0,e:0,f:0,g:1,h:0})
    relations = seed*alt
    D = sp.zeros(4)
    D[2,0] = D[1,2] = D[3,1] = 1
    action = sp.kronecker_product(sp.eye(4),D)+sp.kronecker_product(D,sp.eye(4))
    assert relations.row_join(action*relations).rank() == 6
    assert D**3 != sp.zeros(4)


if __name__ == "__main__":
    check()
    print("PASS: all scalar characters checked; only the two regular-Jordan CY bases survive.")
