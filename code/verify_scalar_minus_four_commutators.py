"""Exact tensor identities and binary normal forms for the minus-identity four-commutator stratum."""
from itertools import combinations, permutations, product

import sympy as sp


PAIRS = tuple(combinations(range(4),2))
WORDS = tuple(product(range(4),repeat=4))


def signed_volume(word):
    if len(set(word))!=4:
        return 0
    return (-1)**sum(x>y for x,y in combinations(word,2))


def mixed_tensor(matrix):
    values = {}
    for word in WORDS:
        coefficient = 0
        for place,index in enumerate(word):
            for old in range(4):
                coefficient += (-1)**place*matrix[index,old]*signed_volume(word[:place]+(old,)+word[place+1:])
        values[word] = coefficient
    return values


def compound(f,g):
    return sp.Matrix([[f[i,l]*g[j,m]+g[i,l]*f[j,m]-f[i,m]*g[j,l]-g[i,m]*f[j,l]
                       for l,m in PAIRS] for i,j in PAIRS])


def mixed_dimension():
    dihedral = set()
    cyclic = set()
    for word in WORDS:
        rotations = [word[i:]+word[:i] for i in range(4)]
        cyclic.add(min(rotations))
        dihedral.add(min(rotations+[w[::-1] for w in rotations]))
    assert (len(cyclic),len(dihedral))==(70,55)
    endomorphisms = []
    for i,j in product(range(4),repeat=2):
        e = sp.zeros(4)
        e[i,j] = 1
        q = mixed_tensor(e)
        assert all(q[w]==q[w[1:]+w[:1]]==-q[(w[1],w[0],w[3],w[2])] for w in WORDS)
        endomorphisms.append(sp.Matrix([q[w] for w in WORDS]))
    assert sp.Matrix.hstack(*endomorphisms).rank()==15


def cyclic_and_singular():
    pairset = tuple(combinations(range(4),2))+tuple((i,i) for i in range(4))
    index = {pair:i for i,pair in enumerate(pairset)}
    def symmetric(i,j,k,l):
        u,v = sorted((index[tuple(sorted((i,j)))],index[tuple(sorted((k,l)))]))
        return sp.Symbol(f"s_{u}_{v}")
    tensor = {(i,j,k,l):symmetric(i,j,k,l)+symmetric(i,l,j,k)-symmetric(i,k,j,l)
              for i,j,k,l in WORDS}
    for w in WORDS:
        i,j,k,l = w
        assert tensor[w]==tensor[(j,k,l,i)]
        assert (tensor[w]+tensor[(j,i,k,l)])/2==symmetric(i,j,k,l)
    alpha,beta = sp.symbols("alpha beta")
    f = sp.zeros(4)
    g = sp.zeros(4)
    f[0,2] = f[2,0] = g[1,2] = g[2,1] = 1
    f[3,3],g[3,3] = alpha,beta
    matrix = compound(f,g)
    assert matrix[:,PAIRS.index((0,2))]==-sp.eye(6)[:,PAIRS.index((1,2))]
    assert matrix[:,PAIRS.index((1,2))]==-sp.eye(6)[:,PAIRS.index((0,2))]
    generators = sp.Matrix(sp.symbols("a b c d"))
    assert ((generators.T*(beta*f-alpha*g)*generators)[0]
            -2*generators[2]*(beta*generators[0]-alpha*generators[1])).expand()==0


def normal_forms():
    s,t,r = sp.symbols("s t r")
    secant = sp.diag(s,t)
    double_zero = sp.Matrix([[0,s],[s,0]])
    double_one = sp.Matrix([[t,s],[s,0]])
    assert secant.det()==s*t
    assert double_zero.det()==double_one.det()==-s*s
    assert double_zero.subs({s:0,t:1}).rank()==0
    assert double_one.subs({s:0,t:1}).rank()==1
    # Four distinct roots are paired as {0,infinity} and {1,r}.
    cross_values = set()
    roots = [sp.Matrix(w) for w in ((0,1),(1,0),(1,1),(r,1))]
    bracket = lambda u,v: sp.det(sp.Matrix.hstack(roots[u],roots[v]))
    for i,j,k,l in permutations(range(4)):
        if {i,j} not in ({0,1},{2,3}):
            continue
        cross_values.add(sp.factor(bracket(i,k)*bracket(j,l)/(bracket(i,l)*bracket(j,k))))
    assert cross_values=={r,1/r}
    # A split pencil with opposite reciprocal Cayley roots has full cross block.
    z,w = sp.symbols("z w",nonzero=True)
    cayley = sp.diag(z,1/z,w,1/w)
    exterior = sp.diag(*(cayley[i,i]*cayley[j,j] for i,j in PAIRS))
    cross = [PAIRS.index((i,j)) for i in (0,1) for j in (2,3)]
    determinant = (sp.eye(6)-exterior).extract(cross,cross).det()
    assert sp.factor(determinant-(z-w)**2*(z*w-1)**2/(z*z*w*w))==0


if __name__=="__main__":
    mixed_dimension()
    cyclic_and_singular()
    normal_forms()
    print("PASS scalar minus four commutators: complete mixed module, cyclic reconstruction, singular and split pencils")
