"""Cubic dependencies and the commutative quadratic dual on three square lines."""
from itertools import combinations, product
import sympy as sp


def cubic_dependence():
    # In F/(x^2-y^2,y^2-z^2) each square is the same central q.
    # Non-repeating words and q times a single letter form a degree-three basis.
    letters = range(3)
    pairs = [(1,2),(2,0),(0,1)]
    diagonal = sp.symbols("a b c")
    off = sp.symbols("d e f")
    D = sp.Matrix([[diagonal[0],off[0],off[1]],
                   [off[0],diagonal[1],off[2]],
                   [off[1],off[2],diagonal[2]]])
    weights = sp.symbols("p:3")
    sums = {}
    def insert(word,value):
        i,j,k = word
        reduced = (k,) if i==j else (i,) if j==k else word
        sums[reduced] = sums.get(reduced,0)+value
    for i,j in product(letters,repeat=2):
        a,b = pairs[j]
        coeff = weights[i]*D[i,j]
        for word,sign in [((a,b,i),1),((b,a,i),-1),((i,a,b),-1),((i,b,a),1)]:
            insert(word,sign*coeff)
    vars_ = [weights[i]*D[i,j] for i,j in product(letters,repeat=2)]
    rows = sp.Matrix([[sp.expand(entry).coeff(x) for x in vars_] for entry in sums.values()])
    assert rows.rank()==8
    assert rows.nullspace()==[sp.Matrix([1,0,0,0,1,0,0,0,1])]


def clifford_net():
    a,b,c = sp.symbols("a b c")
    gamma = 1+a*b+b*c+c*a
    # Generators in order v,x,y,z; encode their three binary degrees as masks.
    colors = [7,1,2,4]
    def twist(i,j):
        left,right = colors[i],colors[j]
        return (-1)**sum(((left>>l)&1)*((right>>s)&1) for s,l in combinations(range(3),2))
    def vector(entries):
        return [entries.get((i,j),0) for i,j in product(range(4),repeat=2)]
    relations = []
    for i,j,k,coef in [(1,2,3,a),(2,3,1,b),(3,1,2,c)]:
        relations.append(vector({(0,i):1,(i,0):1,(j,k):-coef,(k,j):coef}))
    relations.extend(vector({(1,1):1,(j,j):-1}) for j in (2,3))
    relations.append(vector({(0,0):1,(1,1):-gamma}))
    twisted = sp.Matrix([[twist(i,j)*row[4*i+j] for i,j in product(range(4),repeat=2)]
                         for row in relations])
    assert all(row.reshape(4,4).is_symmetric() for row in (twisted.row(i) for i in range(6)))
    dual = [vector({(j,j):1 for j in (1,2,3)}|{(0,0):-gamma})]
    for i,j,k,coef in [(1,2,3,a),(2,3,1,b),(3,1,2,c)]:
        dual.append(vector({(0,i):coef,(j,k):1}))
    assert (twisted*sp.Matrix(dual).T).applyfunc(sp.expand)==sp.zeros(6,4)
    assert sp.expand((a*b+b*c+c*a)-gamma)==-1
    assert twist(0,0)==-1
    print("PASS cubic dependency kernel and three-square Clifford quadrics")


if __name__=="__main__":
    cubic_dependence()
    clifford_net()
