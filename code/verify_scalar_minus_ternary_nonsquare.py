"""Degree-three/four checks for the exceptional cyclic ternary presentations."""
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def relation(*terms):
    return dict(terms)


def degree_dimension(rows,degree):
    words = list(product(range(3),repeat=degree))
    columns = {word:i for i,word in enumerate(words)}
    data = {}
    for position in range(degree-1):
        for prefix in product(range(3),repeat=position):
            for suffix in product(range(3),repeat=degree-position-2):
                for row in rows:
                    data[len(data)] = {columns[prefix+pair+suffix]:sp.QQ(val) for pair,val in row.items()}
    mat = DomainMatrix.from_dod(data,(len(data),len(words)),sp.QQ)
    return len(words)-mat.rank()


def verify():
    x,y,z = range(3)
    yz = relation(((y,z),1))
    zx = relation(((z,x),1))
    xy = relation(((x,y),1))
    square = relation(((z,z),1))
    mixed = {(i,j):1 for i in (y,z) for j in (y,z)}
    rows = {
        "P9": [yz,zx|mixed,xy|mixed],
        "P10": [square,relation(((y,y),1)),relation(((x,z),1),((z,x),1))],
        "P11": [relation(((i,i),1)) for i in (x,y,z)],
        "P12": [yz,zx,xy],
        "P13": [square,relation(((y,z),1),((z,y),1)),
                relation(((x,z),1),((z,x),1),((y,y),1))],
        "P14": [yz,zx,xy|square],
    }
    expected = {"P9":(10,17),"P10":(12,24),"P11":(12,24),
                "P12":(12,24),"P13":(12,24),"P14":(11,21)}
    for name,relations in rows.items():
        assert tuple(degree_dimension(relations,n) for n in (3,4))==expected[name]
    alpha,beta,gamma = sp.symbols("alpha beta gamma")
    differences = sp.diag(alpha,beta,gamma)
    constraints = (differences[0,:]-differences[1,:]).col_join(differences[1,:]-differences[2,:])
    minors = [sp.factor(constraints[:,cols].det()) for cols in ([0,1],[0,2],[1,2])]
    assert set(minors)=={beta*gamma,alpha*beta,-alpha*gamma}
    print("PASS P9--P14 degree-three/four quotient dimensions and P12 central multiplication ranks")


if __name__=="__main__":
    verify()
