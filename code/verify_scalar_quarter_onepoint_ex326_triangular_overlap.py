"""The cubic overlap for every triangular-net endpoint basis."""
from itertools import product
from sympy import I, Matrix, factor, symbols


def overlap(v):
    pairs = list(product(range(3),repeat=2))
    cubics = list(product(range(3),repeat=3))
    r = []
    for i in range(3):
        f = {}
        for j,c in [((i+1)%3,1),((i+2)%3,v[i])]:
            f[j,i] = c
            f[i,j] = I*c
        r.append(f)
    return Matrix([[int(x==a)*r[b].get((y,z),0) for a,b in pairs]+
                   [-int(z==a)*r[b].get((x,y),0) for a,b in pairs] for x,y,z in cubics])


def main():
    t = symbols('t')
    family = overlap((1,1,t))
    rows = [1,2,3,4,5,6,7,8,9,10,11,12,14,15,16,19,20,21]
    assert factor(family[rows,:].det())==-32*I*t*(t*t+1)
    assert all(family.subs(t,v).rank()==18 for v in (0,I,-I))
    assert overlap((1,0,0)).rank()==18
    basis = overlap((0,0,0)).nullspace()
    assert len(basis)==1
    v = basis[0]
    left,right = Matrix(3,3,v[:9]),Matrix(3,3,v[9:])
    assert left==right and left.det()!=0
    print('PASS. The only triangular-net endpoint frame with a cubic overlap gives the full-rank cyclic cubic.')


if __name__=='__main__':
    main()
