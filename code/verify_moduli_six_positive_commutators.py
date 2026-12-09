"""Order-three character tests on rank-three odd minus-identity bases."""
from collections import Counter
from itertools import combinations_with_replacement, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_six_even_markings import pair


def nil_flag():
    x,y,z,t=sp.eye(4).columnspace()
    conditions=(t-y,t-z,t+y-2*z,y+z-2*x,z+t-2*x,y-z)
    for mask in product((0,1),repeat=6):
        a,c,p,l,m,f=mask
        if not (c or a and p) or not (l or m):
            continue
        constraints=sp.Matrix.vstack(*(row.T for row,on in zip(conditions,mask) if on))
        if constraints.rank()<3:
            continue
        for weights in product(range(3),repeat=4):
            if weights[0] or len(set(weights))<3:
                continue
            assert any(int(i)%3 for i in constraints*sp.Matrix(weights))


def zero_square():
    letters=sp.symbols('v x y z')
    v,*horizontal=letters
    rows=((0,1,2,0),(1,0,2,0),(1,0,0,2),(0,0,1,2))
    def orbit(w):
        v,x,y,z=w
        return {tuple(i*h%3 for h in u) for u in ((v,x,y,z),(v,y,x,z)) for i in (1,2)}
    assert set.union(*(orbit(w) for w in rows))=={w for w in product(range(3),repeat=4)
                                                    if Counter(w)==Counter([0,0,1,2])}
    for row in rows:
        vw,*hw=row
        b=sp.zeros(3)
        d=sp.zeros(3)
        chars={}
        for i,j in combinations_with_replacement(range(3),2):
            key=horizontal[i]+horizontal[j]
            if (hw[i]+hw[j]+vw+hw[2])%3==0:
                entry=sp.Symbol(f'b{i}{j}')
                b[i,j]=b[j,i]=entry
                chars[entry]=key+horizontal[2]-sum(horizontal)
            if (hw[i]+hw[j]+2*vw)%3==0:
                entry=sp.Symbol(f'd{i}{j}')
                d[i,j]=d[j,i]=entry
                chars[entry]=key+v-sum(horizontal)
        if hw[2]==0:
            chars[sp.Symbol('alpha')]=2*v+horizontal[2]-sum(horizontal)
        l=b*sp.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
        residual=(d+l*d*l.T).applyfunc(sp.factor)
        bxy=sp.Symbol('b01')
        if row==rows[0]:
            assert residual[2,2]==d[2,2] and sp.expand(residual[0,1]-(1-bxy**2)*d[0,1])==0
            del chars[d[2,2]],chars[d[0,1]]
        elif row==rows[1]:
            assert residual[1,1]==sp.factor((1+bxy**2)*d[1,1])
            # d_yy=0 or b_xy != 0 and x and z can be sheared.
            for key in (d[1,1],b[1,2]):
                eqs=[value for variable,value in chars.items() if variable!=key]
                assert sp.linear_eq_to_matrix(eqs,letters)[0].rank()<=2
            continue
        elif row==rows[2]:
            assert residual[2,2]==d[2,2]
            del chars[d[2,2]]
        else:
            assert residual[1,2]==d[1,2]
            del chars[d[1,2]]
        assert sp.linear_eq_to_matrix(list(chars.values()),letters)[0].rank()<=2


def two_marked_points():
    comm=lambda i,j:pair(i,j,-1)
    cols=[comm(0,1),comm(1,2)-pair(0,0),comm(2,0)-pair(1,1)-pair(3,3),
          pair(3,0),pair(3,1),pair(3,2)]
    matrix=sp.Matrix.hstack(*cols)
    for mark in ((1,0,2,0),(2,0,1,0)):
        twist=sp.Matrix(16,6,lambda i,j:matrix[i,j]*pow(35,mark[i%4],97))
        assert theta_ranks(DomainMatrix.from_Matrix(twist).convert_to(sp.GF(97)))==(44,43)


if __name__=='__main__':
    nil_flag()
    zero_square()
    two_marked_points()
    print('PASS nil flags, four star characters, two rigid marked orbits (44,43).')
