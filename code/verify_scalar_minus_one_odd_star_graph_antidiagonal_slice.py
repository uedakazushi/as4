"""The antidiagonal slice with zero second vertical coefficient at every closed point."""

from itertools import product

import sympy as sp

from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions
from verify_scalar_minus_one_odd_star_graph_invertible_binary_slice import check_filtration_half
from verify_scalar_minus_one_odd_star_graph_invertible_orbits import cyclic_tensor

words = [u+v for u,v in product('xyzt',repeat=2)]


def relations(c, M):
    g,j = 1/c,(c+1)/c**2
    return [
        {'xy':1, 'zt':g}, {'yx':1, 'tz':-g},
        {'yz':1, 'zy':-1, 'zt':g, 'tz':-g},
        {'yt':1, 'ty':1, 'zt':-1, 'tz':1},
        {'xt':1, 'tx':1, 'xz':-c, 'zx':c, 'zt':1, 'tz':-1},
        {'xx':c, 'yy':M, 'zz':1, 'tt':j, 'xz':c, 'zx':-c, 'zt':-1-g, 'tz':1+g}]


def native_and_boundary():
    A,c = sp.symbols('A c')
    j,g = (c+1)/c**2,1/c
    tensor = cyclic_tensor(A,1,c,0,sp.Matrix([[0,1],[1,0]]),j,0,g)
    change = sp.Matrix([[0,1,0,0],[1,-g/2,0,0],[0,0,1,0],[0,0,0,1]])
    square = sp.kronecker_product(change,change)
    tensor = square*tensor*square.T
    rows = sp.Matrix([[r.get(w,0) for r in relations(c,A-3*g/4)] for w in words])
    pivots = [words.index(w) for w in ('xy','yx','yz','yt','xt','zz')]
    assert rows[pivots,:] == sp.eye(6)
    assert (rows*tensor[pivots,:]-tensor).applyfunc(sp.cancel).is_zero_matrix
    assert dimensions(relations(c,c+1),[c],5) == [1,4,10,20,35,59]


def filtration(second):
    c, u, v, M = sp.symbols('c u v M')
    x,y,z,t = sp.eye(4).columnspace()
    if second:
        M = (c+1)*v**2/c**2
        line, partner = y+v*t, y-v*t
        added = x+z-c*t
        pairs = ((line,partner),(partner,line))
        steps = ((line,t,(line,added)),(line,added,(x,z)))
        more, hyperplane = z, (x,z,y)
        units = (c,c+1,c-v,c+v)
    else:
        c = -u**2
        line, other = x+u*z, x-u*z
        added = (u-1)*x/u**3+t
        pairs = ((line,line),(other,other))
        steps = ((line,z,(other,added)),(other,added,(y,t)))
        more, hyperplane = y, (y,t,z)
        units = (c,c+1)
    rel = [sp.Matrix(4,4,[r.get(w,0) for w in words]) for r in relations(c,M)]
    inverted = {f for value in units for f,_ in sp.factor_list(value)[1]}
    check_filtration_half(rel,pairs,steps,more,hyperplane,inverted)


if __name__ == '__main__':
    native_and_boundary()
    filtration(False)
    filtration(True)
    print('PASS antidiagonal native relations, quintic boundary and both uniform filtration charts')
