"""All normalized antidiagonal candidates with nonzero second vertical coefficient."""

from itertools import product

import sympy as sp

from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions
from verify_scalar_minus_one_odd_star_graph_invertible_fixed import localized_rank
from verify_scalar_minus_one_odd_star_graph_invertible_orbits import cyclic_tensor

v,k,C = sp.symbols('v k C')
g = k*(k-v**2)/(k+v**2)
e = g+k
n = e/k
F = v*(v**4-(1+8*C)*k**2)+4*k*(v**2-k)
words = [u+w for u,w in product('xyzt',repeat=2)]


def relations():
    return [
        {'zx':1,'xz':-1,'zt':-g,'tz':g},
        {'xy':1,'yx':-1,'tz':-e,'zt':-e},
        {'tx':1,'xt':1,'yz':1,'zy':-1},
        {'ty':1,'yt':1,'zt':n,'tz':-n},
        {'xx':1/k,'tx':1,'xt':1,'yy':1,'tt':k},
        {'xx':-1/e,'xy':1/k,'yx':1/k,'yy':2*C,'zz':1,
         'tt':-k+k**2/e,'zt':-n,'tz':n}]


def native_and_boundary():
    B = C**2+1/k
    A = B*C-1/e
    j = -(C+1)*k+k**2/e
    top = cyclic_tensor(A,B,C,1,sp.Matrix([[0,1],[1,0]]),j,k,g)
    change = sp.eye(4)
    change[0,1] = -C
    square = sp.kronecker_product(change,change)
    top = square*top*square.T
    rows = sp.Matrix([[r.get(w,0) for r in relations()] for w in words])
    piv = [words.index(w) for w in ('zx','xy','tx','ty','yy','zz')]
    coeff = rows[piv,:].inv()*top[piv,:]
    assert rows[piv,:].det() == 1
    assert (rows*coeff-top).applyfunc(sp.cancel).is_zero_matrix

    boundary = sp.solve(F,C)[0]
    specialized = [{w:sp.factor(sp.sympify(b).subs(C,boundary)) for w,b in r.items()}
                   for r in relations()]
    assert dimensions(specialized,[k,v],5) == [1,4,10,20,35,59]


def check_flag(rel,pairs,steps,hyperplane,inverted):
    """Certify the four line and plane colons and the final hyperplane step."""
    def left(q):
        return sp.Matrix.vstack(*(q.T*M for M in rel))
    def right(q):
        return sp.Matrix.vstack(*(q.T*M.T for M in rel))

    for line,annihilator in pairs:
        assert (left(line)*annihilator).applyfunc(sp.cancel).is_zero_matrix
        localized_rank(left(line),3,inverted)
        localized_rank(right(line),3,inverted)
    for line,added,target in steps:
        localized_rank(left(line).row_join(left(added)),5,inverted)
        localized_rank(right(line).col_join(right(added)),4,inverted)
        localized_rank(left(line).row_join(left(added)*sp.Matrix.hstack(*target)),3,inverted)
    line,added,third = hyperplane
    plane = left(line).row_join(left(added))
    localized_rank(plane.row_join(left(third)),6,inverted)
    localized_rank(plane.row_join(left(third)*sp.Matrix.hstack(*hyperplane)),5,inverted)


def filtration():
    x,y,z,t = sp.eye(4).columnspace()
    p = t+g*x+n*v*y
    r = t+g*x-n*v*y
    q = t-k*x+v*z
    u = t-k*x-v*z
    b = n*v*x+n*y+z
    d = n*v*x-n*y+z
    steps = [(p,y,(u,b)),(u,b,(q,z)),(q,z,(p,d)),(p,d,(p,y))]
    rel = [sp.Matrix(4,4,[r.get(w,0) for w in words]) for r in relations()]
    inverted = {f for value in [k,k+v**2,F,F.subs(v,-v)] for f,_ in sp.factor_list(value)[1]}
    check_flag(rel,[(p,q),(q,r),(r,u),(u,p)],steps,(p,y,z),inverted)


if __name__ == '__main__':
    native_and_boundary()
    filtration()
    print('PASS antidiagonal native top, quintic divisor and all remaining flag ranks')
