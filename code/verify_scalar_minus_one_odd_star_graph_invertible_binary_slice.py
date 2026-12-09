"""The diagonal B=0 slice, its rank-drop divisor and its two square-root charts."""

from itertools import product

import sympy as sp

from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions
from verify_scalar_minus_one_odd_star_graph_invertible_fixed import localized_rank
from verify_scalar_minus_one_odd_star_graph_invertible_orbits import cyclic_tensor

words = [u+v for u,v in product('xyzt', repeat=2)]


def relations(A, c, j, s, f):
    g = -s-j
    return [
        {'xy':1, 'zt':s}, {'yx':1, 'tz':-s},
        {'xz':1, 'zx':-1, 'yz':-f, 'zy':f, 'zt':g, 'tz':-g},
        {'xt':1, 'tx':1, 'yz':c, 'zy':-c, 'zt':-f*c*s, 'tz':f*c*s},
        {'yt':1, 'ty':1, 'zt':-c*s, 'tz':c*s},
        {'xx':A, 'yy':c+A*f*f, 'yz':-c, 'zy':c, 'zz':1, 'tt':j,
         'zt':A*f*s, 'tz':-A*f*s}]


def native_and_boundary():
    A, j, f, v = sp.symbols('A j f v')
    c = 1/(1-A*j)
    s = 1/(c*(A-c))
    top = cyclic_tensor(A,0,c,2*c*f,sp.eye(2),j,0,-s-j)
    change = sp.eye(4)
    change[1,0] = -f
    sq = sp.kronecker_product(change, change)
    top = sq*top*sq.T
    R = sp.Matrix([[r.get(w,0) for r in relations(A,c,j,s,f)] for w in words])
    piv = [words.index(w) for w in ('xy','yx','xz','xt','yt','zz')]
    assert R[piv,:] == sp.eye(6)
    assert (R*top[piv,:]-top).applyfunc(sp.cancel).is_zero_matrix

    # After x,t are scaled by f, the equations depend on f through f^2 only.
    F, c = sp.symbols('F c')
    j = (c-1)/(A*c)
    s = 1/(c*(A-c))
    g = -s-j
    value = sp.factor(c*g*g/(j-A*g*g))
    scaled = []
    for row, power in zip(relations(A,c,j,s,f), (1,1,1,0,1,0)):
        out = {}
        for word, coeff in row.items():
            term = sp.expand(coeff*f**(sum(letter in 'xt' for letter in word)-power))
            polynomial = sp.Poly(term,f)
            assert all(exp[0]%2 == 0 for exp, _ in polynomial.terms())
            out[word] = sp.factor(sum(b*F**(e[0]//2) for e,b in polynomial.terms()).subs(F,value))
        scaled.append(out)
    assert dimensions(scaled,[A,c],5) == [1,4,10,20,35,59]
    assert dimensions(relations(0,1,1/v**2,-1,v-1/v),[v],5) == [1,4,10,20,35,59]


def filtration(repeated, second):
    h,c,f = sp.symbols('h c f')
    if repeated:
        A, c, j = sp.S.Zero, sp.S.One, 1/h**2
    else:
        if second:
            # Here the independent parameter d is A*f in the original forms.
            d = sp.Symbol('d')
            A = (h*h*(c-1)-c*d*d)/c**2
            f = d/A
        else:
            A = -h*h
        j = (c-1)/(A*c)
    s = 1/(c*(A-c))
    g = -s-j
    determinant = sp.factor(j*f*f-g*g*(c+A*f*f))
    inverted = set()
    units = [c,j,A-c,determinant]
    if not repeated:
        units += [A,c-1]
    else:
        units += [h]
    for unit in units:
        inverted.update(b for b,_ in sp.factor_list(sp.cancel(unit).as_numer_denom()[0])[1])

    rel = [sp.Matrix(4,4,[r.get(w,0) for w in words]) for r in relations(A,c,j,s,f)]
    x,y,z,t = sp.eye(4).columnspace()
    if second:
        first, partner = y+h*t,y-h*t
        base, extra, extra2 = first,t,(f+j*h)*x+z-(A*f+h)*t
        other, more, next_hyperplane = (x,z),z,(x,z,y)
        pairs = ((first,partner),(partner,first))
    else:
        u = 0 if repeated else h
        first, partner = x+u*z,x-u*z
        base, extra, extra2 = partner,z,-y+(c-f*u)*z+c*u*t
        other, more, next_hyperplane = (y,t),y,(y,t,z)
        pairs = ((first,first),(partner,partner))

    steps = ((first,extra,(base,extra2)),(base,extra2,other))
    check_filtration_half(rel,pairs,steps,more,next_hyperplane,inverted)


def check_filtration_half(rel,pairs,steps,more,next_hyperplane,inverted):
    """Check two successive plane colons and the hyperplane containing the first."""
    def left(q):
        return sp.Matrix.vstack(*(q.T*M for M in rel))
    def right(q):
        return sp.Matrix.vstack(*(q.T*M.T for M in rel))

    for line, annihilator in pairs:
        localized_rank(left(line),3,inverted)
        localized_rank(right(line),3,inverted)
        assert (left(line)*annihilator).applyfunc(sp.cancel).is_zero_matrix
    for l,b,target in steps:
        localized_rank(left(l).row_join(left(b)),5,inverted)
        localized_rank(right(l).col_join(right(b)),4,inverted)
        localized_rank(left(l).row_join(left(b)*sp.Matrix.hstack(*target)),3,inverted)
    first,extra,_ = steps[0]
    plane = left(first).row_join(left(extra))
    localized_rank(plane.row_join(left(more)),6,inverted)
    localized_rank(plane.row_join(left(more)*sp.Matrix.hstack(*next_hyperplane)),5,inverted)


if __name__ == '__main__':
    native_and_boundary()
    for repeated,second in product((False,True), repeat=2):
        filtration(repeated,second)
    print('PASS native B=0 slice, both quintic exclusions and all closed-point colon ranks')
