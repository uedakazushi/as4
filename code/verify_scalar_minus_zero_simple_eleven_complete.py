"""Exclude a single missing arrow by comparing its source star and target triangle."""
import sympy as sp

from verify_scalar_minus_zero_simple_four_binary_projection import OPEN_POLY, RING, singular
from verify_scalar_minus_zero_simple_one_binary import Q, SPECTRUM, W, Z, arrow, native_blocks
from verify_scalar_minus_zero_simple_ten_singular_sources import (
    ALPHA, SHAPE, centroid_fibre, centroid_shape, cofactors, conditions, pencil, spectral_rows, spectral_vectors,
)


def square_minor(rows):
    matrix = [[r.get(i, RING.constant(0)) for i in range(len(rows))] for r in rows]
    previous, sign = RING.constant(1), 1
    for i in range(len(rows)-1):
        if not matrix[i][i]:
            j = next(j for j in range(i+1, len(rows)) if matrix[j][i])
            matrix[i], matrix[j] = matrix[j], matrix[i]
            sign *= -1
        pivot = matrix[i][i]
        for j in range(i+1, len(rows)):
            value = matrix[j][i]
            for k in range(i+1, len(rows)):
                matrix[j][k] = (pivot*matrix[j][k]-value*matrix[i][k])/previous
        previous = pivot
    return sign*matrix[-1][-1]


def outside_centroid(polys):
    degree_five = spectral_rows(polys, 5)
    degree_six = spectral_rows(polys, 6)
    assert (len(degree_five), len(degree_six)) == (11, 26)
    z, w = RING.gens()
    units = OPEN_POLY*(1+z+w)
    determinants = []
    for indices in ((1, 2, 24, 11, 5, 9, 8), (19, 6, 25, 1, 18, 5, 13)):
        h = square_minor([degree_six[i] for i in indices])
        assert h
        while not (factor := h.gcd(units)).is_constant():
            h = h/factor
        determinants.append(h/h.leading_coefficient())
    assert [h.total_degree() for h in determinants] == [39, 42]
    src = ('LIB "elim.lib";ring R=0,(z,w),dp;short=0;option(redSB);module M='+
           spectral_vectors(degree_five)+';module A=gen(1);ideal J=matrix(modulo(A,M));'+
           'ideal G=std(sat(J,ideal('+str(units)+'))[1]);ideal I='+','.join(map(str, determinants))+
           ';ideal V=std(G+reduce(I,G));ideal S=std(sat(V,ideal('+str(units)+'))[1]);'+
           'print("RESULT");print(reduce(z*w+z-w^2-1,S));print(reduce(z+w^3-w^2,S));')
    assert singular(src).splitlines() == ['0', '0']


def source():
    data = pencil()
    cof = cofactors(data[-1])
    polys = conditions(data, cof, None)
    outside_centroid(polys)
    centroid_shape(cof)
    centroid_fibre(data, None)
    # Off the centroid line the two bounds imply z=w^2-w^3 and w^4=-1.
    src = ('LIB "elim.lib";ring R=(0,a),(s),dp;minpoly=a^4+1;poly w=a;poly z=w^2-w^3;ideal I='+
           ','.join(map(str, polys))+';ideal G=std(sat(I,ideal(s*(s+1)))[1]);'+
           'print("RESULT");print(reduce(1,G));')
    assert singular(src) == '0'


def target_triangle():
    _, gram, mixed, curve = native_blocks(SPECTRUM)
    front, rear = (0, 1, 3), (5, 4, 2)
    sign = sp.diag(-1, 1, 1)
    missing = {arrow((0, 3)): 0}
    assert curve.extract(front, front).xreplace(missing) == sign*gram.extract(front, front).xreplace(missing)*sign
    assert curve.extract(rear, rear) == gram.extract(rear, rear)
    prod_source = (1-Z)**2*(1-W)**2*(Z-W)**2
    prod_triangle = W**2*(W-1)**2*(W-Z)**2
    assert sp.factor(prod_source-prod_triangle+(1-W)**2*(Z-W)**2*(W+Z-1)*(W-Z+1)) == 0
    h = gram.extract(front, rear)
    m = curve.extract(rear, front)*sign
    p = [1/mixed[i, j] for i, j in zip(front, rear)]
    y = [sign[k, k]/mixed[j, i] for k, (i, j) in enumerate(zip(front, rear))]
    assert sp.cancel(1/y[0]-1/y[1]) == 1-Z
    assert sp.cancel(1/p[0]+1/p[1]) == Z-1
    fixed = {Q[2]: Q[0]+Q[1]-ALPHA*(W-Z-1)}
    for i in (0, 1):
        fixed[h[2, i]] = ALPHA/y[i]-h[i, i]-h[1-i, i]
    total = (ALPHA/y[2]-h[2, 2]).xreplace(fixed)
    difference = (ALPHA/p[2]-m[2, 2]).xreplace(fixed)
    fixed[h[0, 2]], fixed[h[1, 2]] = (total-difference)/2, (total+difference)/2
    h, m = h.xreplace(fixed), m.xreplace(fixed)
    n = sp.ones(3, 1)
    assert (h.T*n-sp.diag(*[1/v for v in y])*n*ALPHA).applyfunc(sp.cancel) == sp.zeros(3, 1)
    assert (sp.diag(*p)*m*n-n*ALPHA).applyfunc(sp.cancel) == sp.zeros(3, 1)
    variables = (*Q[:2], h[1, 0], h[0, 1], ALPHA)
    a = sp.Matrix([[1, 0, -1], [0, SHAPE, -SHAPE], [-1, -SHAPE, 1+SHAPE]])
    top = a*sp.diag(*p)*m+h*sp.diag(*y)*a
    data = a, h, m, p, y, top
    cof = cofactors(top, variables)
    polys = conditions(data, cof, None, variables, (4, 4), ((1, 1, 1),)*3)
    assert len(polys) == 16
    src = ('LIB "elim.lib";ring R=0,(s,z,w),dp;ideal I='+','.join(map(str, polys))+
           ';ideal G=std(sat(I,ideal(z*w*(z-1)*(w-1)*(z-w)*(z+w-1)*(z-w-1)*(z-w+1)*s*(1+s)))[1]);'+
           'print("RESULT");print(reduce(1,G));')
    assert singular(src) == '0'


def two_coordinate_kernel():
    _, gram, _, curve = native_blocks(SPECTRUM)
    front, rear = (0, 1, 2), (5, 4, 3)
    n = sp.Matrix([1, -1, 0])
    h, m = gram.extract(front, rear), curve.extract(rear, front)
    assert (h.T*n)[2] == arrow((1, 3))-arrow((2, 3))
    assert (m*n)[2] == -arrow((1, 3))-arrow((2, 3))


def check():
    two_coordinate_kernel()
    source()
    target_triangle()
    print('PASS: both singular alternatives for one missing arrow are excluded over QQ.')


if __name__ == '__main__':
    check()
