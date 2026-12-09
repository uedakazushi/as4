"""The zw curve in the transverse-parent component and the rigid U21 zero orbit."""
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_two_point_b2s_word_model import word_model
from scalar_quarter_two_point_b2s_zw_final_family import family
from verify_moduli_nil22_retwists import theta_ranks


def zw():
    model = word_model('zw')
    values = family(1,3)
    def entry(j,k):
        word = ''.join('xyzw'[a] for a in (j//4,j%4,k//4,k%4))
        return model[word].subs(values).expand()
    top = sp.Matrix(16,16,entry)
    x,y,z,w = sp.eye(4).columnspace()
    basis = sp.Matrix.hstack(z,w-y/4,w,z+(y-x)/4)
    assert basis.det()
    change = sp.kronecker_product(basis,basis)
    table = (change.T*top*change).applyfunc(sp.expand)
    e = sp.eye(16)
    parents = sp.Matrix.hstack(e[:,0],e[:,1]-sp.I*e[:,4],e[:,10],e[:,11]-sp.I*e[:,14])
    assert (table*parents).applyfunc(sp.expand) == sp.zeros(16,4)
    assert [table[a,b] for a,b in ((2,3),(2,6),(1,11),(1,6))] == [
        sp.I/2,sp.Rational(1,4),5*(1+sp.I)/16,sp.Rational(5,16)]
    words = [2,3,8,9,1,11]
    assert table[words,words].det()
    rel = table[:,table.rref()[1]].to_DM().convert_to(sp.QQ_I)
    assert theta_ranks(rel) == (44,42)


def zero_orbit():
    k = sp.GF(97)
    root = k(14)
    assert root**2 == k(2)
    for i in (k(22),k(-22)):
        assert i*i == -k.one
        zeta = (k.one+i)/root
        columns = [
            {(1,2):k.one,(3,1):zeta}, {(1,3):k.one,(2,1):-zeta},
            {(0,0):k.one,(2,3):-root,(3,2):root},
            {(0,2):k.one,(2,0):-i,(1,1):i-k.one},
            {(0,3):k.one,(3,0):i}, {(2,2):k.one,(3,3):k.one}]
        entries = {(4*a+b,j):co for j,col in enumerate(columns) for (a,b),co in col.items()}
        relation = DomainMatrix.from_dok(entries,(16,6),k)
        assert theta_ranks(relation) == (44,45)


def ab_limit():
    from scalar_quarter_fixed_projection_kernel import PAIRS, Y
    from verify_cy_three_commutators_reduction import tensor_quad
    from verify_scalar_large_commutators import K as wedges

    root = Path(__file__).resolve().parents[1]
    source = root/'certificates/scalar_quarter_two_point_unbalanced_double_curve_rational_candidates_certificate.json'
    z = sp.Symbol('z')
    data = json.loads(source.read_text())['polynomial_kernel_column_3z_scaled']
    middle = sp.zeros(12)
    for (j,k), coeff in zip(PAIRS,data,strict=True):
        middle[j,k] = sp.sympify(coeff)
        middle[k,j] = -middle[j,k]
    a,b,c,d = Y
    first = [b*c,b*d,a*a,a*c-b*b,a*d]
    q = c*c+d*d+(z-z**3)*a*b+a*c
    frame = sp.Matrix.hstack(*[tensor_quad(u) for u in first+[q]],*[sp.I*u for u in wedges])
    curve = (frame*middle*frame.T).applyfunc(sp.expand)
    # After z=1/e, each coefficient of e is obtained by reversing this polynomial.
    weight, sign = (2,1,0,0),(1,-1,1,-1)
    limit = sp.zeros(16)
    for (j,k),value in curve.todok().items():
        word = (j//4,j%4,k//4,k%4)
        total = sum(weight[x] for x in word)
        assert sp.degree(value,z) <= total
        limit[j,k] = sp.prod(sign[x] for x in word)*value.coeff(z,total)
    coeff = sp.Matrix([[-3,0,6,6,-3,3],[0,0,0,0,-3,0],[2,0,-4,-1,0,4],
                       [-3,0,0,3,-3,6],[0,-3,-4,1,3,2],[-2,0,0,2,0,-2]])
    target = sp.Matrix.hstack(*[tensor_quad(u) for u in first+[c*c+d*d+a*b]])
    target += sp.I/6*sp.Matrix.hstack(*wedges)*coeff
    assert limit.rank() == target.rank() == limit.row_join(target).rank() == 6


if __name__ == '__main__':
    zw()
    zero_orbit()
    ab_limit()
    print('PASS transverse zw chart, its unique smooth component, both rigid zero orbits, and the fixed ab orbit at infinity')
