"""Uniform normal words and rational witness for the complementary-null binary chart."""
import sympy as sp
from flint import fmpq

from verify_scalar_minus_one_odd_star_graph_binary_null_pairing import anisotropic
from verify_scalar_minus_one_odd_star_graph_square_transverse_basis import (
    ring, e, K as f, C, reductions, accumulate, word_order, singular_rules)
from verify_scalar_minus_one_odd_star_graph_square_transverse_regular import ranks_on_normal_basis


def initial(use_central):
    square = {'': f*C} if use_central else {'zz': f}
    table = {
        'yz':{'zy':1,'tx':-2,'tz':e,'zt':e}, 'yt':{'ty':-1,'zx':-1,'xz':1},
        'yx':{'xy':1,'tz':-1,'zt':-1}, 'xt':{'tx':1,'tz':-e,'zt':-e},
        'xx':{'zx':e,'xz':-e,'tt':e**2-1,**square},
        'yy':{'zx':-e,'xz':e,'tt':-e**2,**{w:-c for w,c in square.items()}}}
    if use_central:
        table['zz'] = {'':C}
    return table


def centrality():
    normal, overlaps = reductions(initial(False))
    rows = dict(overlaps())
    def comm(letter):
        row = dict(normal('zz'+letter))
        accumulate(row,normal(letter+'zz'),-1)
        return row
    for l, first, second in [('x',('xx','xx',1),('yy','yx',1)),
                             ('t',('xx','xt',1),('yy','yt',1))]:
        row = comm(l)
        accumulate(row,rows[first],1)
        accumulate(row,rows[second],1)
        assert not row
    row = comm('y')
    accumulate(row,rows['xx','xt',1],-1/e)
    accumulate(row,comm('t'),f/e)
    assert not row


def full_table():
    table = initial(True)
    for left, desc, pivot in [
        ('ztx',('yz','zz',1),-2), ('xzx',('yx','xt',1),-2),
        ('zttt',('yx','xzx',1),e*(e**2-1)), ('ztzt',('yz','ztx',1),2*e**2),
        ('xztt',('xx','xzx',1),1-e**2)]:
        _, overlaps = reductions(table)
        row = next(row for key,row in overlaps() if key==desc)
        assert max(row,key=word_order)==left and row.pop(left)==pivot
        table[left] = {w:-c/pivot for w,c in row.items()}
    assert set(table)==set(singular_rules)
    for left,rhs in table.items():
        assert all(word_order(w)<word_order(left) for w in rhs)
        assert all(tip not in left for tip in table if tip!=left)
    _, overlaps = reductions(table)
    assert not any(row for _,row in overlaps())
    return table


def test_point(a,h,table):
    a,h = sp.Rational(a),sp.Rational(h)
    assert a*h*(a*a-1)!=0
    subst = {e.as_expr():-1/a,f.as_expr():1/(a*h),C.as_expr():1}
    tab = {left:{w:fmpq(str(ring(c).as_expr().subs(subst))) for w,c in rhs.items()}
           for left,rhs in table.items()}
    rel = anisotropic(a,h)
    cols = [[(j,w[0],fmpq(str(c))) for j,r in enumerate(rel)
             for w,c in r.items() if c and w[1]==last] for last in 'xyzt']
    return ranks_on_normal_basis(cols,tab)


if __name__ == '__main__':
    centrality()
    assert test_point(2,1,full_table()) == [4,15,36,70,120,189,280,396]
    print('PASS centrality, all unit overlaps and eight Koszul ranks at (a,h)=(2,1)')
