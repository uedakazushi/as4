"""Uniform central basis and existence witness for the surviving zero-vertical chart."""
import sympy as sp
from flint import fmpq

from verify_scalar_minus_one_odd_star_graph_binary_zero_vertical import nondegenerate
from verify_scalar_minus_one_odd_star_graph_square_transverse_basis import (
    ring, e as d, K as h, C, reductions, accumulate, word_order, singular_rules)
from verify_scalar_minus_one_odd_star_graph_square_transverse_regular import ranks_on_normal_basis


def initial(central):
    B = 1-d*d
    square = {'':C/(h*d*d)} if central else {'zz':1/(h*d*d)}
    tab = {'yx':{'xy':1}, 'yt':{'ty':-1,'zx':1/B,'xz':-1/B},
           'xt':{'tx':1,'tz':-1/d,'zt':-1/d}, 'yz':{'zy':1,'tx':2,'zt':-1/d,'tz':-1/d},
           'xx':{'zx':1/d,'xz':-1/d,'tt':B/d**2,**square},
           'yy':{'zx':-1/(d*B),'xz':1/(d*B),'tt':-1/d**2,**{w:-c for w,c in square.items()}}}
    if central:
        tab['zz'] = {'':C}
    return tab


def full_table():
    norm, overlaps = reductions(initial(False))
    rows = dict(overlaps())
    comm = dict(norm('zzt'))
    accumulate(comm,norm('tzz'),-1)
    accumulate(comm,rows['xx','xt',1],-h)
    accumulate(comm,rows['yy','yt',1],h*(d*d-1))
    assert not comm
    tab = initial(True)
    for left, desc, pivot in [
        ('ztx',('yx','xx',1),-2/d**2), ('xzx',('yx','xt',1),2/(1-d*d)),
        ('zttt',('yx','xzx',1),(d*d-1)/d**3), ('ztzt',('yz','ztx',1),-2/d**2),
        ('xztt',('xx','xzx',1),(d*d-1)/d**2)]:
        _, overlaps = reductions(tab)
        row = next(row for key,row in overlaps() if key==desc)
        assert max(row,key=word_order)==left and row.pop(left)==pivot
        tab[left] = {w:-c/pivot for w,c in row.items()}
    assert set(tab)==set(singular_rules)
    for left,rhs in tab.items():
        assert all(word_order(w)<word_order(left) for w in rhs)
        assert all(tip not in left for tip in tab if tip!=left)
    _, overlaps = reductions(tab)
    assert not any(row for _,row in overlaps())
    return tab


def test_point(parameter,scalar,table):
    parameter,scalar = sp.Rational(parameter),sp.Rational(scalar)
    assert parameter*scalar*(1-parameter**2)!=0
    subst = {d.as_expr():parameter,h.as_expr():scalar,C.as_expr():1}
    tab = {l:{w:fmpq(str(ring(b).as_expr().subs(subst))) for w,b in rhs.items()} for l,rhs in table.items()}
    rel = nondegenerate(False,parameter,scalar)
    columns = [[(j,w[0],fmpq(str(b))) for j,r in enumerate(rel)
                for w,b in r.items() if b and w[1]==last] for last in 'xyzt']
    return ranks_on_normal_basis(columns,tab)


if __name__=='__main__':
    assert test_point(2,1,full_table())==[4,15,36,70,120,189,280,396]
    print('PASS central basis over all zero-vertical parameters and Koszul ranks at (2,1)')
