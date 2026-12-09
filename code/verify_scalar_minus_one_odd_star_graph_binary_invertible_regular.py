"""Central-square basis at every specialization of the last binary coupling family."""
import sympy as sp
from flint import fmpq
from sympy.polys.domains import QQ
from sympy.polys.fields import field

from verify_scalar_minus_one_odd_star_graph_binary_invertible import forms
from verify_scalar_minus_one_odd_star_graph_square_transverse_basis import (
    reductions,accumulate,word_order,singular_rules)
from verify_scalar_minus_one_odd_star_graph_square_transverse_regular import ranks_on_normal_basis

ring,a,b,h,C = field('a,b,h,C',QQ)
N = 1+a
p,r = 1+a*b,a*b-1/a
e,f,L = 1/N,a/(h*N*N),a*r*(b-1)/N**2


def initial(central):
    square = {'':f*C} if central else {'zz':f}
    tab = {'xt':{'tx':1,'tz':-e,'zt':-e}, 'yx':{'xy':1,'tz':e,'zt':e},
           'yz':{'zy':1,'tx':2*p,'tz':-p*e,'zt':-p*e},
           'yt':{'ty':-1,'zx':1/r,'xz':-1/r}, 'xx':{'zx':e,'xz':-e,'tt':L,**square},
           'yy':{'zx':-e-1/(a*r),'xz':e+1/(a*r),'tt':-b-L,**{w:-c for w,c in square.items()}}}
    if central:
        tab['zz'] = {'':C}
    return tab


def centrality():
    normal, overlaps = reductions(initial(False),one=ring.one)
    rows = dict(overlaps())
    comm = []
    for letter in 'xyt':
        row = dict(normal('zz'+letter))
        accumulate(row,normal(letter+'zz'),-1)
        comm.append(row)
    for desc,w,value in [(('yx','xt',1),'xzx',2/r),(('xx','xt',1),'txz',2/N)]:
        row = rows.pop(desc)
        assert row[w]==value
        for other in [*rows.values(),*comm]:
            if w in other:
                accumulate(other,row,-other[w]/value)
    first = {}
    accumulate(first,rows['yy','yx',1],r)
    accumulate(first,rows['xx','xx',1],a*b+a+2)
    assert first=={'zzx':1/h,'xzz':-1/h}
    second = rows['yy','yt',1]
    coef = -(h-1)/(h*N*r)
    assert second=={'zzt':coef,'tzz':-coef}
    for row in comm:
        accumulate(row,first,-h*row.get('zzx',0))
        accumulate(row,second,-row.get('zzt',0)/coef)
        assert not row


def full_table():
    tab = initial(True)
    for left,desc,pivot in [
        ('ztx',('yx','xx',1),-2*a*(b-1)/N**2), ('xzx',('yx','xt',1),2/r),
        ('zttt',('yx','xzx',1),-(b-1)*p*a*r/N**3), ('ztzt',('yz','ztx',1),-2*p/N**2),
        ('xztt',('xx','xzx',1),-a*r*(b-1)/N**2)]:
        _, overlaps = reductions(tab,one=ring.one)
        row = next(row for key,row in overlaps() if key==desc)
        assert max(row,key=word_order)==left and row.pop(left)==pivot
        tab[left] = {w:-c/pivot for w,c in row.items()}
    assert set(tab)==set(singular_rules)
    for left,rhs in tab.items():
        assert all(word_order(w)<word_order(left) for w in rhs)
        assert all(tip not in left for tip in tab if tip!=left)
    _, overlaps = reductions(tab,one=ring.one)
    assert not any(row for _,row in overlaps())
    return tab


def test_witness(table):
    A,B,H = sp.S.One,sp.S.Zero,sp.Integer(2)
    subst = {a.as_expr():A,b.as_expr():B,h.as_expr():H,C.as_expr():1}
    tab = {left:{w:fmpq(str(ring(c).as_expr().subs(subst))) for w,c in row.items()} for left,row in table.items()}
    relations = forms(False,A,B,H)
    columns = [[(j,w[0],fmpq(str(c))) for j,row in enumerate(relations)
                for w,c in row.items() if c and w[1]==last] for last in 'xyzt']
    assert ranks_on_normal_basis(columns,tab)==[4,15,36,70,120,189,280,396]


if __name__=='__main__':
    centrality()
    test_witness(full_table())
    print('PASS universal centrality, all 12 normal rules and exact Koszul ranks at (1,0,2)')
