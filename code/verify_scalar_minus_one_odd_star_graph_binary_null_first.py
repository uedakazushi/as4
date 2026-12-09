"""Nonzero vertical curvature with vanishing first pairing in the binary chart."""
import sympy as sp
from flint import fmpq

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_one_odd_star_horizontal_complete import x,y,z,m,n,o,native
from verify_scalar_minus_one_odd_star_graph_square_transverse_basis import (
    ring,e as L,K as h,C,reductions,word_order,singular_rules)
from verify_scalar_minus_one_odd_star_graph_square_transverse_regular import ranks_on_normal_basis


def relations(L,h):
    return [{'xy':1,'yx':-1,'xt':-1,'tx':1}, {'ty':1,'yt':1},
            {'tz':1,'zt':1,'xt':1,'tx':-1}, {'yz':1,'zy':-1,'tx':-1,'xt':-1},
            {'zx':1,'xz':-1,'xx':-1,'yy':-1,'tt':-L}, {'zz':1,'yy':-h,'tt':-h}]


def native_check():
    v,g,j = sp.symbols('v g j',nonzero=True)
    Q = x*x.T+y*y.T
    S = z*z.T-y*y.T/(o*g)
    k = -g/(o*v*v)
    A = g*x*x.T+o*k*S
    cur,image = native(Q,S,(v*y).row_join(sp.zeros(3,1)),A,k,j)
    H = cur[:3,:3].subs({m:0,n:0})-v*v/g*(z*z.T)
    assert (H*A.extract([0,1,2],[0,2])-sp.eye(3)[:,[0,2]]).applyfunc(sp.factor).is_zero_matrix
    change = sp.diag(1,1,v,v/g)
    image = sp.kronecker_product(change,change)*image.subs({m:0,n:0})
    rows = relations(j*v*v/g**2,1/(o*g*v*v))
    words = [a+b for a in 'xyzt' for b in 'xyzt']
    rel = sp.Matrix([[row.get(w,0) for row in rows] for w in words])
    piv = [words.index(w) for w in ('xy','ty','tz','yz','zx','zz')]
    assert rel[piv,:].det()==1
    assert (image-rel*rel[piv,:].inv()*image[piv,:]).applyfunc(sp.factor).is_zero_matrix


def invertible_first_reduction():
    a,b,c,u,v,s,t = sp.symbols('a b c u v s t')
    S = sp.Matrix([[a,b,u],[b,c,v],[u,v,s]])
    D = S.det()
    w = S*z
    P0 = w*w.T-s*S
    assert P0*z == sp.zeros(3,1)
    assert sp.expand(P0[:2,:2].det()-s*D)==0
    H = -o*S.adjugate()-t*z*z.T
    # Polynomial numerator of H inverse. This avoids division in the identity.
    numerator = -(o*D+t*s)*S+t*w*w.T
    assert (H*numerator-o*D*(o*D+t*s)*sp.eye(3)).applyfunc(sp.expand).is_zero_matrix


def zero_shift_relations():
    v,mu = sp.symbols('v mu',nonzero=True)
    beta = v/mu
    X,Y,_,T = sp.eye(4).columnspace()
    for iso in (True,False):
        ell = y if iso else x
        Q = x*y.T+y*x.T if iso else x*x.T+y*y.T
        g,j = (v*beta,0) if iso else (-v*beta,beta**2)
        S = sp.eye(3)
        k = -1/o**2
        A = g*ell*ell.T+mu*j*Q+o*k*S
        _,image = native(Q,S,(v*y).row_join(sp.zeros(3,1)),A,k,j)
        image = image.subs({m:mu,n:0})
        first = image[:,3].reshape(4,4)/mu
        last = -image[:,8+(1 if iso else 0)].reshape(4,4)/v
        u,w = (X+beta*T,Y) if iso else (X,Y+beta*T)
        symmetric = u*w.T+w*u.T if iso else u*u.T+w*w.T
        assert (first-symmetric).applyfunc(sp.cancel).is_zero_matrix
        assert (last-(u*w.T-w*u.T)).applyfunc(sp.cancel).is_zero_matrix


def full_table():
    tab = {'yx':{'xy':1,'tz':1,'zt':1}, 'yt':{'ty':-1}, 'xt':{'tx':1,'tz':-1,'zt':-1},
           'yz':{'zy':1,'tx':2,'tz':-1,'zt':-1}, 'xx':{'zx':1,'xz':-1,'':-C/h,'tt':1-L},
           'yy':{'':C/h,'tt':-1}, 'zz':{'':C}}
    for left in ['ztx','xzx','zttt','ztzt','xztt']:
        _, overlaps = reductions(tab)
        for desc,row in overlaps():
            if row and max(row,key=word_order)==left:
                v = row.pop(left)
                assert v in (2,-2,1-L,L-1)
                tab[left] = {u:-b/v for u,b in row.items()}
                break
        else:
            raise AssertionError(left)
    assert set(tab)==set(singular_rules)
    for left,rhs in tab.items():
        assert all(word_order(w)<word_order(left) for w in rhs)
        assert all(tip not in left for tip in tab if tip!=left)
    _, overlaps = reductions(tab)
    assert not any(row for _,row in overlaps())
    return tab


def eight_ranks(coefficient,scalar,table):
    coefficient,scalar = sp.Rational(coefficient),sp.Rational(scalar)
    assert (coefficient-1)*scalar!=0
    subst = {L.as_expr():coefficient,h.as_expr():scalar,C.as_expr():1}
    tab = {l:{w:fmpq(str(ring(b).as_expr().subs(subst))) for w,b in rhs.items()} for l,rhs in table.items()}
    rel = relations(coefficient,scalar)
    cols = [[(j,w[0],fmpq(str(b))) for j,r in enumerate(rel)
             for w,b in r.items() if b and w[1]==last] for last in 'xyzt']
    return ranks_on_normal_basis(cols,tab)


if __name__=='__main__':
    native_check()
    invertible_first_reduction()
    zero_shift_relations()
    s = sp.Symbol('s')
    field = FractionField([s])
    rows = [[('xyzt'.index(w[0]),'xyzt'.index(w[1]),field.from_sympy(sp.sympify(b))) for w,b in r.items()]
            for r in relations(1,s)]
    assert hilbert(rows,field,5)[0]==[1,4,10,20,35,59]
    assert eight_ranks(0,1,full_table())==[4,15,36,70,120,189,280,396]
    print('PASS native chart, entire L=1 exclusion, central basis and eight ranks at (0,1)')
