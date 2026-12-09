"""Rank-one binary coupling with zero self-pairing on the complementary direction."""
import sympy as sp

from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_one_odd_star_horizontal_complete import native, x, y, z, m, n, o


def isotropic(h):
    return [{'yz':1,'zy':-1,'ty':-1,'yt':-1}, {'zx':1,'xz':-1,'tx':-1,'xt':-1},
            {'xy':1,'yx':-1,'yt':-1,'ty':1}, {'tz':1,'zt':1,'xy':-1,'yx':1},
            {'xy':1,'yx':1,'tt':1}, {'zz':1,'yy':-h,'ty':h,'yt':h,'tt':-h}]


def anisotropic(a,h):
    return [{'yz':1,'zy':-1,'tx':1,'xt':1}, {'zx':1,'xz':-1,'ty':1,'yt':1},
            {'xy':1,'yx':-1,'xt':-a,'tx':a}, {'tz':1,'zt':1,'xy':-1,'yx':1},
            {'xx':1,'yy':1,'tt':1}, {'zz':1,'xx':-h*a,'ty':h,'yt':h,'tt':-h*(a-1/a)}]


def curvature():
    A,B,D,R,S,T,U,W,s,j,k,g,v = sp.symbols('A B D R S T U W s j k g v')
    Q = sp.Matrix([[A,B,0],[B,D,0],[0,0,0]])
    P = sp.Matrix([[R,S,U],[S,T,W],[U,W,s]])
    w = -v*Q*x
    V = (v*y).row_join(sp.zeros(3,1))
    horiz = g*w*w.T+(m*j+n*k)*Q+n*j*P
    cur,_ = native(Q,P,V,horiz,k,j)
    cur = cur.subs(o,0)
    mix = (Q+P).adjugate()-Q.adjugate()-P.adjugate()
    assert cur[:3,:3].applyfunc(sp.expand) == (-m*Q.adjugate()-n*mix).applyfunc(sp.expand)
    assert cur[:2,:2] == -n*s*Q[:2,:2].adjugate()
    assert cur[:3,3:] == z*w.T and (cur[3:,3:]-g*w*w.T).applyfunc(sp.expand).is_zero_matrix


def normalized_columns():
    v,r,g = sp.symbols('v r g',nonzero=True)
    j = r**2
    for iso in (True,False):
        if iso:
            Q = x*y.T+y*x.T
            ell,delta,theta = y,-1,0
            change = sp.diag(g/v,v*j/g,1/n,1)
            rows = isotropic(n*j*v**2/g)
        else:
            Q = x*x.T+y*y.T
            ell,delta,theta = x,1,1
            change = sp.diag(1,1,1/(n*r),1/r)
            rows = anisotropic(g/(v*r),n*v*r)
        S = z*z.T-g/(n*j)*(ell*ell.T)
        mu = (g*theta/j-v*v/g-1/(n*j))/delta
        k = (j*v*v/g-g*theta)/(n*delta)
        A = g*ell*ell.T+(mu*j+n*k)*Q+n*j*S
        V = (v*y).row_join(sp.zeros(3,1))
        cur,image = native(Q,S,V,A,k,j)
        H = cur[:3,:3].subs({o:0,m:mu})
        assert ((H-v*v/g*(z*z.T))*A-sp.eye(3)).applyfunc(sp.factor).is_zero_matrix
        image = sp.kronecker_product(change,change)*image.subs({o:0,m:mu})
        words = [u+w for u in 'xyzt' for w in 'xyzt']
        rel = sp.Matrix([[row.get(w,0) for row in rows] for w in words])
        piv = [words.index(w) for w in (('yz','zx','yt','tz','xy','zz') if iso else
                                         ('yz','zx','xy','tz','yy','zz'))]
        assert rel[piv,:].det() in (1,-1)
        assert (image-rel*rel[piv,:].inv()*image[piv,:]).applyfunc(sp.factor).is_zero_matrix


def obstructions():
    h = sp.Symbol('h')
    field = FractionField([h])
    for rels, fifth in [(isotropic(h),57), (anisotropic(sp.S.One,h),59),
                        (anisotropic(-sp.S.One,h),59)]:
        rows = [[('xyzt'.index(w[0]),'xyzt'.index(w[1]),field.from_sympy(sp.sympify(v)))
                 for w,v in rel.items() if v!=0] for rel in rels]
        assert hilbert(rows,field,5)[0] == [1,4,10,20,35,fifth]


if __name__ == '__main__':
    curvature()
    normalized_columns()
    obstructions()
    print('PASS native rank-two curvature, both complementary-null charts and their Hilbert exclusions')
