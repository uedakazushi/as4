"""Binary coupling with nonzero complementary pairing and zero vertical curvature."""
import sympy as sp
from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_one_odd_star_horizontal_complete import native, x,y,z,m,n,o


def degenerate(iso, u, L):
    rows = [{'xy':1,'yx':-1},{'ty':1,'yt':1},{'yz':1,'zy':-1,'tx':-1,'xt':-1},
            {'yz':1,'zy':1,'xx':1,'tt':1}]
    if iso:
        return rows+[{'yt':1,'ty':-1,'xy':-1,'yx':-1,'tt':-L},
                     {'zx':1,'xz':-1,'tz':-1,'zt':-1,'yt':-1,'ty':1}]
    return rows+[{'xt':1,'tx':-1,'xx':-1,'yy':-1,'tt':-L},
                 {'zx':1,'xz':-1,'tz':-1,'zt':-1,'xt':-u,'tx':u}]


def nondegenerate(iso, d, h):
    rows = [{'xy':1,'yx':-1}]
    if iso:
        return rows+[{'xy':1,'yx':1,'tt':1,'ty':d,'yt':d},{'yz':1,'zy':-1,'ty':-1,'yt':-1},
                     {'zx':1,'xz':-1,'tx':-1,'xt':-1,'ty':d**2,'yt':d**2},
                     {'tz':1,'zt':1,'yt':d,'ty':-d},{'zz':1,'xy':-h,'yx':-h,'yy':h*d*d}]
    return rows+[{'xx':1,'yy':1,'tt':1,'ty':d,'yt':d},{'yz':1,'zy':-1,'tx':-1,'xt':-1},
                 {'zx':1,'xz':-1,'ty':d**2-1,'yt':d**2-1},{'tz':1,'zt':1,'xt':d,'tx':-d},
                 {'zz':1,'xx':-h,'yy':h*(d**2-1)}]


def check(Q,S,v,mu,k,j,change,rows,pivots):
    V = (v*y).row_join(sp.zeros(3,1))
    cur,image = native(Q,S,V,mu*j*Q+o*k*S,k,j)
    assert cur[3:,3:].subs({m:mu,n:0}).applyfunc(sp.factor).is_zero_matrix
    image = sp.kronecker_product(change,change)*image.subs({m:mu,n:0})
    words = [a+b for a in 'xyzt' for b in 'xyzt']
    rel = sp.Matrix([[row.get(w,0) for row in rows] for w in words])
    indices = [words.index(w) for w in pivots]
    assert rel[indices,:].det() in (-4,-2,-1,1,2,4)
    assert (image-rel*rel[indices,:].inv()*image[indices,:]).applyfunc(sp.factor).is_zero_matrix


def native_charts():
    A,c,r,mu,v,j = sp.symbols('A c r mu v j',nonzero=True)
    for iso in (True,False):
        Q = x*y.T+y*x.T if iso else x*x.T+y*y.T
        S = A*(x*x.T)+y*z.T+z*y.T
        if iso:
            check(Q,S,A*c*c,0,1/(o*o*A),j,sp.diag(1,1/c,A*c,o*A),
                  degenerate(True,1,c*j*(o*A)**2), ['xy','ty','yz','zy','yt','zx'])
        else:
            check(Q,S,v,0,1/(o*o*A),j,sp.diag(1,1,A,o*A),
                  degenerate(False,v/A,j*(o*A)**2), ['xy','ty','yz','zy','xt','zx'])
        d = v/(mu*r)
        M = Q-d*d*(y*y.T)
        det = M[:2,:2].det()
        S = z*z.T-M/(o*mu*r**2*det)
        h = 1/(o*mu**3*r**4*det)
        check(Q,S,v,mu,0,r*r,sp.diag(1,1,mu*r,1/r),nondegenerate(iso,d,h),
              ['xy','tt','yz','zx','tz','zz'])


def exclusions():
    u,L,d,h = sp.symbols('u L d h')
    for rows,params,target in [(degenerate(True,u,L),[L],[1,4,10,20,36]),
                               (degenerate(False,u,L),[u,L],[1,4,10,20,36]),
                               (nondegenerate(True,d,h),[d,h],[1,4,10,20,35,57])]:
        field = FractionField(params)
        data = [[('xyzt'.index(w[0]),'xyzt'.index(w[1]),field.from_sympy(sp.sympify(b)))
                 for w,b in row.items() if b!=0] for row in rows]
        assert hilbert(data,field,len(target)-1)[0] == target


if __name__=='__main__':
    native_charts()
    exclusions()
    print('PASS four zero-vertical-curvature native charts and three excluded components')
