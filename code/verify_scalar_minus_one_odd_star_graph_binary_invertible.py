"""All boundary obstructions and normalized charts for the invertible binary coupling."""
import sympy as sp

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_one_odd_star_horizontal_complete import native,x,y,z,m,n,o


def candidates(which, l, u):
    if which == 0:
        return [
            {'xy':1,'yx':-1,'ty':-1,'yt':-1}, {'ty':1+l,'yt':1-l},
            {'xy':1,'yx':1,'yt':-1,'ty':1}, {'yz':1,'zy':-1,'tx':-1,'xt':-1},
            {'yz':1,'zy':1,'xx':1,'tt':1}, {'zx':1,'xz':-1,'tz':-1,'zt':-1,'yt':-u,'ty':u}]
    if which == 1:
        return [
            {'xy':1,'yx':-1,'ty':-1,'yt':-1}, {'ty':1,'yt':1,'xt':-l,'tx':l},
            {'xt':1,'tx':-1,'xx':-1,'yy':-1,'tt':-1}, {'yz':1,'zy':-1,'tx':-1,'xt':-1},
            {'yz':1,'zy':1,'xx':1,'tt':1}, {'zx':1,'xz':-1,'tz':-1,'zt':-1,'xt':-u,'tx':u}]
    return [
        {'xy':1,'yx':-1,'tx':-1,'xt':-1}, {'tx':1+l,'xt':1-l},
        {'ty':1,'yt':1,'xx':l,'yy':l,'tt':1/l}, {'zx':1,'xz':-1,'ty':-1,'yt':-1},
        {'xz':1,'zx':1,'yy':1,'tt':1}, {'yz':1,'zy':-1,'tz':-1,'zt':-1,'xt':-u,'tx':u}]


def forms(iso, a, b, h):
    if iso:
        N,p,r = 1-a,a*b,1-1/a
        return [
            {'xy':1,'yx':1,'tt':b,'ty':1/a,'yt':1/a}, {'zz':1,'xy':-h*N*p,'yx':-h*N*p,'yy':-h*N*r,'tt':h*p*p},
            {'xy':1,'yx':-1,'yt':-1,'ty':1}, {'tz':1,'zt':1,'yt':N,'ty':-N},
            {'yz':1,'zy':-1,'ty':-p,'yt':-p}, {'zx':1,'xz':-1,'tx':-p,'xt':-p,'ty':-r,'yt':-r}]
    N,p,r = 1+a,1+a*b,a*b-1/a
    return [
        {'xx':1,'yy':1,'tt':b,'ty':1/a,'yt':1/a}, {'zz':1,'xx':-h*N*p,'yy':-h*N*r,'tt':-h*p*r},
        {'xy':1,'yx':-1,'xt':-1,'tx':1}, {'tz':1,'zt':1,'xt':N,'tx':-N},
        {'yz':1,'zy':-1,'tx':-p,'xt':-p}, {'zx':1,'xz':-1,'ty':-r,'yt':-r}]


def compare(Q,S,ell,v,mu,g,k,j,change,rows,tests):
    V = (v*y).row_join(sp.zeros(3,1))
    A = g*ell*ell.T+mu*j*Q+o*k*S
    _,image = native(Q,S,V,A,k,j)
    subs = {m:mu,n:0,**tests}
    image = sp.kronecker_product(change,change)*image.subs(subs,simultaneous=True)
    words = [u+w for u in 'xyzt' for w in 'xyzt']
    rel = sp.Matrix([[row.get(w,0) for row in rows] for w in words])
    # Chart-specific pivots of the native quadratic expressions are checked
    # below. Rank six of the native flattening follows independently from BR.
    pivots = rel.T.rref()[1]
    assert len(pivots)==6
    idx = list(pivots)
    assert (image-rel*rel[idx,:].inv()*image[idx,:]).applyfunc(sp.factor).is_zero_matrix


def polar_in_plane():
    A,v,l = sp.symbols('A v l',nonzero=True)
    for which in range(3):
        iso = which==0
        Q = x*y.T+y*x.T if iso else x*x.T+y*y.T
        ell = y if iso else x
        if which==2:
            S = A*y*y.T+x*z.T+z*x.T
            mu = l*v*o*A
            g = l*v/(o*A)
            j = v**2/mu**2
            u = v*(1+l*l)/A
        else:
            S = A*x*x.T+y*z.T+z*y.T
            mu = -l*v*o*A
            g = l*v/(o*A)
            j = 0 if iso else 1/(o*A)**2
            u = v*(1+l*l if iso else 1-l*l)/A
        k = 1/(o**2*A)
        change = sp.diag(1,1,A,o*A)
        compare(Q,S,ell,v,mu,g,k,j,change,candidates(which,l,u),{})


def polar_outside():
    a,b,H,g,v = sp.symbols('a b H g v',nonzero=True)
    alpha = 1/(1-H)
    for iso in [True,False]:
        Q = x*y.T+y*x.T if iso else x*x.T+y*y.T
        ell = y if iso else x
        delta = -1 if iso else 1
        N = 1+a*delta
        mu,j = a*v*v/g,b*g*g/v**2
        P = g*(ell*ell.T+a*b*Q-y*y.T/a)
        t = v*v*N/g
        c = -alpha*t*(alpha-1)
        S = c*P+z*z.T
        detP = P[:2,:2].det()
        k = -alpha*(alpha-1)*detP
        oval = (alpha-1)*t/(c*c*detP)
        change = sp.diag(1,1,alpha*v,v/g)
        compare(Q,S,ell,v,mu,g,k,j,change,forms(iso,a,b,H),{o:oval})


def dimensions(rows,symbols,degree):
    field = FractionField(symbols)
    data = [[('xyzt'.index(w[0]),'xyzt'.index(w[1]),field.from_sympy(sp.sympify(v)))
             for w,v in row.items() if v!=0] for row in rows]
    return hilbert(data,field,degree)[0]


if __name__=='__main__':
    polar_in_plane()
    polar_outside()
    l,u,a,b,h = sp.symbols('l u a b h')
    for which, expected in enumerate(([1,4,10,21],[1,4,10,20,35,59],[1,4,10,20,36])):
        assert dimensions(candidates(which,l,u),[l,u],len(expected)-1)==expected
    assert dimensions(forms(True,a,b,h),[a,b,h],5)==[1,4,10,20,35,57]
    assert dimensions(forms(False,a,1,h),[a,h],5)==[1,4,10,20,35,59]
    print('PASS five native charts, three in-plane obstructions, isotropic locus and b=1')
