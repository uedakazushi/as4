"""Exact rational block computations for the four-simple rank-two charts.

Every formula below is checked against the original block identities.  No
numerical specialization, saved exploratory pickle, or floating point is used.
"""
from functools import lru_cache
import sympy as s
from exact_multivariate_hilbert import FractionField, Fraction, quotient


def transpose(a):
    return [list(row) for row in zip(*a)]


def multiply(a, b, field):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))), field.zero)
             for j in range(len(b[0]))] for i in range(len(a))]


def to_sympy(value, variables):
    names={str(v):v for v in variables}
    return s.sympify(str(value.n),locals=names)/s.sympify(str(value.d),locals=names)


def symbolic_matrix(a, field):
    return s.Matrix([[to_sympy(v,field.variables) for v in row] for row in a])


def zero(a):
    return all(not value for row in a for value in row)


def recover_lower(field, la, pp, qq, gg, nn, ll, nl_square):
    """N,L have a common scalar whose square is nl_square (1 or -1).

    The top block M has normalized off-diagonal entries one and rank two.
    Cross equations and the required shape determine Q uniquely.  Return the
    real/rational coefficient of the remaining lower block equations.
    """
    K=field;dd=pp*qq-1;kk=[1-qq,1-pp,dd]
    mm=[[pp,K.one,K.one],[K.one,qq,K.one],[K.one,K.one,(pp+qq-2)/dd]]
    hi=[[K.zero,K.zero,K(-2)/(la+1)],[K.zero,K(2)/la,K.zero],[K(2),K.zero,K.zero]]
    mx=multiply(multiply(mm,transpose(hi),K),nn,K)
    assert all(not(mx[i][j]+mx[j][i]) for i in range(3) for j in range(3))
    tar=[[K.zero,K.zero,gg],[K.zero,(la+1)/8-gg,K.zero],[gg-la/8,K.zero,K.zero]]
    prod=multiply(multiply(transpose(nn),hi,K),ll,K)
    tt=[[tar[i][j]-nl_square*prod[i][j] for j in range(3)] for i in range(3)]
    assert all(not sum((kk[i]*tt[i][j] for i in range(3)),K.zero) for j in range(3))
    w0=((la+1)*dd*(qq*tt[0][1]-tt[1][1]+la*tt[0][2]-la*pp*tt[1][2])/la
        -(qq-1)*(tt[0][0]-pp*tt[1][0])+(pp-1)*(qq*tt[0][0]-tt[1][0]))/(2*(pp-1)*(qq-1))
    w1=la*(tt[0][0]-pp*tt[1][0]+(pp-1)*w0)/((la+1)*dd)
    w2=(-(qq-1)*w0+qq*tt[0][0]-tt[1][0])/((la+1)*dd)
    ww=[w0,w1,w2]
    xq=[[(qq*(tt[0][j]-ww[j])-(tt[1][j]-ww[j]))/dd for j in range(3)],
        [(-(tt[0][j]-ww[j])+pp*(tt[1][j]-ww[j]))/dd for j in range(3)],ww]
    qmat=[[-(la+1)*xq[2][j]/2 for j in range(3)],
          [la*xq[1][j]/2 for j in range(3)],[xq[0][j]/2 for j in range(3)]]
    assert qmat[0][1]==qmat[1][0] and qmat[0][2]==-qmat[2][0] and qmat[1][2]==qmat[2][1]
    check=multiply(multiply(mm,transpose(hi),K),qmat,K)
    assert all(check[i][j]==tt[i][j] for i in range(3) for j in range(3))
    low1=multiply(multiply(transpose(ll),transpose(hi),K),qmat,K)
    lower=[[low1[i][j]+low1[j][i] for j in range(3)] for i in range(3)]
    return mm,qmat,lower


def alpha_root_model(field, la, pp, qq, gg, zz):
    """N=i*nn,L=i*ll, alpha=i/2. The other sign is coefficient conjugacy."""
    K=field;dd=pp*qq-1;kk=[1-qq,1-pp,dd]
    zr=[(dd*(8*gg-la)+(pp-1)*zz)/(2*la*(qq-1)),zz/2]
    zr.append(K(1)/2+(qq-1)*zr[0]/dd+(pp-1)*zr[1]/dd)
    xx=[[kk[i]*zr[j]/dd for j in range(3)] for i in range(3)]
    assert all(sum((xx[i][j]*kk[j] for j in range(3)),K.zero)==kk[i]/2 for i in range(3))
    nn=[[-(la+1)*xx[2][j]/2 for j in range(3)],
        [la*xx[1][j]/2 for j in range(3)],[xx[0][j]/2 for j in range(3)]]
    ll=[[-nn[0][0],-nn[1][0],-nn[1][1]+nn[0][2]],
        [nn[0][1],-nn[2][0]+nn[0][2],-nn[2][1]],
        [nn[1][1]-nn[2][0],nn[1][2],nn[2][2]]]
    mm,qmat,lower=recover_lower(K,la,pp,qq,gg,nn,ll,-1)
    return mm,nn,ll,qmat,lower


def strip_known_units(value, unit_polynomials):
    """Multiply by a unit only; do not discard any other polynomial factor."""
    if not value:return value
    numerator,denominator=value.n,value.d
    for unit in unit_polynomials:
        while not (common:=numerator.gcd(unit)).is_constant():numerator=numerator//common
        while not (common:=denominator.gcd(unit)).is_constant():denominator=denominator//common
    return Fraction(value.K,numerator,denominator)


def determinant3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def fzero_model(field, la, th, aa, gg, ww):
    """F=0 chart in aa=alpha^2,w=alpha^2*z, using N=NT/alpha.

    For the remaining branch aa and 4aa+1 are units.  The returned lower block
    is alpha times the original lower D block, with its irrelevant sign omitted.
    """
    K=field;pp=th*(2*la+1-th)/(la*la+th)
    qq=la*((la+2)*th-la)/(th*(la*la+th));dd=pp*qq-1
    kk=[1-qq,1-pp,dd]
    ht=-(4*aa+1)*(la*la+th)/(8*(la+1)*(la-th))
    bt=(la+1)*(la+1)*(la-th)*(4*aa*la*la+4*aa*th+16*gg*la-16*gg*th-la*la+2*la*th+th)/(8*(la*la+th)*(la*la+th))
    zr=[(bt+(pp-1)*ww)/(la*(qq-1)),ww]
    zr.append(aa-(zr[0]*kk[0]+zr[1]*kk[1])/dd)
    sk=[[K.zero,-ht*kk[2],ht*kk[1]],
        [ht*kk[2],K.zero,-ht*kk[0]],[-ht*kk[1],ht*kk[0],K.zero]]
    xx=[[(qq*(sk[0][j]-zr[j])-(sk[1][j]-zr[j]))/dd for j in range(3)],
        [(-(sk[0][j]-zr[j])+pp*(sk[1][j]-zr[j]))/dd for j in range(3)],zr]
    assert all(sum((xx[i][j]*kk[j] for j in range(3)),K.zero)==aa*kk[i] for i in range(3))
    nt=[[-(la+1)*xx[2][j]/2 for j in range(3)],
        [la*xx[1][j]/2 for j in range(3)],[xx[0][j]/2 for j in range(3)]]
    lt=[[-nt[0][0],-nt[1][0],-nt[1][1]+nt[0][2]],
        [nt[0][1],-nt[2][0]+nt[0][2],-nt[2][1]],
        [nt[1][1]-nt[2][0],nt[1][2],nt[2][2]]]
    mm,qmat,lower=recover_lower(K,la,pp,qq,gg,nt,lt,K.one/aa)
    assert determinant3(nt)==aa*ht*ht*dd*la*(la+1)/8
    assert multiply(mm,xx,K)==sk
    return mm,nt,lt,qmat,lower,ht
