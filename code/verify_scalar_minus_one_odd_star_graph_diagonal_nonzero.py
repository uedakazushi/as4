"""Both remaining diagonal charts, including C=0 and coalescing dual lines."""

from itertools import product

import sympy as sp

from verify_scalar_minus_one_odd_star_graph_antidiagonal_nonzero import check_flag
from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions
from verify_scalar_minus_one_odd_star_horizontal_complete import native,x,y,z,m,n,o

words = [a+b for a,b in product('xyzt',repeat=2)]
w,L,rho,sigma = sp.symbols('w L rho sigma')
G = -1-w*w
N = 1+(L-1)*G
F = 2*G-w*((1-G)*rho+sigma)
K,l,h = sp.symbols('K l h')


def diagonal_forms():
    return [
        {'zx':1,'xz':-1,'zt':-G,'tz':G}, {'xy':1,'yx':-1,'tz':1,'zt':1},
        {'tx':1,'xt':1,'yz':1,'zy':-1}, {'ty':1,'yt':1,'zt':1,'tz':-1},
        {'xx':L-1,'yy':N,'zz':L,'tt':-N-G,'tx':1,'xt':1},
        {'xx':rho,'xt':-rho,'tx':-rho,'tt':rho,'xy':-1,'yx':-1,'ty':1,'yt':1,'yy':sigma}]


def isotropic_forms():
    return [
        {'zx':1,'xz':-1,'zt':-1,'tz':1}, {'xy':1,'yx':-1,'tz':-1,'zt':-1},
        {'xt':1,'tx':1,'zt':-1,'tz':1}, {'ty':1,'yt':1,'yz':-1,'zy':1,'zt':1-2*h,'tz':2*h-1},
        {'xx':l-1+2*h,'xy':-1,'yx':-1,'zz':l-1,'tt':l-1,'tx':-l,'xt':-l},
        {'xx':K,'yy':1,'yt':1,'ty':1,'tt':1}]


def original(A,B,C,D,j,k,g):
    return [
        {'zx':1,'xz':-1,'zt':-g,'tz':g}, {'xy':1,'yx':-1,'zt':-g-j,'tz':-g-j},
        {'xt':1,'tx':1,'yz':C,'zy':-C,'zt':-B*g,'tz':B*g},
        {'yt':1,'ty':1,'yz':-B,'zy':B,'zt':1+A*g,'tz':-1-A*g},
        {'xx':A,'xy':B,'yx':B,'yy':C,'zz':1,'tt':j,'xt':1,'tx':1},
        {'xx':B,'xy':C,'yx':C,'yy':D,'tt':k,'yt':1,'ty':1}]


def matrix(rows):
    return sp.Matrix([[r.get(word,0) for r in rows] for word in words])


def native_columns():
    A,B,C,D,j,k,g = sp.symbols('A B C D j k g')
    Q = sp.Matrix([[A,B,0],[B,C,0],[0,0,1]])
    S = sp.Matrix([[B,C,0],[C,D,0],[0,0,0]])
    _,image = native(Q,S,x.row_join(y),j*Q+k*S+g*z*z.T,k,j)
    image = image.xreplace({m:1,n:0,o:1})
    c = matrix(original(A,B,C,D,j,k,g))
    columns = [-c[:,0],-c[:,1],-c[:,2]+B*c[:,0],-c[:,3]-A*c[:,0],c[:,4],c[:,5]]
    assert (sp.Matrix.hstack(*columns)-image[:,[10,2,5,6,3,4]]).applyfunc(sp.expand).is_zero_matrix


def compare_charts(isotropic):
    if isotropic:
        B = sp.Symbol('B')
        C,D,j,k,g = 0,l*B,1/B**2,1/(l*B),-l/(B**2*(l-1))
        A = (j-2*B*g*h*k)/g**2
        change = sp.diag(g,k,1/B,1)
        candidate = matrix(isotropic_forms()).subs(K,B*g*g/k)
        expected = -1/(B**12*(l-1)**4)
    else:
        u = sp.Symbol('u')
        mu = u**2/L
        a,b,d = 1/(N*L),rho*N*u/mu,(L-1)/mu
        A,B,C,D = d+a*b*b,a*b,a,(a+1/mu)/b
        j,k,g = -mu*(N+G),b*mu,mu*G
        change = sp.Matrix([[mu,-b*mu,0,0],[0,N*u,0,0],[0,0,u,0],[0,0,0,1]])
        candidate = matrix(diagonal_forms()).subs(sigma,(1+mu*a)/rho)
        expected = u**12*N**3/L**4
    eta = B*D-C*C
    delta = A*C-B*B
    assert all(sp.cancel(c)==0 for c in (C-1-j*delta,k*eta-B,(j+g)*(eta+delta)+1))
    changed = (sp.kronecker_product(change,change)*matrix(original(A,B,C,D,j,k,g))).applyfunc(sp.factor)
    pivot = [words.index(q) for q in ('zx','xy','tx','ty','zz','xx')]
    coeff = (candidate[pivot,:].inv()*changed[pivot,:]).applyfunc(sp.factor)
    assert sp.factor(coeff.det()-expected) == 0
    assert (candidate*coeff-changed).applyfunc(sp.factor).is_zero_matrix


def boundary_and_flag(isotropic):
    X,Y,Z,T = sp.eye(4).columnspace()
    if isotropic:
        rows = isotropic_forms()
        boundary = {K:1-h*h}
        parameters = [h,l]
        units = [K,l,l-1,K+h*h-1]
        p,r,q,u = T+X+h*Y,Y,T-Y-Z,T-Y+Z
        b,d = Y,X+(h-1)*Y+Z
    else:
        rows = diagonal_forms()
        boundary = {sigma:sp.solve(F,sigma)[0]}
        parameters = [w,L,rho]
        units = [L,N,rho,rho*sigma-1,F,F.subs(w,-w)]
        p,r,q,u = T+G*X+w*Y,T+G*X-w*Y,T+X+w*Z,T+X-w*Z
        b,d = w*X+Y+Z,w*X-Y+Z
    bad = [{word:sp.factor(sp.sympify(c).subs(boundary)) for word,c in row.items()} for row in rows]
    assert dimensions(bad,parameters,5) == [1,4,10,20,35,59]
    steps = [(p,Y,(u,b)),(u,b,(q,Z)),(q,Z,(p,d)),(p,d,(p,Y))]
    rel = [sp.Matrix(4,4,[row.get(word,0) for word in words]) for row in rows]
    inverted = {f for value in units for f,_ in sp.factor_list(value)[1]}
    check_flag(rel,[(p,q),(q,r),(r,u),(u,p)],steps,(p,Y,Z),inverted)


if __name__ == '__main__':
    native_columns()
    for isotropic in (False,True):
        compare_charts(isotropic)
        boundary_and_flag(isotropic)
    print('PASS both diagonal charts, two native base changes, quintic divisors and all flag ranks')
