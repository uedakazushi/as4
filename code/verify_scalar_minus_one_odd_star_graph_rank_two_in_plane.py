"""Rank-two graph coupling: curvature flags, the in-plane rank test and native charts."""
import sympy as sp

from verify_scalar_minus_one_odd_star_horizontal_complete import native,x,y,z,m,n,o
from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions

A,B,C,D,alpha,beta,g = sp.symbols('A B C D alpha beta g')
Q = sp.Matrix([[A,B,0],[B,C,0],[0,0,0]])
S = sp.Matrix([[B,C,0],[C,D,1],[0,1,0]])
V = x.row_join(y)


def check_schur():
    j,k = sp.symbols('j k')
    A0 = alpha*Q+beta*S+g*y*y.T
    cur,_ = native(Q,S,V,A0,k,j)
    u,v = A*n+B*o,B*n+C*o
    detq = A*C-B**2
    Hz = -m*detq-n*(A*D-B*C)-o*(B*D-C**2)
    H = sp.Matrix([[o,0,-v],[0,0,u],[-v,u,Hz]])
    assert (cur[:3,:3]-H).applyfunc(sp.expand).is_zero_matrix
    assert cur[:3,3:]==x*y.T
    assert (cur[3:,3:].subs({alpha:m*j+n*k,beta:n*j+o*k})-g*y*y.T).applyfunc(sp.expand).is_zero_matrix
    J = sp.Matrix([[m,n],[n,o]])
    matrix = A0.row_join(-sp.eye(3)).row_join(V).row_join(sp.zeros(3,1))
    matrix = matrix.col_join((-sp.eye(3)).row_join(H).row_join(sp.zeros(3,2)).row_join(x))
    matrix = matrix.col_join(V.T.row_join(sp.zeros(2,3)).row_join(J).row_join(sp.zeros(2,1)))
    matrix = matrix.col_join(sp.zeros(1,3).row_join(x.T).row_join(sp.zeros(1,2)).row_join(sp.Matrix([[g]])))
    pivot,rest = [2,5],[0,1,3,4,6,7,8]
    red = matrix[rest,rest]-matrix[rest,pivot]*matrix[pivot,pivot].inv()*matrix[pivot,rest]
    assert (red[3,:]-sp.Matrix([[0,beta*u-1,0,0,0,0,0]])).applyfunc(sp.expand).is_zero_matrix
    idx = [0,1,2,4,5,6]
    K2 = sp.Matrix([[A*alpha+B*beta,B*alpha+C*beta,-1],
                    [B*alpha+C*beta,C*alpha+D*beta+g+Hz*beta**2,-beta*v],[-1,-beta*v,o]])
    model = K2.row_join(sp.eye(3)).col_join(sp.eye(3).row_join(sp.diag(J,g)))
    assert (red[idx,idx]-model).applyfunc(sp.expand).is_zero_matrix
    delta = m*o-n*n
    assert sp.expand(D*u-C*v+Hz+m*detq)==0
    assert sp.expand(u*u-A*(n*u+o*v)+o*o*detq)==0
    assert sp.expand(v*v-C*(n*u+o*v)+n*n*detq)==0


def isotropic(d, L):
    s = -L*d**2/2
    return [
        {'xy':1,'yx':-1,'ty':-1,'yt':-1}, {'tx':1,'xt':1,'yt':s-d,'ty':s+d},
        {'xy':1,'yx':1,'yt':1+L*d,'ty':-1+L*d,'tt':L}, {'yz':1,'zy':-1,'yt':1-d,'ty':d-1},
        {'xx':1,'yz':1,'zy':1,'tt':1,'xy':s+1,'yx':s-1},
        {'tz':1,'zt':1,'yz':s,'zy':-s,'zx':-1,'xz':1,'xy':-s*s-d,'yx':s*s+d}]


def anisotropic(c,s,d,h,M,J,K):
    return [
        {'xy':1,'yx':-1,'ty':-1,'yt':-1}, {'tx':1,'xt':1,'yt':c*s-d,'ty':c*s+d},
        {'xx':1,'yy':c,'tt':J,'yt':-c*s+J*d,'ty':c*s+J*d}, {'yz':1,'zy':-1,'yt':h,'ty':-h},
        {'tx':1,'xt':1,'xx':M,'yy':M*c,'xy':c,'yx':c,'yz':1,'zy':1,'tt':M*J+K},
        {'tz':1,'zt':1,'yz':c*s,'zy':-c*s,'zx':-1,'xz':1,'xy':M*c-s*c*c,'yx':-M*c+s*c*c}]


def compare(q,r,mm,nn,oo,gg,j,k,t_scale,rows,piv):
    A0 = (mm*j+nn*k)*q+(nn*j+oo*k)*r+gg*y*y.T
    _,image = native(q,r,V,A0,k,j)
    change = sp.diag(1,1,1,t_scale)
    image = sp.kronecker_product(change,change)*image.subs({m:mm,n:nn,o:oo},simultaneous=True)
    words = [u+w for u in 'xyzt' for w in 'xyzt']
    rel = sp.Matrix([[row.get(w,0) for row in rows] for w in words])
    idx = [words.index(w) for w in piv]
    assert rel[idx,:].det() in (1,-1,2,-2,4,-4)
    assert (image-rel*rel[idx,:].inv()*image[idx,:]).applyfunc(sp.factor).is_zero_matrix


def native_charts():
    d,L,c,s,scale,M,h = sp.symbols('d L c s scale M h',nonzero=True)
    rate = -L*d*d/2
    q = x*y.T+y*x.T
    r = x*x.T+y*z.T+z*y.T
    compare(q,r,(rate**2+d)*scale,rate*scale,scale,(1-d)/scale,L/scale**2,
            (1-rate*L)/scale**2,scale,isotropic(d,L),['xy','tx','yx','yz','xx','zx'])
    J = c*(1+c*s*s)/d**2
    for cc,ss,dd,hh,mm,jj,kk in [
        (c,s,d,(1-d)/s,(1-d/c)/s,J,(1-J)/s),
        (1,0,1,h,M,1,-M-h),
        (-1/s**2,s,0,1/s,1/s,L,(1-L)/s)]:
        q = x*x.T+cc*y*y.T
        r = cc*(x*y.T+y*x.T)+y*z.T+z*y.T
        compare(q,r,mm*scale,scale,ss*scale,hh/scale,jj/scale**2,kk/scale**2,scale,
                anisotropic(cc,ss,dd,hh,mm,jj,kk),['xy','tx','xx','yz','zy','zx'])


if __name__=='__main__':
    check_schur()
    native_charts()
    d,L = sp.symbols('d L')
    assert dimensions(isotropic(d,L),[d,L],5)==[1,4,10,20,35,57]
    print('PASS in-plane Schur reduction, four native charts and isotropic Hilbert obstruction')
