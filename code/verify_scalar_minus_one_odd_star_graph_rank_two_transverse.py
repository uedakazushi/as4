"""Universal transverse rank test and boundary obstructions for singular bundle pairing."""
import sympy as sp
from verify_scalar_minus_one_odd_star_horizontal_complete import native,x,y,z,m,n,o
from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions

A,B,C,D,g = sp.symbols('A B C D g')
q = sp.Matrix([[A,B],[B,C]])
r = sp.Matrix([[B,C],[C,D]])
V = x.row_join(y)


def invertible_tests():
    delta,eta = q.det(),r.det()
    for null in (False,True):
        if null:
            J = sp.Matrix([[0,n],[n,0]])
            L = n*r
            v = D+g*n*eta
            alpha,beta = D/(n*eta),-C/(n*eta)-g/v
            hz = -n*(A*D-B*C)
            equation = v*(A*D-B*C)+eta
        else:
            J = sp.diag(m,o)
            L = m*q
            v = C+g*m*delta
            alpha,beta = -v/(o*eta)-g,B/(o*eta)
            hz = -m*delta-o*eta
            equation = v*(m*delta+o*eta)-o*eta
        t = g*L.det()+L[1,1]
        residue = t*(alpha*q+beta*r-J.inv())+g*L+sp.diag(1,0)
        for value in [*residue,(g+alpha)*hz-1]:
            numerator = sp.cancel(value).as_numer_denom()[0]
            assert sp.rem(numerator,sp.expand(equation),A,B,C,D,g,m,n,o)==0


def active(c,d,k):
    return [
        {'yz':1,'zy':-1,'tx':1/c,'xt':1/c}, {'tz':1,'zt':1,'xy':c,'yx':-c},
        {'zx':1,'xz':-1,'zt':1,'tz':-1}, {'ty':1,'yt':1},
        {'tx':1,'xt':1,'xx':1,'yy':1,'zz':1,'tt':1-1/c**2},
        {'zx':1,'xz':-1,'xy':-c,'yx':-c,'yy':-d,'tt':-k}]


def radical(c,d,k,sign=0):
    common = [
        {'yz':1,'zy':-1,'zt':-1,'tz':1}, {'tx':1,'xt':1,'zt':-1,'tz':1},
        {'ty':1,'yt':1}, {'tz':1,'zt':1,'xy':1,'yx':-1}]
    if sign:
        return common+[
            {'tx':-1,'xt':-1,'xy':sign,'yx':sign,'tt':c},
            {'zx':1,'xz':-1,'tx':c*sign,'xt':c*sign,'xx':-sign,'yy':-d,'zz':-1,'tt':-k}]
    return common+[
        {'xx':1,'yy':c,'tx':c,'xt':c,'tt':c*(c+1)},
        {'zx':1,'xz':-1,'xy':-c,'yx':-c,'yy':-d,'zz':-1,'tt':-k}]


def compare(Q,S,gg,j,k,change,rows,pivot_words):
    A0 = m*j*Q+gg*z*z.T
    cur,image = native(Q,S,V,A0,k,j)
    assert (cur[3:,3:].subs({n:0,o:0})-gg*z*z.T).applyfunc(sp.factor).is_zero_matrix
    image = sp.kronecker_product(change,change)*image.subs({n:0,o:0})
    words = [u+w for u in 'xyzt' for w in 'xyzt']
    R = sp.Matrix([[row.get(w,0) for row in rows] for w in words])
    idx = [words.index(w) for w in pivot_words]
    assert R[idx,:].det() in (1,-1,2,-2)
    assert (image-R*R[idx,:].inv()*image[idx,:]).applyfunc(sp.factor).is_zero_matrix


def native_charts():
    a,c,d,k = sp.symbols('a c d k',nonzero=True)
    q1 = a**2*(x*x.T)+c**2*(y*y.T)+z*z.T
    q2 = c**2*(x*y.T+y*x.T)+d*(y*y.T)
    j = (c**2-1)/(m**2*a**2*c**2)
    compare(q1,q2,-1/(m*a*a),j,k,sp.diag(1,a/c,a,m*a*a),
            active(c,d*a/c**2,k*m**2*a**3),['yz','tz','zt','ty','yy','xz'])
    for sign in (0,1,-1):
        if sign:
            q1 = sign*(x*y.T+y*x.T)
            q2 = sign*x*x.T+d*y*y.T+z*z.T
            delta,j = -1,c/m**2
        else:
            q1 = x*x.T+c*y*y.T
            q2 = c*(x*y.T+y*x.T)+d*y*y.T+z*z.T
            delta,j = c,(1+1/c)/m**2
        compare(q1,q2,-1/(m*delta),j,k,sp.diag(1,1,1,m*delta),
                radical(c,d,k*(m*delta)**2,sign),
                (['yz','tx','yt','xy','yx','zz'] if sign else ['yz','xt','ty','tz','xx','zz']))


if __name__=='__main__':
    invertible_tests()
    native_charts()
    c,d,k = sp.symbols('c d k')
    for rows in [active(c,d,k),radical(c,d,k,-1)]:
        assert dimensions(rows,[c,d,k],4)==[1,4,10,20,36]
    assert dimensions(radical(c,d,d+2*c*c),[c,d],5)==[1,4,10,20,35,59]
    print('PASS transverse rank equations, four native charts and both quartic exclusions')
