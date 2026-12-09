"""The full two-entry diagonal locus of the split rank-two mixed lifts."""
import sympy as sp

from exact_gaussian_hilbert import GaussianField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    residual,kernel,reduce_matrix,exact,native_columns,check_dimension,
    R,beta,gamma,a,b,c,d,f,g,i,k,l,m,o,p,r,t,u,
)

off = sp.Matrix([[0,1],[1,0]])
support = {f:0,k:1,o:1,r:0}


def linear_reduction():
    axis,V = residual(off,sp.diag(beta,gamma),ratio=R)
    assert reduce_matrix(axis,kernel).is_zero_matrix
    V = reduce_matrix(V,kernel).subs(support)
    H = V[1:,:]-V[1:,2]*V[0,:]
    values = {b:R*c+R*beta*u/(R-1),g:(R+1)*d-R*l,i:R*m+R*gamma*u/(R-1)}
    assert sp.factor(sp.Matrix([H[0,j] for j in (0,1,3)]).jacobian([b,g,i]).det()) != 0
    H = reduce_matrix(H,values)
    exact(H[0,5].subs(u,0),(R-1)/R)
    lv = d/R+t/(R-1)+(R-1)/(R*u)
    gv = ((R-1)**2+t**2+t*(R-1)**2/(R*u))/u**2
    exact(H[0,5],-u*(l-lv))
    exact(H[0,4].subs({l:lv,beta:1}),u**2*(gamma-gv)/(R-1))
    H = reduce_matrix(H,{l:lv,beta:1,gamma:gv})
    for row in range(1,5):
        H[row,4] = sp.factor(H[row,4]-t*H[row,5]/u)
    n2 = sp.fraction(H[2,4])[0]
    n3 = sp.fraction(H[3,4])[0]
    exact(n3-n2,t*u*(R-1)**2*(R+1)*(t*u-1))
    for row,var in ((1,d),(2,m),(4,p)):
        coeff = sp.factor(sp.diff(H[row,4],var))
        assert not coeff.has(a,c,d,m,p)
        num,den = sp.fraction(coeff)
        # All pivots only have factors R, R-1, u.
        assert all(poly in (R,R-1,u) for x in (num,den) for poly,_ in sp.factor_list(x)[1])
    return H


def branch(H, values):
    M = reduce_matrix(H,values)
    for row,var in ((1,d),(2,m),(4,p)):
        e = M[row,4]
        root = sp.factor(-e.subs(var,0)/sp.diff(e,var))
        M = reduce_matrix(M,{var:root})
    assert M[:,4].applyfunc(sp.cancel).is_zero_matrix
    return M


def eliminate_square(M, pivot, test, var):
    return sp.factor(sp.diff(M[pivot],var,2)*M[test]-sp.diff(M[test],var,2)*M[pivot])


def exceptions(H):
    M = branch(H,{t:0})
    exact(M[1,1],-((R**2-1)*c+u)/(R*u))
    exact(M[2,0],-((R-1)**2*c-u)/(u*(R-1)))

    M = branch(H,{R:-1})
    cv = a*t/u+u/2
    exact(M[1,0].subs(c,cv),0)
    assert sp.factor(sp.diff(M[1,0],c)) != 0
    M = reduce_matrix(M,{c:cv})
    exact(eliminate_square(M,(1,1),(1,3),a),-32*t**2*(t**2*u-t+u)/u**5)
    uv = t/(1+t**2)
    exact(M[1,1].subs(u,uv),-(4*a*(1+t**2)**3-t)/(t*(1+t**2)))
    exact(M[1,3].subs(u,uv),(4*a*(1+t**2)**3-t**3-2*t)/t)


def fourth_root(H):
    M = branch(H,{t:1/u})
    exact(eliminate_square(M,(1,0),(2,1),c),
          -2*(R+1)*(R**2+1)*((R-1)*c+u)/(R**2*u**3))
    exact(eliminate_square(M,(1,0),(3,5),c),
          2*(R+1)*(R**2+1)*(c-u)/(R**3*u**2))
    conic = (2+4*R*u**2)*a**2+2*u**4*c**2+2*u**3*a-2*u**5*c+u**6
    # Verify ideal membership on both fourth roots. The leading c^2 coefficient
    # is 2*u^4, so specialization at nonzero u preserves this division.
    for expr in M:
        num,den = sp.fraction(sp.factor(expr))
        assert all(poly in (R,R-1,u) for poly,_ in sp.factor_list(den)[1])
        nred = sp.rem(num,R**2+1,R)
        rem = sp.fraction(sp.cancel(sp.rem(nred,conic,c)))[0]
        assert sp.rem(rem,R**2+1,R)==0
    iv = sp.I
    exact(M[1,0].subs(R,iv),(1+iv)*conic.subs(R,iv)/(2*u**4))
    T = sp.Matrix([[2+4*R*u**2,0,u**3],[0,2*u**4,-u**5],[u**3,-u**5,u**6]])
    exact(T.det(),4*R*u**12)


def diagonal_coefficients(rr,uu,av,cv):
    tv = 1/uu
    gv = ((rr-1)**2+tv**2+tv*(rr-1)**2/(rr*uu))/uu**2
    dv = (1-rr)*(av*uu**2*(2+2*rr)+av*(1-rr)+uu**3)/(2*uu**4)
    mv = (-1-rr)*(cv*(-1+rr)+uu)*(uu**2-rr/2)/uu**4
    pv = -2*rr*(uu**2-rr/2)*(2*rr*av*uu**2+av+uu**3)/uu**8
    lv = dv/rr+tv/(rr-1)+(rr-1)/(rr*uu)
    return {**support,a:av,c:cv,u:uu,t:tv,d:dv,l:lv,p:pv,m:mv,
            b:rr*cv+rr*uu/(rr-1),g:(rr+1)*dv-rr*lv,i:rr*mv+rr*gv*uu/(rr-1),
            beta:1,gamma:gv}


def check_point():
    # A nonsingular conic point over Q(i), u=3 and secant slope h/u^2 at h=2.
    rr,uu,hh = sp.I,sp.Integer(3),sp.Integer(2)
    av = -uu**3*(1+rr*hh)/(1+2*rr*uu**2+hh**2)
    cv = (1+rr)*uu/2+hh*av/uu**2
    vals = diagonal_coefficients(rr,uu,av,cv)
    vals = {key:sp.simplify(val) for key,val in vals.items()}
    native = native_columns(off,1,vals[gamma],rr,vals,[u])
    check_dimension(native,GaussianField([u]),5,56)


if __name__ == "__main__":
    H = linear_reduction()
    exceptions(H)
    fourth_root(H)
    check_point()
    print("PASS: all diagonal coefficient candidates are the two fourth-root conics over u != 0")
