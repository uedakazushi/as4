"""The two mixed entries over one complementary eigenline, at all coefficients."""
import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    residual,kernel,reduce_matrix,exact,native_columns,check_dimension,
    R,beta,gamma,a,b,c,d,f,g,i,k,l,m,o,p,r,t,u,
)


def pivot(M, row, col, var):
    expr = sp.cancel(M[row,col])
    coeff = sp.diff(expr,var)
    assert var not in coeff.free_symbols and coeff != 0
    return sp.factor(-expr.subs(var,0)/coeff)


base = {d:0,i:0,f:0,k:0,o:1,r:0,c:0}


def zero_pairing(H):
    N = reduce_matrix(H,{u:0})
    exact(N[2,5],g)
    exact(N[1,5], b-R*t/(R-1))
    tv = (R-1)*b/R
    mv = tv-R/b
    gv = R*(R-1)+mv*tv
    exact(N[4,0],1+b*(m-t)/R)
    exact(R*N[0,4], gamma-R*(R-1)-m*t)
    N = reduce_matrix(N,{g:0,t:tv,m:mv,gamma:gv})
    exact(N[1,0],2*b*c/R)
    exact(N[3,0],(R**2*a+b**2*l)/(R*b))
    aa = -b**2*l/R**2
    assert reduce_matrix(N,{a:aa,c:0}).is_zero_matrix
    vals = {**base,u:0,p:0,g:0,b:b,l:l,a:aa,t:tv,m:mv,gamma:gv,beta:beta}
    xs = [R,b,l,beta]
    cols = native_columns(sp.eye(2),beta,gv,R,vals,xs)
    check_dimension(cols,FractionField(xs),3,21)


def nonzero_pairing(H):
    N = reduce_matrix(H,{u:1,t:-(R-1)*m/R})
    exact(N[3,3],-c*gamma/(R-1))
    exact(N[3,5],2*c*m)
    assert sp.factor(N[0,4].subs({gamma:0,m:0})) != 0
    N = N.subs(c,0)
    for sign in (1,-1):
        axis = reduce_matrix(N,{gamma:0,m:sign*R})
        exact(pivot(axis,1,3,b),-sign*R)
        exact(axis[4,0].subs(b,-sign*R),2*(1-R))

    subs = {}
    for row,col,var in ((0,4,beta),(4,0,a),(4,1,b)):
        # Only R, R-1 and gamma divide these pivots.
        fac = sp.factor(sp.diff(N[row,col],var))
        assert fac.subs(gamma,1) != 0 and fac.free_symbols <= {R,gamma}
        val = pivot(N,row,col,var)
        subs = {key:sp.factor(x.subs(var,val)) for key,x in subs.items()}
        subs[var] = val
        N = reduce_matrix(N,{var:val})
    exact(N[1,3].subs(m,0),-gamma/(R*(R-1)))
    exact(N[2,3],m*((R-1)**2*g-R*(R+1)*gamma)/R**2)
    gg = R*(R+1)*gamma/(R-1)**2
    N = reduce_matrix(N,{g:gg})
    gv = m**2*(R-1)**2*(R+1)*(3*R-1)/R**2
    exact(N[1,3],(gv-gamma)/(R*(R-1)))
    N = reduce_matrix(N,{gamma:gv})
    z,L = sp.symbols("z L")
    eqs = []
    for row,col in ((1,4),(3,1)):
        num = sp.fraction(sp.factor(N[row,col]))[0]
        eqs.append(sp.expand(num).subs({l*m**2:L,m**2:z},simultaneous=True))
    mat,rhs = sp.linear_eq_to_matrix(eqs,[L,z])
    determinant = (R-1)**4*(R+1)**2*(3*R-1)**2
    assert sp.factor(mat.det()/determinant) in (1,-1)
    lm2,m2 = [sp.factor(x) for x in mat.inv()*rhs]
    exact(m2,4*R**4/((R-1)**2*(R+1)*(3*R-1)))
    ll = sp.factor(lm2/m2)
    assert reduce_matrix(N,{l:ll}).subs(m**2,m2).applyfunc(sp.cancel).is_zero_matrix

    h0 = sp.Symbol("H")
    rr = (1+h0**2)/(3-h0**2)
    mm = 2*rr**2/((rr-1)*(rr+1)*h0)
    exact(m2.subs(R,rr),mm**2)
    values = {**base,**subs,g:gg,gamma:gv,l:ll,m:m,t:-(R-1)*m/R,p:R*gamma/(R-1),u:1}
    for key, raw in values.items():
        val = sp.sympify(raw).subs(g,gg).subs(gamma,gv)
        values[key] = sp.factor(val.subs({R:rr,m:mm},simultaneous=True))
    cols = native_columns(sp.eye(2),values[beta],values[gamma],rr,values,[h0])
    check_dimension(cols,FractionField([h0]),5,59)


if __name__ == "__main__":
    axis,V = residual(sp.eye(2),sp.diag(beta,gamma),ratio=R)
    assert reduce_matrix(axis,kernel).is_zero_matrix
    V = reduce_matrix(V,kernel).subs({f:0,k:0,o:1,r:0})
    H = V[1:,:]-V[1:,2]*V[0,:]
    exact(R*H[0,0],d)
    exact(R*H[0,1],i)
    exact(R*H[0,3],p-R*gamma*u/(R-1))
    H = reduce_matrix(H,{d:0,i:0,p:R*gamma*u/(R-1)})
    exact(H[0,5],-u*(R*t+(R-1)*m)/(R*(R-1)))
    zero_pairing(H)
    nonzero_pairing(H)
    print("PASS: same-column couplings, both self-pairing strata and all Hilbert obstructions")
