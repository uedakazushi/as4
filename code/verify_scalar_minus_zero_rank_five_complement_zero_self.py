"""Cover all three/four-entry mixed lifts at zero self-pairing."""
import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    residual,kernel,reduce_matrix,exact,native_columns,check_dimension,
    R,beta,gamma,a,b,c,d,f,g,i,k,l,m,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_complement_same_column import pivot

form = sp.Matrix([[0,1],[1,0]])
base = {f:1,k:-1,o:1,r:1,u:0}
first = {b:R*a-2*R*c+R*l+m, i:-R*c+R*d+R*l-R*m+d+m-p,
         g:R**2*a-2*R**2*c+R**2*l+2*R*c-2*R*d-2*R*l+2*R*m-2*d-2*m+p}


def common():
    axis,V = residual(form,sp.diag(beta,gamma),ratio=R)
    assert reduce_matrix(axis,kernel).is_zero_matrix
    V = reduce_matrix(V,kernel).subs({o:1,u:0})
    H = V[1:,:]-V[1:,2]*V[0,:]
    exact(H[0,5],(R-1)*(f*r+k)/R)
    H = reduce_matrix(H,base)
    assert sp.factor(sp.Matrix([H[0,j] for j in (0,1,3)]).jacobian([b,g,i]).det()) != 0
    H = reduce_matrix(H,first)
    assert all(H[0,j]==0 for j in (0,1,3,5))
    return H


def generic_coefficients(ratio,zeta,time):
    """Normalized coefficients for every ratio other than 0, 1 and -1."""
    lo,hi = ratio-1,ratio+1
    den = lo*hi
    pos,neg = hi**2*zeta,lo**2/zeta
    aa = (hi**2*pos+lo**2*neg)/(4*lo*hi**2)
    bb = (hi**2*pos-lo**2*neg)/(4*lo*hi**2)
    pp = lo*(zeta+1/zeta)/4
    slope = (ratio**2+1)*time/(2*den)
    return {**base,t:time,a:aa+ratio**2*time/den,b:bb-slope,
            c:(pos+neg)/(4*hi),d:(pos-neg)/(4*hi)+time/2,
            g:aa+time/den,i:(pos+neg)/(4*hi),l:pp-ratio**2*time/den,
            m:lo*(zeta-1/zeta)/4-slope,p:pp-time/den,
            beta:-(ratio**2*time**2+lo**2)/(2*den),
            gamma:-(ratio**2*lo**2+time**2)/(2*den)}


def generic(H):
    unknown = [a,c,d,l]
    mat,rhs = sp.linear_eq_to_matrix([H[i,5] for i in range(1,5)],unknown)
    exact(mat.det(),4*(R-1)**2*(R+1)**3/R**3)
    vals = dict(zip(unknown,(mat.inv()*rhs).applyfunc(sp.factor)))
    N = reduce_matrix(H,vals)
    gv = pivot(N,0,4,gamma)
    N = reduce_matrix(N,{gamma:gv})
    bv = pivot(N,1,0,beta)
    N = reduce_matrix(N,{beta:bv})
    mid = m+(R**2+1)*t/(2*(R**2-1))
    end = p+t/(R**2-1)
    hyp = sp.factor(4*(end**2-mid**2)-(R-1)**2)
    exact(N[1,1],R*hyp/(2*(R-1)**2))
    z = sp.Symbol("z")
    params = {p:(R-1)*(z+1/z)/4-t/(R**2-1),
              m:(R-1)*(z-1/z)/4-(R**2+1)*t/(2*(R**2-1))}
    assert reduce_matrix(N,params).is_zero_matrix
    bp = -(R**2*t**2+(R-1)**2)/(2*(R**2-1))
    gq = -(R**2*(R-1)**2+t**2)/(2*(R**2-1))
    exact(bv.subs(params,simultaneous=True),bp)
    exact(gv.subs(beta,bv).subs(params,simultaneous=True),gq)
    assert sp.factor(vals[l]) == p-t
    closed = generic_coefficients(R,z,t)
    for key,expr in {**params,**vals,**first,beta:bp,gamma:gq}.items():
        exact(closed[key],expr.subs(closed,simultaneous=True))


def opposite(H):
    N = reduce_matrix(H,{R:-1})
    vals = {c:0,d:-m+p+t/2,l:2*m-p}
    assert sp.Matrix(N[1:,5]).jacobian([c,d,l]).rank()==3
    N = reduce_matrix(N,vals)
    assert N[:,5].is_zero_matrix
    gv = pivot(N,0,4,gamma)
    N = reduce_matrix(N,{gamma:gv})
    exact(8*N[3,3],4*m*t-4*p*t+t**2-4)
    mv = p-t/4+1/t
    N = reduce_matrix(N,{m:mv})
    bv = pivot(N,3,0,beta)
    N = reduce_matrix(N,{beta:bv})
    term = (t**2+4)*(2*a*t+2*p*t-t**2+4)
    exact(4*t**2*N[1,0],term)
    av = (t**2-4)/(2*t)-p
    assert N.subs(a,av).applyfunc(sp.cancel).is_zero_matrix
    assert N.subs(t,2*sp.I).applyfunc(sp.cancel).is_zero_matrix
    eq = {m:mv,a:av}
    bp = sp.factor(bv.subs(a,av))
    gq = sp.factor(gv.subs(m,mv).subs(beta,bp))
    coeff = {**base,**eq,p:p,t:t,beta:bp,gamma:gq}
    coeff.update({key:sp.factor(sp.sympify(vv).subs(m,mv)) for key,vv in vals.items()})
    coeff.update({key:sp.factor(vv.subs(R,-1).subs(coeff,simultaneous=True)) for key,vv in first.items()})
    cols = native_columns(form,bp,gq,-1,coeff,[p,t])
    check_dimension(cols,FractionField([p,t]),4,37)


if __name__ == "__main__":
    H = common()
    generic(H)
    opposite(H)
    print("PASS: all zero-self mixed lifts, hyperbola, opposite-ratio boundary and quartic obstruction")
