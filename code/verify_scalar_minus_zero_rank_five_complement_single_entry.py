"""Non-even split lifts with a rank-two eigenform and one nonzero coupling entry."""
import sympy as sp

from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    residual, kernel, reduce_matrix, exact, native_columns, check_dimension,
    a,b,c,d,f,g,i,k,l,m,o,p,r,t,u,R,beta,gamma,delta,
)

off = sp.Matrix([[0,1],[1,0]])
single = {f:0,k:0,o:1,r:0,b:0,g:0}


def native(values,ratio,bp,bq,coeffs,field,degree,expected):
    values = {**single,**values,beta:bp,gamma:bq}
    mat = native_columns(off,bp,bq,ratio,values,coeffs)
    check_dimension(mat,field,degree,expected)


def run():
    axis,V = residual(off,sp.diag(beta,gamma),ratio=R)
    assert reduce_matrix(axis,kernel).is_zero_matrix
    V = reduce_matrix(V,kernel).subs({f:0,k:0,o:1,r:0})
    H = V[1:,:]-V[1:,2]*V[0,:]
    exact(H[0,0],-b/R)
    exact(H[0,1],-g/R)
    exact(H[0,3],gamma*u/(R-1)-i/R)
    H = reduce_matrix(H,{b:0,g:0,i:R*gamma*u/(R-1)})
    exact(R*(R-1)*H[0,4],-R*(R-1)**2+R*beta*gamma*u**2+(R-1)*d*t)
    exact(R*(R-1)*H[0,5],u*((R-1)*d+R*t))
    exact(H[2,3],-gamma*t*u/(R-1))
    N = reduce_matrix(H,{gamma:0,t:-(R-1)*d/R})
    exact(N[0,4],-(R-1)*(R**2+d**2)/R**2)
    exact(N[3,1],(-R**2+(2*R-1)*d**2)/R)
    N = reduce_matrix(H,{t:0,d:0,beta:(R-1)**2,gamma:1,u:1})
    exact(N[1,1],-a/(R-1))
    exact(N[2,5],(R-1+c)/(R-1))
    N = reduce_matrix(N,{a:0,c:delta})
    exact(N[3,5],-2*m*(R-1))
    exact(N[3,3],((R-1)**2*p+l-1)/(R-1))
    assert reduce_matrix(N,{p:(1-l)/(R-1)**2,m:0}).is_zero_matrix
    native({u:1,t:0,d:0,a:0,c:delta,i:R/(R-1),l:l,m:0,p:(1-l)/(R-1)**2},
           R,(R-1)**2,1,[R,l],FractionField([R,l]),3,21)

    N = H.subs(u,0)
    exact(N[0,4],(d*t-R*(R-1))/R)
    exact(N[3,1],-R+d**2-d*t)
    for sg in (1,-1):
        NN = reduce_matrix(N,{d:sg*R,t:sg*(R-1)})
        exact(NN[1,0],-2*sg*a)
        exact(NN[3,3],-sg*m*(R-1)-c*p/R-gamma/(R-1))
        mm = -sg*(c*p/R+gamma/(R-1))/(R-1)
        ll = -(c**2*p*(R**2-1)+2*R**2*c*gamma)/(2*R**2*(R-1)**2)
        NN = reduce_matrix(NN,{a:0,m:mm})
        exact(NN[4,3],-sg*p*(R**2+1)/R)
        exact(NN[3,4],-2*(R-1)*(l-ll))
        NN = reduce_matrix(NN,{l:ll})
        assert NN.subs(p,0).applyfunc(sp.cancel).is_zero_matrix
        assert NN.subs(R,sp.I).applyfunc(sp.cancel).is_zero_matrix
        for ratio,pp,coeffs in ((R,0,[R,beta,gamma,c]),(sp.I,p,[beta,gamma,c,p])):
            vals = {u:0,d:sg*ratio,t:sg*(ratio-1),i:0,a:0,c:c,p:pp,
                    m:mm.subs({R:ratio,p:pp}),l:ll.subs({R:ratio,p:pp})}
            special = ratio==sp.I
            field = GaussianField(coeffs) if special else FractionField(coeffs)
            native(vals,ratio,beta,gamma,coeffs,field,4 if special else 3,37 if special else 21)


if __name__ == "__main__":
    run()
    print("PASS: one-entry coupling, both signs, generic and fourth-root dimension obstructions")
