"""Resolve the nonunit cross-pairing at ratio minus one, including zero gamma."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_three_entry import (
    R,beta,exact,factors,field_data,g,gamma,known_action,orbit,t,u,
)

y,z = sp.symbols("y z")


def moments(ep,cp,col,last):
    seq = orbit(ep,cp,col,last+1)
    return {n:sp.factor((seq[0].T*ep*seq[n+1]-seq[n].T*ep*seq[1])[0])
            for n in range(3,last+1,2)}


def nonzero_internal():
    bp = (4*gamma*u+t**2*u-4*t+4*u)/(gamma*u**3)
    source = {R:-1,beta:bp}
    m3 = moments(*field_data(source),3)[3]
    square = (gamma*u**2+t*u-2)**2-4*(t*u-1)*(t*u-1-u**2)
    exact(m3,2*square/u**4)
    tv = 1/u+u/(1-y**2)
    gv = 1/u**2+(2*y-1)/(1-y**2)
    vals = {R:-1,t:tv,gamma:gv,beta:sp.factor(bp.subs({t:tv,gamma:gv}))}
    exact(square.subs({gamma:gv,t:tv}),0)
    m5 = moments(*field_data(vals),5)[5]
    exact(m5,32*y*(y**2-1-u**2)/((y-1)**2*(y+1)**4))
    vals = {k:sp.sympify(value).subs(y,0) for k,value in vals.items()}
    exact(vals[beta],1/u**2-1)
    ep,cp,col = field_data(vals)
    X,Y = known_action(ep,orbit(ep,cp,col,4),col,u,3)
    piv = [0,2,3]
    N = X[piv,:]
    exact(N.det(),16*(u**2-1)/u**3)
    coeff = factors(X[1,:]*N.inv())
    target = factors(Y*N.inv())
    S = sp.zeros(4)
    S[1,1] = g
    for j,q in enumerate(piv):
        S[q,1] = S[1,q] = sp.factor(target[1,j]-coeff[j]*g)
    for i in piv:
        for j,q in enumerate(piv):
            S[i,q] = sp.factor(target[i,j]-coeff[j]*S[i,1])
    exact(S[0,3]-S[1,2],-1/u)


def zero_internal():
    ep,cp,col = field_data({R:-1,gamma:0,t:z/u})
    m3 = moments(ep,cp,col,3)[3]
    # The internal equation is 4u^2=z(4-z). No division by beta here.
    poly = sp.cancel(8*u**8*m3)
    exact(sp.rem(poly,4*u**2-z*(4-z),u),-z**4*(z-4)**2*(z-2))
    for sign in (1,-1):
        ep,cp,col = field_data({R:-1,gamma:0,u:sign,t:2*sign})
        X,Y = known_action(ep,orbit(ep,cp,col,4),col,sign,3)
        assert X[2,:].is_zero_matrix
        N = X[[0,1,3],:]
        assert sp.factor(N.det()/beta) in (-16,16)
        forced = factors(Y*N.inv())
        exact(forced[0,2]-forced[2,1],-sign)


if __name__=="__main__":
    nonzero_internal()
    zero_internal()
    print("PASS: no three-entry solution at ratio minus one off the unit product")
