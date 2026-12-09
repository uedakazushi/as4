"""A common determinantal surface for the two coalescing balanced resonances."""
from itertools import combinations

import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_squares import K,q,scaled_residual
from verify_scalar_minus_zero_rank_five_four_both_balanced_resonant import rate
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange

I = sp.I
P,V,W,N,L = sp.symbols("P V W N L")
A,T = sp.symbols("A T")
H = k-1
linear = {
    a:-g+k**2*l+p+2*H*d*I-H*I,
    b:-I*g+k*m+I*p-H*d+H*(I+1)/2,
    c:-k*l-I*m-I*d+(k+3)*(I+1)/(2*K),
    i:k*I*m-p+I*d-(3*k+1)*(I-1)/(2*K),
}
base = {
    p:(1+P)/K,m:(1+I*N)/K,l:(1+L)/K,g:(k**2+P+2*H*V+H**2*W)/K,
    d:sp.Rational(1,2)+(-k*I*N+I*H*(V+sp.Rational(1,2)))/K,
}
matrix = sp.Matrix([[P+1,N+1,P-2*V+W,V-W],[N-1,-L-1,V-W,W]])


def coordinates(alpha,offset,infinity=False):
    if infinity:
        return {P:-1,V:-1,W:-1,N:-1,L:offset}
    return {P:(1+alpha)**2*offset,V:alpha*(1+alpha)*offset,W:alpha**2*offset,
            N:(1+alpha)*(1+alpha*(1+alpha)*offset),L:-(1+alpha)**2*(1+alpha**2*offset)}


def coefficients(ratio,sign,mixed,alpha,offset,infinity=False):
    time = sign*(ratio-1)*(mixed+1)/(mixed-1)
    U = (mixed+1)/time
    vals = {R:ratio,k:mixed,t:time,u:U,beta:2/U**2,gamma:2*mixed/U**2,o:1,f:1,r:1}
    # Coefficients of an expression over Q(I); allow either embedding.
    def embed(expr):
        if ratio==I:
            return expr
        assert ratio==-I
        return expr.xreplace({I:-I})
    sub = {k:mixed,**coordinates(alpha,offset,infinity)}
    scaled = {**base,**{key:expr.xreplace(base) for key,expr in linear.items()}}
    vals.update({key:sp.cancel(time*embed(w).subs(sub,simultaneous=True)) for key,w in scaled.items()})
    return vals


def recover():
    raw = scaled_residual(rate**2).subs({R:I,q:2/K},simultaneous=True)
    border = sp.Matrix([*raw[:4,4],*raw[4,:4]])
    assert sp.cancel(border[:4,:].jacobian((a,b,c,i)).det(method="domain-ge")-I*H**4/K**8)==0
    assert border.xreplace(linear).applyfunc(sp.cancel).is_zero_matrix and sp.cancel(raw[4,4])==0
    variables = (P,N,L,V,W)
    minors = [sp.Poly(matrix[:,list(rs)].det(),*variables) for rs in combinations(range(4),2)]
    sub = {**base,**{key:w.xreplace(base) for key,w in linear.items()}}
    native = [sp.Poly(sp.cancel(w.xreplace(sub)*K**2,extension=I),*variables) for w in raw[:4,:4]]
    monomials = sorted(set().union(*(w.monoms() for w in minors+native)))
    def rows(equations):
        return sp.Matrix([[w.coeff_monomial(mon) for mon in monomials] for w in equations])
    C,B = rows(minors),rows(native)
    chosen = list(C.rref()[1])
    change = (B[:,chosen]*C[:,chosen].inv()).applyfunc(sp.cancel)
    assert (change*C-B).applyfunc(sp.cancel).is_zero_matrix
    assert sp.cancel(change[[0,1,2,5,6,8],:].det(method="domain-ge")+256*k*K**12/H**3)==0
    for infinity in (False,True):
        M = matrix.subs(coordinates(A,T,infinity),simultaneous=True)
        if infinity:
            assert M[0,:].is_zero_matrix and M[1,0]==-2
        else:
            assert (M[1,:]-A*M[0,:]).applyfunc(sp.expand).is_zero_matrix
            # If row one vanished, W and all of row two would vanish as well;
            # the first entries of the two rows then force N=1 and N=-1.
            assert sp.expand(M[0,2]-T)==0


def check_exchanges():
    def tensor(values):
        return native_tensor(off,values[beta],values[gamma],values[R],values)

    for sign in (1,-1):
        for infinity in (False,True):
            target_offset = k**2*T if infinity else T/k**2
            vals = coefficients(I,sign,k,A,T,infinity)
            nxt = coefficients(I,sign,1/k,k*A,target_offset,infinity)
            assert (exchange(tensor(vals),[1,0,2,3],[-1,-1,k,1],-1)-tensor(nxt)).applyfunc(sp.cancel).is_zero_matrix


if __name__=="__main__":
    recover()
    check_exchanges()
    print("PASS: critical residual equals the six minors in every fiber, including the infinity lines and row action")
