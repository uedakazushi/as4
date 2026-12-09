"""The entire zero-self four-entry family is a divisor in the balanced component."""
import sympy as sp
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    R,a,b,beta,c,d,eta,g,gamma,general,i,k,l,m,p,q,t,time_squared,
)
from verify_scalar_minus_zero_rank_five_complement_zero_self import form, generic_coefficients
from verify_scalar_minus_zero_rank_five_four_zero_opposite import tensor
from verify_scalar_minus_zero_rank_five_four_negative_mixed_regular import native_tensor, pairs
from verify_moduli_cy_external_components import check_tangent

e,Q,z = sp.symbols("e Q z")
keys = [a,b,c,d,g,i,l,m,p]
target = generic_coefficients(R,z,t)


def main():
    F,graph = general()
    inputs = {Q:target[beta]/t**2,d:target[d]/t,i:target[i]/t}
    def limit(f):
        value = sp.cancel(f.subs({k:e-1,q:e*Q},simultaneous=True))
        assert sp.denom(value).subs(e,0) != 0
        return sp.cancel(value.subs(e,0).subs(inputs,simultaneous=True))
    assert sp.cancel(limit(time_squared)-t**2) == 0
    assert sp.cancel(limit(eta/(k+1))*t**2-target[gamma]) == 0
    for x in keys:
        assert sp.cancel(t*limit(graph.get(x,x))-target[x]) == 0
    assert limit(F) == 0
    gradient = -2*((R+1)*z-R+1)*((R+1)*z+R-1)/(t*z*(R+1))
    assert sp.cancel(limit(F.diff(d))-gradient) == 0

    T,Z = sp.symbols("T Z")
    I = sp.I
    arc = generic_coefficients(-1+e,2*I/e+Z,2*I+e*T)
    end = {x:sp.cancel(v).subs(e,0) for x,v in arc.items()}
    assert all(not sp.sympify(v).has(sp.zoo,sp.nan) for v in end.values())
    top = native_tensor(form,end[beta],end[gamma],-1,end)
    assert all(sp.expand(v) == 0 for v in top-tensor(2*I,I*T-1,-Z-I))

    s0, q0 = t/(R-1), (R+1)*z/(R-1)
    delta = s0*(s0**2-1)*(R-1)**2
    A0 = R*(s0**2-1)**2+2*(R**2+1)*s0**2
    point = {R:2,t:3,z:5}
    assert (delta*(q0**2-1)+2*A0*q0).subs(point) == 11916
    top = native_tensor(form,target[beta],target[gamma],R,target)
    columns = sp.Matrix.hstack(*[top[:,4*j+n]+top[:,4*n+j] for j,n in pairs])
    check_tangent("zero self",columns,point,(44,41,15,3,18))
    print("PASS: balanced limits and opposite zero-self table.")


if __name__ == "__main__":
    main()
