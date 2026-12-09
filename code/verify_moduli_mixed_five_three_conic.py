"""The ordinary three-entry conics are divisors in the balanced closure."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    R, a, b, beta, c, d, eta, g, gamma, general, i, k, l, m, p, q, time_squared, u,
)
from verify_scalar_minus_zero_rank_five_complement_three_conic_boundary import coefficient_values


def specialize(expression, variable, value):
    expression = sp.cancel(expression)
    assert sp.denom(expression).subs(variable, value) != 0
    return sp.cancel(expression.subs(variable, value))


def main():
    H = R**2+1
    L = (R-1)**2*u**2-1
    q0 = 2*(R**2+(R-1)**2*u**2)/H
    D0 = 4*R**2*u**2+(R+1)**2
    target = coefficient_values(R,u,b,g)
    conic = u*(R**2-1)*(H**2*b**2+4*L*g**2)+H**3*b+2*H**2*g
    graph_equation, graph = general()
    inputs = {d:u*target[d], i:u*target[i], q:q0}
    def boundary(expression):
        return sp.cancel(specialize(expression,k,0).subs(inputs,simultaneous=True))
    assert sp.cancel(boundary(time_squared)-1/u**2) == 0
    assert sp.cancel(boundary(eta)/u**2-target[gamma]) == 0
    assert sp.cancel(q0/u**2-target[beta]) == 0
    coefficients = [a,b,c,d,g,i,l,m,p]
    for key in coefficients:
        assert sp.cancel(boundary(graph.get(key,key))-u*target[key]) == 0
    ratio = -u*(R-1)*D0/((R+1)*H**3)
    assert sp.cancel(boundary(graph_equation)-ratio*conic) == 0

    assert sp.expand(conic.subs(R,-1)-8*(b+g)) == 0
    negative = coefficient_values(-sp.S.One,u,-g,g)
    for key in [*coefficients,beta,gamma]:
        limited = specialize(target[key],R,-1).subs(b,-g)
        assert sp.cancel(limited-negative[key]) == 0
    print("PASS: regular coefficient graph at k=0, specialized conic, and R=-1 specialization.")


if __name__ == "__main__":
    main()
