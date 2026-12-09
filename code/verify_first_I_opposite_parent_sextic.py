"""The negative intrinsic parent on form I lies over the original cubic or its u² multiple."""
from verify_first_I_gdim306_positive_moving_parent import (
    RING, ZERO, ONE, x, y, u, A, C, incidence, frame, kernel, eliminate,
)

PIVOTS = (
    ((12,0),(9,3),(0,2),(7,9),(2,11),(1,10),(6,8)),
    ((9,0),(6,3),(0,6),(10,1),(1,11),(11,8),(2,9)),
    ((6,0),(0,4),(10,3),(2,5),(1,1),(8,8)),
)


def other_contraction(row):
    """Clear one common u power in the coefficient substitution u -> 1/u."""
    degree = max(q.degrees()[2] for q in row)
    return [RING.from_dict({(i,j,degree-v,a,c):value for (i,j,v,a,c),value in q.to_dict().items()})
            for q in row]


def coefficient_rows():
    m,F = kernel(),frame()
    cases = [((A,ZERO,C,ONE),(0,2)),((ONE,ZERO,C,ZERO),(2,3)),((ZERO,ZERO,ONE,ZERO),(0,3))]
    active = None
    for index,(parent,axes) in enumerate(cases):
        equations,beta = incidence(m,F,parent,-ONE,axes)
        if index == 2:
            beta = other_contraction(beta)
        residual,used = eliminate(equations,beta,PIVOTS[index])
        if index:
            assert set(residual) == {12} and residual[12].is_constant()
            assert residual[12]
        else:
            active = residual,used
    return active


def verify_collisions():
    # Compute the resultant in the unscaled generator A of the coefficient ring.
    s = u*u
    p,q = x*y,x**3+y**3
    f = A**3-y*A*A+x*A-1
    g = A**3-s*y*A*A+s*s*x*A-s**3
    a = s*s+1
    numerator = a**3-(p-3)*s*a*a+(q-5*p+3)*s*s*a-(p*p-2*q+4*p-1)*s**3
    assert f.resultant(g,3) == (1-s)**3*numerator


def main():
    residual,used = coefficient_rows()
    assert len(used) == 7 and set(residual) == {8,10,11}
    h,l,s = u*A,u*C,u**2
    d,e = 1-h*x-h*l,h*y-h*h+l
    p = s*d+h*e
    q = s*(-x*l-y-l*l+h)+h*d
    assert 32*s*residual[10] == p and 8*u*residual[8] == q
    assert residual[11] == -4*residual[10]
    assert p.subs({"A":0}) == s
    f = h**3-y*h*h+x*h-1
    second = h**3-s*y*h*h+s*s*x*h-s**3
    extra = h**3+h*l*s+s*s
    assert h*h*q+s*p == d*extra
    assert (s-1)*d == f+p
    assert (s-1)*extra == -second-s*p
    assert p.derivative(4) == u*h*(1-s)
    verify_collisions()
    print("PASS. Seven invertible pivots, both projective boundaries and the product of the two monic cubics on all opposite-parent coefficient fibres.")


if __name__ == "__main__":
    main()
