"""Check the physical endpoint coordinates and the common linear reciprocal relation."""
from sympy.polys.domains import QQ
from sympy.polys.fields import field


def check():
    _,a,b,V,X,n,uk,uj = field("a,b,V,X,n,uk,uj", QQ)
    # uk=beta_k/(X+alpha_k) and uj=beta_j/(X_z+alpha_j).
    B = a*b
    A = a+b
    Y = X/B
    r = (V-a)/(V-b)
    p = b*r/a
    s = (X+a)/(X+b)
    d,Z = a,r*b
    assert (r*d-s*Z)/(r*(s-1)) == X
    assert (r*d-Z)/(r*(s-1)) == X+b
    assert d*(p-1)/(r-1) == V
    assert ((1/V-1/a)/(1/V-1/b)) == p
    assert (Y+1/a)/(Y+1/b) == 1/s
    # For the two involutions, reversal exchanges the endpoints and swapping
    # the two nilpotents sends each endpoint to its multiplicative inverse.
    assert (V-b)/(V-a) == 1/r
    assert p*d/r == b and r/p/d == 1/b
    m = n-1-r-1/r
    m2 = n-1-p-1/p
    ell = m*(r*b-a-X*(r-1)*uk)/(a-b)
    ell2 = m2*(p/b-1/a-Y*(p-1)*uj)/(1/a-1/b)
    M = r*m
    E = (s-r)*M+r*(s-1)*ell
    beta = uk*(X+1)/(1+uk)
    assert (r-1)*M*X*(X+1)+E*(X+b)*(X+1-beta) == 0
    # This is the original first reciprocal row after setting
    # A_parent=r/u, a_parent=up, C=(ell-r-1)/u, c=u(ell2-p-1).
    incidence = n*s*r*p-n*r-r*(ell-r-1)+(s-1)*r*(ell2-p-1)+s*(ell-r-1)*p+s-r*r*p
    discrepancy = (r-1)*uk*m-d*(p-1)*uj*m2
    assert d*incidence+beta*E == -r*discrepancy/(1+b/X)
    D = V*V-V*A+B
    delta = A*A-4*B
    assert r+1/r == 2+delta/D
    assert p+1/p == 2+V*V*delta/(B*D)
    assert m2-m == (1-V*V/B)*delta/D
    assert (r*p-1)*(V-b)**2*a == (b-a)*(V*V-B)
    assert (discrepancy/(r-1)) == (uk-V*uj)*(n-3)-delta/D*(uk-V**3*uj/B)
    print("PASS endpoint parent graph, both nilpotent actions and native reciprocal scale")


if __name__ == "__main__":
    check()
