"""Exclude the last conic of Fermat square-net projections at all closed values."""
from verify_scalar_quarter_onepoint_direct309_fermat_ramification_empty import ROOT
from verify_scalar_quarter_onepoint_direct310_fermat_conic import BASE,check_identity,t,h

WEIGHTS = ROOT / "scalar_quarter_onepoint_direct311_fermat_complete.json.gz"


def check():
    count,den = check_identity(WEIGHTS)
    F = t*t*h*h+t*t+h*h
    G = 2*t*t*h*h-t*t+h*h
    H = t**4*h*h-t**4+3*t*t*h*h+2*t*t+4*h*h
    assert count==263 and den == (h*h-1)*h**6*(t*t-1)**4*(t*t-h*h)**4*G*H/2
    candidate = G*H
    elim = F.resultant(candidate,"h")
    swapped = F.resultant(candidate.compose(h,t),"h")
    cubic = t**4+t*t+1
    assert elim==4*t**8*cubic**2*(3*t*t+2)**2
    assert elim.gcd(swapped)==t**8*cubic**2
    # t² and h² are the two distinct roots of U²+U+1.
    # Hence (t/h)² is also a nonidentity cubic root.
    a,b = BASE.gens()
    assert (a*a+a+1)-(b*b+b+1)==(a-b)*(a+b+1)
    assert (a*a+a+1)-a*(a+b+1)==1-a*b
    assert (a+b+1)**2-2*(a+b+1)-a*b+1 == a*a+a*b+b*b
    assert (t*t-1)**2+3*t*t == cubic
    print("PASS. All residual Fermat graphs lie on the excluded symmetric locus. The square-net classification is complete.")


if __name__ == "__main__":
    check()
