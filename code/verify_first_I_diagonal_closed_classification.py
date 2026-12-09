"""Check the parameter quotient and remaining existence fibres of the full diagonal theorem."""
from flint import fmpq, fmpq_mpoly_ctx

ring = fmpq_mpoly_ctx.get(("x","y","t","r"))
x,y,t,r = ring.gens()


def projection_data(x,y,t):
    return x*y,x**3+y**3,t*t


def main():
    p,q,T = projection_data(x,y,t)
    modul = r**6-1
    for a,b in ((x,y),(y,x)):
        data = projection_data(r*r*a,r**4*b,r**3*t)
        assert all((f-g)%modul == 0 for f,g in zip(data,(p,q,T)))
    assert q*q-4*p**3 == (x**3-y**3)**2
    delta = x*x*y*y-4*x**3-4*y**3+18*x*y-27
    assert delta == p*p-4*q+18*p-27
    assert delta.compose(x,x,t,r) == (x+1)*(x-3)**3
    # This polynomial cuts out G=0 in the linear marked quartic.
    G = -T*T+(2*x*x-6*x+8)*T-9*x*x+30*x-25
    assert G.subs({"x":1}) == -(T-2)**2
    assert G.subs({"x":fmpq(5,3)}) == -T*(T-fmpq(32,9))
    n,b = fmpq(5,3),fmpq(32,9)
    L = n+1-b
    M = (n-1)**2-b
    H = b*b+(n*n-3*n-8)*b+n**3-9*n*n+15*n+25
    assert L*M*H*(b-4) != 0
    print("PASS. Quotient invariants, cubic discriminant and all exceptional diagonal existence fibres checked.")


if __name__ == "__main__":
    main()
