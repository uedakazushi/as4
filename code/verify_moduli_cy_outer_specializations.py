"""Check the nine coefficient limits of the two exterior boundaries."""
import sympy as sp


def check_outer_boundaries():
    t, sigma, q = sp.symbols("t sigma q", nonzero=True)
    h = sp.Rational(1, 64) - t**2/4
    C = 1/t + 32*q + 256*t**2*sigma*q**2
    delta = 16*t*sigma*q
    B, A = C + delta, C + 2*delta + sigma
    V = q - h*C + 2*h/t
    target = (A, B, C, V+t-h*(A-C), h**2*A, V-h*(B-C), V, h**2*B, h**2*C)

    # Specialize (FD2)--(FD5) and (FRE2) at s=0 after cancelling s in x2.
    p, m, k, z, v = t, -t, h, V, h**2*C
    d = sp.factor(k*p*z-m*v-2*k**2)
    assert sp.cancel(d-h*t*q) == 0
    J, f = m*h*z-p*v+k*m*t-2*k**2, v-k**2/t
    N = h*k*d/t + f*J
    x2, x6, x8 = v/k**2, z, v
    x7 = sp.cancel(-N/d)
    x4 = sp.cancel(-h**2/t+2*h*k*J/(t*d)+f*J**2/d**2)
    L = m/(k*p)
    x5 = sp.cancel(L*(x7-h*x6)+x8/k)
    x1 = sp.cancel(L*(x5-h*x2)+x6/k)
    x3 = sp.cancel(L*(x4-h*x5-h*t)+x7/k)
    x0 = sp.cancel(L*(x3-h*x1)+(x5-m)/k)
    assert all(sp.cancel(a-b) == 0 for a, b in zip(
        (x0,x1,x2,x3,x4,x5,x6,x7,x8), target))

    # For (FZ1), eliminate q's pole with the regular variable tq.
    y, z0 = sp.symbols("y z0")
    C, V = 4096*y, 64*z0
    tq = t*(V+h*C)-2*h
    sigma = sp.cancel((C-(1+32*tq)/t)/(256*tq**2))
    delta = 16*tq*sigma
    assert tq.subs(t,0) == -sp.Rational(1,32)
    assert sp.cancel(sigma.subs(t,0)-8192*(y-z0)) == 0
    B, A = C+delta, C+2*delta+sigma
    family = (A,B,C,V+t-h*(A-C),h**2*A,V-h*(B-C),V,h**2*B,h**2*C)
    final = (4096*y,4096*z0,4096*y,64*z0,y,64*y,64*z0,z0,y)
    assert all(sp.cancel(a.subs(t,0)-b) == 0 for a,b in zip(family,final))
    print("PASS: full-cross one- and zero-exterior boundaries, all nine coefficients")


if __name__ == "__main__":
    check_outer_boundaries()
