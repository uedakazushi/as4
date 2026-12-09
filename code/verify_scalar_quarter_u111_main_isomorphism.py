"""Main U111 projection normalizer on phase coordinates, quotient, inertia and ramification."""
import sympy as sym

from scalar_quarter_u111_positive_phase_graph import marked_chart


def verify():
    ring,_,C,_,_ = marked_chart(False)
    a0,x0,e0,_,w0 = ring.gens()
    # Entries in the alternating pairs (ac,aZ,aW,cZ,cW,ZW), at indices 6,...,11.
    assert C[9][10]==a0**3*w0 and C[9][11]==a0**3 and C[10][11]==-a0**3*e0
    assert C[7][11]==-a0**4 and C[8][11]==a0**4*e0
    assert C[7][8]==a0**5*(w0+(e0-1)*(x0-a0))
    a,r = sym.symbols('a r',nonzero=True)
    s,e,L = sym.symbols('s e L')
    def zero(f):
        numerator = sym.cancel(f).as_numer_denom()[0]
        return sym.rem(sym.rem(numerator,e*e+1,e),r**3-1,r)==0
    def cover(a,s,e,L):
        return a*a*L**2-2*e*(2*a-s)*(2-a*a*s)
    def centered(a,s,e,w):
        return 2*w+(e-1)*s
    w = (L-(e-1)*s)/2
    y = 1/a+a*s
    N = a*a*(w*w+(e-1)*s*w)-e*(2*a**4-3*a**3*(a+s)+a*a*(a+s)**2+3*a-(a+s))
    assert zero(4*N-cover(a,s,e,L))
    assert zero(centered(r*a,r*s,e,r*w)-r*L)
    assert zero(centered(a,s,-e,e*w)-e*L)
    assert zero(centered(1/a,y-1/a,e,-a*(w+(e-1)*s))+a*L)
    assert zero(cover(r*a,r*s,e,r*L)-r*cover(a,s,e,L))
    assert zero(cover(a,s,-e,e*L)+cover(a,s,e,L))
    assert zero(cover(1/a,a*s,e,-a*L)-cover(a,s,e,L)/a**2)
    A = sym.symbols('A',nonzero=True)
    B,M = sym.symbols('B M')
    moduli = lambda A,B,M:A*M*M-2*e*(2-B)*(2-A*B)
    assert zero(moduli(a**3,s/a,L/a)-cover(a,s,e,L)/a)
    assert zero(moduli(1/A,A*B,-A*M)-moduli(A,B,M))
    gates = lambda A,B:(A*B*B-4,A*(1-B)+1)
    g,h = gates(A,B)
    assert all(zero(f) for f in (gates(1/A,A*B)[0]-g,gates(1/A,A*B)[1]-h/A))
    assert zero(moduli(1,B,0)+2*e*(2-B)**2) and gates(1,2)==(0,0)
    assert gates(-1,0)[1]==0
    # If both averages occur among distinct roots, their ratio must be four.
    b = sym.symbols('b')
    assert sym.expand(b*(3-b)-2*(2-b))==sym.expand(-(b-1)*(b-4))
    print('PASS: the U111 main normalizer has the stated free quotient and scalar automorphisms throughout.')


if __name__=='__main__':
    verify()
