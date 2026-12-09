"""Exclude the complete two-sided intersecting parent chart over characteristic zero."""
from itertools import combinations
from first_I_intersecting_two_sided_graph import (
    R,Z,O,u,k,d,GATES,monic,trim,parts,frac,content,rows_on_graph,check_baseline,
)


def field_gcd(polynomials,mod):
    # Polynomials in d over Q[k]/(k²+2k+c).
    def inverse(a):
        conj=a.compose(*( -2-k if i==5 else v for i,v in enumerate(R.gens())))
        norm=a*conj%mod
        assert norm.is_constant() and norm
        return conj/norm

    def lead(a):
        return parts(a,(9,))[(a.degrees()[9],)]

    def normal(a):
        return (a*inverse(lead(a)))%mod if a else a

    def remainder(a,b):
        assert lead(b)==O
        while a and a.degrees()[9]>=b.degrees()[9]:
            a=(a-lead(a)*d**(a.degrees()[9]-b.degrees()[9])*b)%mod
        return normal(a)

    g=Z
    for f in polynomials:
        f=normal(f%mod)
        while f:
            g,f=f,remainder(g,f)
    return g,remainder


def field_contradiction(minors,mod):
    reduced=[f%mod for f in minors if f%mod]
    physical=d*((k+1)*d-1)*((k+1)*d-2)*((k*k-1)*d-2*k)
    g=Z
    for i in range(min(6,len(reduced))):
        for q in reduced[i+1:]:
            value=reduced[i].resultant(q,2)%mod
            g,rem=field_gcd((g,value),mod)
            if g and (g==O or not rem(physical**g.degrees()[9]%mod,g)):
                return
    raise AssertionError('The d resultants must be supported on excluded gates')


def main():
    check_baseline()
    rows=rows_on_graph()
    minors=sorted([trim(a*e-b*c,GATES)
                   for i,(a,b) in enumerate(rows) for c,e in rows[:i]],key=len)
    assert len(minors)==21 and all(minors)
    first=minors[0]
    assert first.degrees()[2]==1
    same=k*k+2*k-1
    other=k*k+2*k+3
    lead=first.derivative(2)
    constant=first.subs({2:0})
    assert monic(lead.gcd(constant))==same
    # Homogenized substitution gives a necessary eliminant even when the leading coefficient vanishes.
    eliminants=[trim(frac(p,2,-constant,lead),GATES) for p in minors[1:9]]
    g=content(eliminants)
    assert monic(g)==same**2
    divided=[f/g for f in eliminants]
    univariate=content([divided[0].resultant(z,9) for z in divided[1:]])
    assert trim(univariate,(k,k-1,k+1,other))==O
    for mod in (same,other):
        field_contradiction(minors,mod)
    print('PASS. Every intersecting ordinary pair with k²+1 nonzero is excluded, for all first-form coefficients. No open rank or denominator assumption remains.')


if __name__=='__main__':
    main()
