"""Recover n on Aa!=1, or the diagonal scale equation, from either reciprocal equation."""
from math import prod

from flint import fmpq_mpoly_ctx

from verify_first_I_diagonal_direct294_two_ratio_curves import rows

RING = fmpq_mpoly_ctx.get(("g","h","a","t","m","k","j"))
g,h,lam,t,m,k,j = RING.gens()
zero,one = RING.constant(0),RING.constant(1)


def fraction(numerator,denominator):
    common = numerator.gcd(denominator)
    return numerator//common,denominator//common


def main():
    cn = 2*t-g*t*t-h
    anti = g*t*t-h
    slope = g*t+h
    scale = (t+1)*slope
    yn,yz = g*t*t+2*g*t+h,g*t*t+2*h*t+h
    a,b = k*k-1,k*k-2*k-1
    aj,bj = j*j-1,j*j-2*j-1
    k1,k2 = a*lam*cn+2*t*b*g,aj*cn+2*t*bj*h*lam
    t1,t2 = a*(lam+1)*cn+b*(2*t*g-cn),aj*(lam+1)*cn+bj*lam*(2*t*h-cn)
    p1,p2 = anti**2-m*g*t*scale,anti**2-m*h*t*scale
    sn,sd = 2*t+anti,2*t-anti
    left = fraction(p1*t1-yn*scale*k1,slope*scale*k1)
    right = fraction(sn*(p2*t2-yz*scale*k2),sd*t*slope*scale*k2)
    substitution = ((m+3,one),left,right,(sn,sd),(g*t*(t+1),slope),
                    (sn*h,sd*g*t*t),(k,one),(j,one),(lam*t,one))
    expected = k*k2*p1+j*lam**2*k1*p2
    units = (k-1,k+1,j-1,j+1,g,h,t,slope,anti,cn,sn,sd,k1,k2)
    for row in rows()[:2]:
        degrees = row.degrees()
        numerator = sum((coeff*prod(u**i*v**(d-i) for i,d,(u,v) in
                                    zip(mon,degrees,substitution))
                         for mon,coeff in row.to_dict().items()),zero)
        denominator = prod(v**d for (_,v),d in zip(substitution,degrees))
        numerator,denominator = fraction(numerator,denominator)
        quotient,remainder = divmod(numerator,expected)
        assert not remainder
        for q in (quotient,denominator):
            assert q
            for u in units:
                while not q%u:
                    q //= u
            assert q.is_constant()
    print("PASS both original reciprocal equations equal the symmetric four-term law up to units.")


if __name__=="__main__":
    main()
