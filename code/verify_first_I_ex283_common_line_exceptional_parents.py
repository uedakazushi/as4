#!/usr/bin/env python3
"""Unrestricted h=0 exceptional A charts away from k²+1, using the original Q0,Q1."""
from functools import lru_cache
from math import prod

from flint import nmod_poly

from verify_first_I_ex281_common_line_dimension import (
    G,K,U,a as e,t,identity,necessary_rows,strip,
    add,fraction,multiply,neg,
)
from verify_first_I_ex282_common_line_generic_curve import (
    BASE,MOD,OriginalTwoRows,coefficient,mod_eval,monic_polynomial,
)


def specialize_rows(rows, nn,cc, physical_a, p_num,p_den, gates, units):
    results = []
    for row in rows:
        dn = max(poly.degrees()[0] for poly in row)
        dc = max(poly.degrees()[3] for poly in row)

        @lru_cache(None)
        def image(n_power,u_power,a_power,c_power,k_power):
            return (nn[0]**n_power*nn[1]**(dn-n_power)*cc[0]**c_power*cc[1]**(dc-c_power)
                    *U**u_power*physical_a**a_power*K**k_power)

        value = G.constant(0)
        for i,poly in enumerate(row):
            part = sum((c*image(*m[:5]) for m,c in poly.to_dict().items()),G.constant(0))
            value += part*p_num**i*p_den**(2-i)
        results.append(strip(value,gates+units))
    return results


def one_chart(physical_a, rows):
    r = U*physical_a
    xnum = -K*(K**3*U-2*K**2*U**2*t+K**2*U-2*K**2*t-2*K*U**2*t
               +4*K*U*t**2-K*U-2*K*t-U)
    x = fraction(xnum,U*(K-1)*(K+1)**2)
    eta = fraction(-(K**3*U-K**2*U**2*t+K**2*U-K**2*t+2*K*U*t**2-K*U+U**2*t-U+t),
                   t*(K+1)**2)
    delta = add(multiply(fraction((r-1)*U),x),neg(multiply(fraction(U-physical_a),eta)))
    base = strip(delta[0],BASE+[t,e])
    m = multiply(eta,fraction(e,r-1))
    nn = multiply(add(m,fraction(r*r+r+1)),fraction(identity,r))
    cc = multiply(add(add(fraction(e),neg(multiply(nn,fraction(physical_a*(U-physical_a))))),
                      fraction(1-U*physical_a**3)),fraction(identity,(U**2-1)*physical_a))
    residuals = specialize_rows(rows,nn,cc,physical_a,t,physical_a,BASE,[t,e])
    assert all(f.degrees()[1] == 1 for f in residuals)
    return base,residuals,nn,cc


def univariate(q,idx,values,modulus=MOD):
    vals = [0]*(q.degrees()[idx]+1)
    for m,c in q.to_dict().items():
        val = int(c.p)*pow(int(c.q),-1,modulus)
        vals[m[idx]] += val*prod(pow(x,j,modulus) for i,(x,j) in enumerate(zip(values,m)) if i!=idx)
    return nmod_poly([x%modulus for x in vals],modulus)


def original_determinant(original,u,k,a,t,n,c):
    r,s = u*a%MOD,u*u%MOD
    p = t*pow(a,-1,MOD)%MOD
    x0 = -(s*(r+1)+r*(r+s)*p)*pow(2*r*(s**2-1),-1,MOD)%MOD
    X = (1-p)*pow(2,-1,MOD)%MOD
    mat = [[mod_eval(q,(n,u,a,c,k,0)) for q in row] for row in original.phase]

    def evaluate(y):
        theta = [sum(v*x for v,x in zip(row,(x0,X,y,p)))%MOD for row in mat]
        return [mod_eval(q,(*theta,n,n,(u+pow(u,-1,MOD))%MOD)) for q in original.quadrics]
    one,two = evaluate(0),evaluate(1)
    return (one[0]*two[1]-one[1]*two[0])%MOD


def check():
    original = OriginalTwoRows()
    full = necessary_rows()
    rows = [full[1],full[3]]
    samples = [[57903],[59508,53272],[16919,62534]]
    values = []
    for physical_a,choices in zip((U,identity,-identity),samples):
        b,forms,nn,cc = one_chart(physical_a,rows)
        assert strip(coefficient(b,3,b.degrees()[3]),BASE).is_constant()
        gates = BASE+[K**2+2*K-1]
        # Unit constant for the affine e equation, so 1/e is always uniquely regular.
        assert strip(b.resultant(coefficient(forms[0],1,0),3),gates).is_constant()
        elim_e = forms[0].resultant(forms[1],1)
        remaining = strip(b.resultant(elim_e,3),gates)
        factors = remaining.factor()[1]
        assert len(factors) == len(choices)
        for factor,_ in factors:
            matches = [k for k in choices if not mod_eval(factor,(2,0,k,0))]
            assert len(matches) == 1
            kv = matches[0]
            uv = 2
            assert all(mod_eval(g,(uv,1,kv,1)) for g in gates)
            av = mod_eval(physical_a,(uv,0,kv,0))
            args = (uv,0,kv,0)
            poly = univariate(b,3,args)
            assert poly.degree() == b.degrees()[3]
            gcd = poly.gcd(univariate(elim_e,3,args))
            assert gcd.degree() == 1
            tv = -int(gcd[0])%MOD
            assert tv
            one,two = [univariate(q,1,(uv,0,kv,tv)) for q in forms]
            assert one.degree() == 1 and one[0] and two.degree() == 1
            root = one.gcd(two)
            assert root.degree() == 1
            ev = -int(root[0])%MOD
            assert ev
            args = (uv,ev,kv,tv)
            nv,cv = [mod_eval(z[0],args)*pow(mod_eval(z[1],args),-1,MOD)%MOD for z in (nn,cc)]
            det = original_determinant(original,uv,kv,av,tv,nv,cv)
            assert det
            values.append(det)
    assert sorted(values) == sorted([20763,24789,5695,5741,2743])
    print("PASS. All exceptional A=u,1/u,+1,-1 intersecting parents away from k²=-1 are finite.")


if __name__ == "__main__":
    check()
