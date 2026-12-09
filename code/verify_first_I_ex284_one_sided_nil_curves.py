#!/usr/bin/env python3
"""One-sided intersecting nil parents: dimension <=1 on the generic A chart."""
from functools import lru_cache, reduce

from flint import fmpq_mpoly_ctx

from verify_first_I_ex281_common_line_dimension import necessary_rows
from verify_first_I_ex282_common_line_generic_curve import MOD, OriginalTwoRows, mod_eval
from verify_first_I_ex283_common_line_exceptional_parents import original_determinant,univariate

RING = fmpq_mpoly_ctx.get(("u","A","w","d","i"))
u,A,w,d,i = RING.gens()
ONE = RING.constant(1)
ZERO = RING.constant(0)
I = i**2+1
UNITS = [u,u-1,u+1,u**2+1,w]
r = u*A


def fraction(numerator, denominator=ONE):
    common = (numerator*ONE).gcd(denominator)
    return numerator*ONE//common,denominator//common


def add(x,y):
    return fraction(x[0]*y[1]+y[0]*x[1],x[1]*y[1])


def multiply(x,y):
    return fraction(x[0]*y[0],x[1]*y[1])


def neg(x):
    return -x[0],x[1]


def strip(q,gates):
    assert q
    for h in gates:
        g = q.gcd(h)
        while not g.is_constant():
            q = q//g
            g = q.gcd(h)
    return q


def graph(physical_a,eta,e):
    r = u*physical_a
    m = multiply(eta,multiply(e,fraction(ONE,r-1)))
    nn = multiply(add(m,fraction(r**2+r+1)),fraction(ONE,r))
    cc = multiply(add(add(e,neg(multiply(nn,fraction(physical_a*(u-physical_a))))),
                      fraction(1-u*physical_a**3)),fraction(ONE,(u**2-1)*physical_a))
    return nn,cc


def row_forms(physical_a,nn,cc,gates):
    rows = necessary_rows()
    forms = []
    for row in (rows[1],rows[3]):
        dn = max(q.degrees()[0] for q in row)
        dc = max(q.degrees()[3] for q in row)

        @lru_cache(None)
        def term(en,eu,ea,ec,ek):
            return (nn[0]**en*nn[1]**(dn-en)*cc[0]**ec*cc[1]**(dc-ec)
                    *u**eu*physical_a**ea*(i**ek % I))

        total = ZERO
        for degree,q in enumerate(row):
            part = sum((v*term(*m[:5]) for m,v in q.to_dict().items()),ZERO)
            total += part*(i*w)**degree*physical_a**(2-degree)
        forms.append(strip(total%I,gates))
    return forms


def generic_forms():
    xi = fraction(u*(1+w**2)+w*d,u)
    delta = add(multiply(fraction((r-1)*u),xi),neg(fraction((u-A)*d)))
    e = multiply(fraction((u**2-1)*(A**2-1)*(u-A)*(r-1)),delta[::-1])
    nn,cc = graph(A,fraction(d),e)
    forms = row_forms(A,nn,cc,UNITS+[i,A,A-1,A+1,r-1,u-A,delta[0]])
    assert [len(q) for q in forms] == [46,116]
    return forms,nn,cc


def specialize(q,index,num,den=ONE):
    degree = q.degrees()[index]
    return sum((RING.from_dict({m[:index]+(0,)+m[index+1:]:c})*num**m[index]*den**(degree-m[index])
                for m,c in q.to_dict().items()),ZERO)%I


def cf(q,index,power):
    return RING.from_dict({m[:index]+(0,)+m[index+1:]:c for m,c in q.to_dict().items() if m[index]==power})


def vertical(forms):
    P,Q = forms
    coeffs = [strip(cf(F,1,0),UNITS+[u+w*d]) for F in (P,Q)]
    gate = strip(coeffs[0].resultant(coeffs[1],3)%I,UNITS)
    assert strip(gate,[u-w,u*w-1]).is_constant()
    # Positive A-dimensional fibers can occur only over finitely many triples.
    for j,x,y in ((3,-u,w),(2,u,ONE),(2,ONE,u)):
        polynomial = specialize(P,j,x,y)
        content = reduce(lambda a,b:a.gcd(b),[cf(polynomial,1,k) for k in range(5)])
        assert strip(content,UNITS).is_constant()


def check():
    forms,nn,cc = generic_forms()
    vertical(forms)
    result = forms[0].resultant(forms[1],1)%I
    assert len(result) == 2347 and result.degrees() == (40,0,22,12,0)
    scalar, factors = result.factor()
    rebuilt = RING.constant(scalar)
    for f,exponent in factors:
        rebuilt *= f**exponent
    assert rebuilt == result
    nontrivial = []
    for f,e0 in factors:
        dd = f.degrees()[3]
        if dd == 0:
            assert strip(f,UNITS).is_constant()
            continue
        coeffs = [cf(f,3,j) for j in range(dd+1)]
        if not any(c and c.is_constant() for c in coeffs):
            assert strip(coeffs[-1].resultant(coeffs[-2],2),UNITS).is_constant()
        nontrivial.append(f)
    assert len(nontrivial) == 8 and sum(f.degrees()[3] for f in nontrivial)==10
    original = OriginalTwoRows()
    checks = []
    for iv in (256,MOD-256):
        forbidden = 0
        for f in nontrivial:
            boundaries = [(a,b) for a,b in ((u,ONE),(ONE,u),(ONE,ONE),(-ONE,ONE))
                          if all(not specialize(q,1,a,b)%f for q in forms)]
            assert len(boundaries)<=1
            uv = 2
            wv = 4 if len(f)==9 else 3
            ff = univariate(f,3,(uv,0,wv,0,iv))
            factors = ff.factor()[1]
            assert len(factors) == f.degrees()[3] and all(g.degree()==e==1 for g,e in factors)
            for g,_ in factors:
                dv = -int(g[0])%MOD
                vs = (uv,0,wv,dv,iv)
                polys = [univariate(q,1,vs) for q in forms]
                assert all(q.degree()==4 for q in polys)
                common = polys[0].gcd(polys[1])
                assert common.degree()==1
                av = -int(common[0])%MOD
                if boundaries:
                    a,b = boundaries[0]
                    assert av==mod_eval(a,vs)*pow(mod_eval(b,vs),-1,MOD)%MOD
                else:
                    args = (uv,av,wv,dv,iv)
                    assert av not in (0,1,MOD-1,uv,pow(uv,-1,MOD))
                    nv,cv = [mod_eval(q[0],args)*pow(mod_eval(q[1],args),-1,MOD)%MOD for q in (nn,cc)]
                    det = original_determinant(original,uv,iv,av,iv*wv%MOD,nv,cv)
                    assert det
                    checks.append(det)
            forbidden += bool(boundaries)
        assert forbidden == 4
    assert sorted(checks)==sorted([51317,29708,14196,10364,7001,5879,36020,14046,35606,48328,32301,15871])
    print("PASS. One-sided generic-A intersecting-nil locus has dimension at most one.")


if __name__ == "__main__":
    check()
