#!/usr/bin/env python3
"""Four explicit sheets exclude k²=-1 on the generic intersecting-nil chart."""
from functools import lru_cache

from flint import fmpq_mpoly, fmpq_mpoly_ctx

import verify_first_I_ex284_one_sided_nil_curves as source
from verify_first_I_ex286_three_nil_sheets import (
    BASE, ONE, ZERO, PHYSICAL, archive, extension, gcd_many, pair_difference,
    pair_product, pair_sum, phase_columns, primitive,
)

v0,w0 = BASE.gens()


def trace_fractions(v,w):
    return [(v**2*w**2-w**2-2,v**2*w+v-w),
            (2*v**2*w**2+v**2-1,w*(v**2-v*w-1))]


def replace(poly,j,num,den):
    ring = source.RING
    degree = poly.degrees()[j]
    return sum((c*ring.from_dict({m[:j]+(0,)+m[j+1:]:1})*num**m[j]*den**(degree-m[j])
                for m,c in poly.to_dict().items()),ring.constant(0))


def quadratic_remainder(poly,h,j):
    x = source.RING.gen(j)
    while poly and poly.degrees()[j]>=2:
        n = poly.degrees()[j]
        poly = source.cf(h,j,2)*poly-source.cf(poly,j,n)*x**(n-2)*h
    return poly


def cover():
    ring = source.RING
    u,A,w,d,V = ring.gens()
    one = ring.constant(1)
    (p,q),_,_ = source.generic_forms()
    real = q.subs({4:0})
    assert q-real == V*(u**2+1)*p/2
    # The last symbol now represents V, after splitting the Gaussian coefficients.
    P,Q = [source.strip(replace(f,1,u+V,1+u*V),[u,u-1,u+1]) for f in (p,real)]
    assert source.cf(P,3,2) == w*source.cf(Q,3,2)
    L = (P-w*Q)//(V+w)
    assert (V+w)*L == P-w*Q
    gates = [u,u-1,u+1,V,V-1,V+1,w]
    fork = (u+w*d)*((u**2+1)*(w**2+1)-u*(w**3+3*w)+(1-w**2)*d)
    for f in (P,Q):
        assert source.strip(replace(f,4,-w,one),[w,fork]).is_constant()
    traces = trace_fractions(V,w)
    parents = [den*(u**2+1)-num*u for num,den in traces]
    assert source.strip(P.resultant(Q,3),gates+[V+w]+parents).is_constant()
    assert source.strip(source.cf(P,3,2),gates).is_constant()
    for index,h in enumerate(parents):
        num,den = traces[index]
        qn,qd = (-(V*w+w**2+1),w) if index==0 else (one,V)
        # The only possible simultaneous zero of num and den on the open chart
        # would have V=±w; V=w is excluded at either squared value.
        scale,value = (one,2*one) if index==0 else (2*one,one)
        assert source.strip(num.resultant(den,0),[w,scale*w**2-value]).is_constant()
        assert source.strip(num.resultant(den,2),[V,V-1,V+1,scale*V**2-value]).is_constant()
        assert replace(den,4,w,one).gcd(scale*w**2-value).is_constant()
        assert not quadratic_remainder(replace(L,3,u*qn,qd),h,0)
        lc = quadratic_remainder(source.cf(L,3,1),h,0)
        assert source.strip(lc,gates+[den,V+w,w**2+1]).is_constant()
        # w²=-1 merges the two trace laws. The original leading coefficient is a unit.
        alternate = (d+u*V)*(V*d-u)
        correction = V*P-source.cf(P,3,2)*alternate
        assert not quadratic_remainder(correction,h,0)%(w**2+1)
    (a,b),(c,d0) = traces
    assert not (a*d0-b*c)%(w**2+1)


def physical_sheet(index):
    if index<2:
        trace,norm = ZERO,ONE
        F = extension(trace,norm)
        u,w = F(v0),F(w0)
        v = -w
        D = u+1/u
        ratio = -1/w if index==0 else (w**3+3*w-D*(w**2+1))/(1-w**2)
        extra = []
    else:
        num,den = trace_fractions(v0,w0)[index-2]
        trace,norm = num,den**2
        F = extension(trace,norm)
        v,w = F(v0),F(w0)
        u = F(0,1,den)
        D = F(num,0,den)
        assert not (u+1/u-D)
        ratio = -(v*w+w**2+1)/w if index==2 else 1/v
        extra = [F(den),v+w]
    A = (u+v)/(1+u*v)
    r = u*A
    eta = u*ratio
    xi = 1+w**2+w*ratio
    delta = (r-1)*u*xi-(u-A)*eta
    e = (u**2-1)*(A**2-1)*(u-A)*(r-1)/delta
    n = (r**2+r+1+eta*e/(r-1))/r
    C = (e-n*A*(u-A)-u*A**3+1)/(A*(u**2-1))
    if index==0:
        assert not (n-3)
        return None
    assert not D.b and not n.b
    gates = [v,v-1,v+1,w,u,u-1,u+1,u**2+1,A,A-1,A+1,u-A,r-1,n,n-1,n+1,n-3,
             delta,e,u+v,1+u*v]+extra
    units = {}
    for h in gates:
        for q in (h.numerator_norm(),h.den):
            assert q
            for factor,_ in q.factor()[1]:
                units[str(factor)] = factor
    return F,trace,norm,u,w,A,n,C,D,list(units.values())


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def minus(x,y):
    return tuple(a-b for a,b in zip(x,y))


def phase_rows(F,u,w,A,n,C,units):
    r = u*A
    p = w/A
    ph = [(-u**2*(r+1)/(2*r*(u**4-1)),-(r+u**2)*p/(2*(u**4-1))),
          (F(1)/2,-p/2),None,(F(0),p)]

    @lru_cache(None)
    def monomial(en,eu,ea,ec):
        return n**en*u**eu*A**ea*C**ec

    blocks = []
    for row in phase_columns():
        values = []
        for poly in row:
            val = [F(0),F(0)]
            for m,c in poly.to_dict().items():
                j = m[4]%4
                val[j%2] += (-1 if j>=2 else 1)*c*monomial(*m[:4])
            values.append(val)
        real,imag = F(0),F(0)
        for j in (0,1,3):
            a,b = values[j]
            c,d = ph[j]
            real += a*c-b*d
            imag += a*d+b*c
        blocks.extend([(real,imag),values[2]])
    den = ONE
    for pair in blocks:
        for x in pair:
            assert primitive(x.den,units).is_constant()
            den = den*x.den//den.gcd(x.den)
    rows = [tuple(y*(den//x.den) for x in pair for y in (x.a,x.b)) for pair in blocks]
    content = gcd_many([f for entry in rows for f in entry])
    assert primitive(content,units).is_constant()
    return [tuple(q//content for q in entry) for entry in rows]


def original_minors(sheet):
    F,tr,norm,u,w,A,n,C,D,units = sheet
    rows = phase_rows(F,u,w,A,n,C,units)

    def product(x,y):
        real = pair_difference(pair_product(x[:2],y[:2],tr,norm),pair_product(x[2:],y[2:],tr,norm))
        imag = pair_sum(pair_product(x[:2],y[2:],tr,norm),pair_product(x[2:],y[:2],tr,norm))
        return real+imag

    ctx = fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    raw = archive(PHYSICAL)['fresh_all15_literal_original_Q_in_physical_beta_unit_phase']
    raw = raw['all15_literal_original_Q_in_physical_unit_phase']
    necessary = {}
    for index in (0,1,2,5):
        poly = fmpq_mpoly(raw[index]['actual_literal_original_Q'],ctx)
        en = max(m[12]+m[13] for m in poly.to_dict())
        et = max(m[14] for m in poly.to_dict())
        coefficients = [(ZERO,)*4 for _ in range(3)]
        for m,c in poly.to_dict().items():
            j = m[12]+m[13]
            scalar = c*n.a**j*n.den**(en-j)*D.a**m[14]*D.den**(et-m[14])
            a,b = [i for i,e in enumerate(m[:12]) for _ in range(e)]
            for ia,ib,j in ((2*a,2*b,0),(2*a+1,2*b,1),(2*a,2*b+1,1),(2*a+1,2*b+1,2)):
                term = tuple(q*scalar for q in product(rows[ia],rows[ib]))
                coefficients[j] = plus(coefficients[j],term)
        assert not any(coefficients[2])
        h = gcd_many(coefficients[0]+coefficients[1])
        h = h//primitive(h,units)
        necessary[index] = [tuple(q//h for q in entry) for entry in coefficients[:2]]
    output = []
    for left,right in ((2,5),(0,1),(0,2)):
        a,b = necessary[left]
        c,d = necessary[right]
        h = minus(product(a,d),product(b,c))
        common = gcd_many(h)
        common = common//primitive(common,units)
        h = tuple(x//common for x in h)
        gaussian_norm = pair_sum(pair_product(h[:2],h[:2],tr,norm),pair_product(h[2:],h[2:],tr,norm))
        common = gcd_many(gaussian_norm)
        common = common//primitive(common,units)
        x,y = [z//common for z in gaussian_norm]
        polynomial = primitive(x*(x+tr*y)+norm*y**2,units)
        output.append(polynomial//gcd_many([polynomial,polynomial.derivative(0),polynomial.derivative(1)]))
    return output,units


def check(index):
    sheet = physical_sheet(index)
    if index==0:
        return
    (f,g,h),units = original_minors(sheet)
    vertical = gcd_many([primitive(f.resultant(q,1),units) for q in (g,h)])
    if index==1:
        assert vertical.is_constant()
        return
    alpha,beta = (1,2) if index==2 else (2,1)
    at_v,at_w = alpha*v0**2-beta,alpha*w0**2-beta
    assert primitive(vertical,[at_v]).is_constant()
    horizontal = gcd_many([q.resultant(at_v,0) for q in (f,g,h)])
    assert primitive(horizontal,[at_w]).is_constant()
    same_sign = sum((z*v0**sum(m) for m,z in f.to_dict().items()),ZERO)%at_v
    assert same_sign and same_sign.is_constant()


if __name__ == "__main__":
    cover()
    for j in range(4):
        check(j)
    print("PASS. Four exact sheets exclude all one-sided generic-A intersecting nil parents.")
