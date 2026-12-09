#!/usr/bin/env python3
"""Check the three necessary parent projections at s=11 and its true reciprocal."""
import hashlib
import json
import resource
import signal

from flint import fq_default_ctx, fq_default_poly_ctx, fmpz_mod_poly_ctx, nmod_mpoly_ctx, nmod_poly

from first_I_reflected_regular_points import archive
from verify_first_I_qplus_structural269_r1_order import CERT, SHA


P, K = 65537, 4079
SIZE, BLOCK = 32768, 4096
ROOT = 9
CTX = nmod_mpoly_ctx.get(('n','r','ell'),P)
N, R, ELL = CTX.gens()


def plane_polys(packet, s, swapped=False):
    forms = []
    for stored in packet:
        terms = {}
        for i,j,h,t,a,b in stored:
            m = i,h,t
            terms[m] = (terms.get(m,0)+(a+K*b)*pow(s,j,P)) % P
        forms.append(CTX.from_dict(terms))
    if swapped:
        forms[0],forms[1] = forms[1],forms[0]
    assert [f.degrees()[2] for f in forms] == [8,8,11]
    site_a = R*N-R**2-R-1
    site_b = s*R*N-s*R-s**2-R**2
    divisor = site_a**4*site_b**4*R**25*(R-1)**4*(R-s)**4
    out = []
    for g, degree in zip(forms[1:], ((56,143,0),(88,202,0))):
        h,remainder = divmod(forms[0].resultant(g,2),divisor)
        assert not remainder and h.degrees() == degree
        out.append(h)
    return out


def chirp(root):
    term = power = 1
    out = []
    for _ in range(2*SIZE):
        out.append(term)
        term = term*power % P
        power = power*root % P
    return out


def fourier(poly, positive, negative, start, end):
    # Evaluate at root**i in [start,end) by the binomial-coefficient convolution identity.
    d = poly.degree()
    if d < 0:
        return [0]*(end-start)
    a = nmod_poly([int(c)*negative[j] % P for j,c in enumerate(poly.coeffs())][::-1],P)
    product = (a*nmod_poly(positive[start:end+d],P)).coeffs()
    return [int(product[i+d])*negative[start+i] % P if i+d < len(product) else 0 for i in range(end-start)]


def formal_resultant(f, g, d, e):
    if not f or not g:
        return 0
    a,b = f.degree(),g.degree()
    if a<d and b<e:
        return 0
    if a == d:
        factor = pow(int(f.leading_coefficient()),e-b,P)
    else:
        factor = (-1)**((d-a)*e)*pow(int(g.leading_coefficient()),d-a,P)
    return factor*int(f.resultant(g)) % P


def flat(forms, positive, negative):
    coefficients = []
    for poly in forms:
        rows = [{} for _ in range(int(poly.degrees()[0])+1)]
        for (i,j,_),v in poly.to_dict().items():
            rows[int(i)][int(j)] = int(v)
        coefficients.append([nmod_poly([row.get(j,0) for j in range(max(row)+1)],P)
                             if row else nmod_poly([],P) for row in rows])
    d,e = [len(a)-1 for a in coefficients]
    cap = d*int(forms[1].degrees()[1]) + e*int(forms[0].degrees()[1])
    assert (d,e,cap) == (56,88,23896)
    values = []
    for start in range(0,SIZE,BLOCK):
        stop = start+BLOCK
        data = [list(zip(*(fourier(v,positive,negative,start,stop) for v in row))) for row in coefficients]
        for f,g in zip(*data):
            values.append(formal_resultant(nmod_poly(list(f),P),nmod_poly(list(g),P),d,e))
    coefficients = fourier(nmod_poly(values,P),negative,positive,0,SIZE)
    assert not any(coefficients[cap+1:])
    return nmod_poly(coefficients[:cap+1],P)*pow(SIZE,-1,P)


def residual(value, s, expected):
    x = nmod_poly([0,1],P)
    assert value.degree() == 21377
    denominator = x**2916*(x-1)**162*(x-s)**178*(x*x-s)**162
    h,remainder = divmod(value,denominator)
    assert not remainder and h.degree() == 17797
    assert (int(h[0]),int(h.leading_coefficient())) == expected
    assert h.gcd(x*(x-1)*(x+1)*(x-s)*(x*x-s)*(s*x-1)).degree() == 0
    return h


def factor_witness(packet, common):
    x = nmod_poly([0,1],P)
    assert common == (x**3+121)**4
    polys = plane_polys(packet,11,swapped=True)
    lin = fmpz_mod_poly_ctx(P)
    for factor,e in (x**3+121).factor()[1]:
        assert e == 1
        modulus = lin(list(map(int,factor.coeffs())))
        field = fq_default_ctx(modulus=modulus,var='u')
        ctx = fq_default_poly_ctx(field)
        specialized = []
        for poly in polys:
            dn,dr,_ = poly.degrees()
            rows = [[0]*(int(dr)+1) for _ in range(int(dn)+1)]
            for (i,j,_),c in poly.to_dict().items():
                rows[int(i)][int(j)] = int(c)
            specialized.append(ctx([field(lin(row) % modulus) for row in rows]))
        f,g = specialized
        assert (f.degree(),g.degree(),f.gcd(g).degree()) == (56,88,0)


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    packet = archive(CERT)
    assert hashlib.sha256(json.dumps(packet,separators=(',',':')).encode()).hexdigest() == SHA
    assert (K*K+2*K-1) % P == 0 and 11*5958 % P == 1
    assert pow(ROOT,SIZE,P) == 1 and pow(ROOT,SIZE//2,P) == P-1
    positive,negative = chirp(ROOT),chirp(pow(ROOT,-1,P))
    h,g = (residual(flat(plane_polys(packet,s),positive,negative),s,ends)
           for s,ends in ((11,(13212,40192)),(5958,(15814,63950))))
    factor_witness(packet,h.gcd(g.reverse(degree=17797)))
    print('PASS two formal 32768-point projections, reciprocal common factor (r^3+121)^4, switched anchor excludes every factor')


if __name__ == '__main__':
    main()
