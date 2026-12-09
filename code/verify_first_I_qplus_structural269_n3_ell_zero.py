#!/usr/bin/env python3
"""Check the (n,ell)=(3,0) boundary of the true monic parent cover off s=r."""
import hashlib
import math

from flint import fmpq, fmpz_mpoly_ctx, fmpz_poly, nmod_mat

from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_structural269_joint_length import BASE, OLD_SHA


CTX = fmpz_mpoly_ctx.get(('s', 'r', 'ell'))
S, R, ELL = CTX.gens()
BC = fmpz_mpoly_ctx.get(('s', 'r'))
BS, BR = BC.gens()
ZERO = CTX.constant(0)
ONE = CTX.constant(1)
ROW_SETS = ((0,1,2,3,4,5,10,7,8), (0,1,2,3,4,5,10,7,9), (0,2,4,6,7,8,11,12,13))
PRIME, KAPPA = 65537, 4079


def physical_rows():
    assert hashlib.sha256((ROOT / BASE).read_bytes()).hexdigest() == OLD_SHA
    data = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    rows = []
    for row in data['actual_original_physical_closed_Q']:
        den = math.lcm(*(int(fmpq(c).q) for q in row for _, c in q['real']))
        entries, content = [], 0
        for q in row:
            assert q['den'] == [[[0,0,0,0,0],'1']] and not q['imag']
            pair = [{}, {}]
            for (i, a, b, d, k), coef in q['real']:
                h = pair[k]
                h[a,b,d] = h.get((a,b,d), 0) + int(fmpq(coef)*den)*3**i
            entries.append(pair)
            for h in pair:
                content = math.gcd(content, *h.values())
        assert content
        rows.append([tuple(CTX.from_dict({m: c//content for m, c in h.items()}) for h in pair)
                     for pair in entries])
    return rows


def strip_lines(matrix):
    cleaned = []
    for row in matrix:
        g = ZERO
        for a, b in row:
            g = g.gcd(a).gcd(b)
            if g == ONE:
                break
        assert g
        for u in (S,S-1,S+1,R,R-1):
            while not g % u:
                g = g // u
                row = [(a//u,b//u) for a,b in row]
        cleaned.append(row)
    return cleaned


def sixth_coefficient(matrix):
    # Build the determinant in Z[k,s,r,ell]/(ell^7,k^2+2k-1).
    cut = ELL**7
    values = {0: (ONE,ZERO)}
    for row in matrix:
        nxt = {}
        for mask,(a,b) in values.items():
            for j,(c,d) in enumerate(row):
                if mask & (1 << j) or not (c or d):
                    continue
                target = mask | (1 << j)
                bd = b*d
                f, g = (a*c+bd) % cut, (a*d+b*c-2*bd) % cut
                u, v = nxt.get(target, (ZERO,ZERO))
                sign = -1 if (mask >> j).bit_count() % 2 else 1
                nxt[target] = u+sign*f, v+sign*g
        values = nxt
    pair = values[511]
    assert all(h and all(j == 6 for _,_,j in h.to_dict()) for h in pair)
    a,b = (BC.from_dict({(i,j): c for (i,j,_),c in h.to_dict().items()}) for h in pair)
    for u in (BS,BS-1,BS+1,BR,BR-1,BS-BR):
        while not a % u and not b % u:
            a,b = a//u,b//u
    content = a.content().gcd(b.content())
    return a//content,b//content


def coefficient_lists(pair):
    ans = []
    for h in pair:
        ds, dr = map(int, h.degrees())
        d = h.to_dict()
        ans.append([fmpz_poly([d.get((i,j),0) for i in range(ds+1)]) for j in range(dr+1)])
    return ans


def samples(polys):
    # 323 is the bound 11*13+15*12 for the two s-resultant degrees.
    tables = [[],[]]
    factorial = math.factorial(26)
    weights = []
    for z in range(27):
        a, b = 1, 0
        for h in range(27):
            if h != z:
                a,b = -h*a+b, a-(h+2)*b
        c = (-1)**(26-z)*math.comb(26,z)
        weights.append((a*c,b*c))
    inputs = [coefficient_lists(pair) for pair in polys]
    for sv in range(2,326):
        values = [[[f(sv) for f in side] for side in pair] for pair in inputs]
        res = [[0,0],[0,0]]
        for z,(wa,wb) in enumerate(weights):
            fs = [fmpz_poly([x+z*y for x,y in zip(a,b)]) for a,b in values]
            assert [v.degree() for v in fs] == [11,11,15]
            for i,h in enumerate(fs[1:]):
                d = fs[0].resultant(h)
                res[i][0] += wa*d
                res[i][1] += wb*d
        for tab,(a,b) in zip(tables,res):
            assert a % factorial == b % factorial == 0
            tab.append((a//factorial, b//factorial))
    return tables


def coefficient_jets(data):
    # Forward differences identify degree and recover only the first 39/101 Taylor coefficients.
    a,b = (list(q) for q in zip(*data))
    x = fmpz_poly([0,1])
    factor0 = factor1 = fmpz_poly([1])
    vals = [fmpz_poly([]) for _ in range(4)]
    degree, fac = 0, 1
    for j in range(len(data)):
        assert a[0] % fac == b[0] % fac == 0
        u,v = a[0]//fac, b[0]//fac
        if u or v:
            degree = j
        for i, (q, c) in enumerate(((factor0,u),(factor0,v),(factor1,u),(factor1,v))):
            vals[i] += q*c
        a = [y-x for x,y in zip(a,a[1:])]
        b = [y-x for x,y in zip(b,b[1:])]
        factor0 = factor0.truncate(38)*x - (2+j)*factor0
        factor1 = factor1.truncate(100)*x - (1+j)*factor1
        fac *= j+1
    assert not any(vals)
    return degree


def reduced_values(data):
    return [((int(a)+KAPPA*int(b))*pow(pow(x,39,PRIME)*pow(x-1,101,PRIME),-1,PRIME)) % PRIME
            for x,(a,b) in enumerate(data,2)]


def main():
    rows = physical_rows()
    result = []
    for ids, expected in zip(ROW_SETS, ((12,11),(12,11),(13,15))):
        sub = strip_lines([rows[i] for i in ids])
        sub = list(zip(*strip_lines(list(zip(*sub)))))
        pair = sixth_coefficient(sub)
        assert all(tuple(h.degrees()) == expected for h in pair)
        result.append(pair)
    residuals = []
    for values, target in zip(samples(result), (211,267)):
        assert coefficient_jets(values) == target
        residuals.append(reduced_values(values))
    matrix = []
    for x in range(2,200):
        powers = [pow(x,i,PRIME) for i in range(127)]
        a,b = (values[x-2] for values in residuals)
        matrix.append([a*q % PRIME for q in powers] + [b*q % PRIME for q in powers[:71]])
    det = int(nmod_mat(matrix,PRIME).det())
    vandermonde = math.prod(math.factorial(i) % PRIME for i in range(198)) % PRIME
    assert -det * pow(vandermonde,-1,PRIME) % PRIME == 16060
    print('PASS genuine ell^6 coefficients at n=3, exact orders 39 and 101, residual resultant 16060 mod 65537')


if __name__ == '__main__':
    main()
