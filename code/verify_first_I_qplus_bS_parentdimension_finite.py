#!/usr/bin/env python3
"""Exact bounded interpolation of two plane conditions on the b=s+1 branch."""
import gzip
import hashlib
import json
import math
import resource
import signal

from flint import fmpq_poly, fmpz_mat, nmod_poly

import verify_first_I_diagonal_b_equals_S_two_parent_boundaries as base

P = 65537
K = 4079
DEN = math.factorial(10)
COLUMNS = (2, *range(3,12))
WITNESS = "first_I_qplus_bS_parentdimension_finite.json.gz"


def native_sources():
    raw = (base.ROOT/"certificates"/base.SOURCE).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == "a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c"
    data = json.loads(gzip.decompress(raw))["fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference"]
    assert data["all_general_actual_J_difference_coefficients_and_closed_b_n_necessity_exact"]
    return base.quadratics(data["actual_h_one_all15_original_quadratics"])


def coefficient_rows(polys):
    rows = []
    triples = []
    for poly in polys:
        degree = int(poly.degrees()[2])
        if degree > 3:
            continue
        terms = poly.to_dict()
        assert all(not m[5] and m[4] <= 2 and m[3] <= 1
                   and int(c.denominator) == 1 for m,c in terms.items())
        triples.append([base.coefficient(base.coefficient(poly,2,0),4,j) for j in range(3)])
        for shift in range(4-degree):
            rows.append([{(s,r,k):int(c) for (s,r,l,k,j,_),c in terms.items()
                          if 3*(l+shift)+j == col} for col in COLUMNS])
    ref = triples[0]
    assert ref[2] != 0
    for row in triples:
        for j in (0,1):
            assert not base.reduced(ref[2]*row[j]-row[2]*ref[j])
    assert len(rows) == 11
    return rows


def upper_degree(rows, variable):
    # Maximum over the injection from 10 polynomial columns to 11 rows.
    previous = {0:0}
    for row in rows:
        current = previous.copy()
        for j, entry in enumerate(row):
            if entry:
                degree = max(m[variable] for m in entry)
                for mask, value in previous.items():
                    bit = 1 << j
                    if not mask & bit:
                        key = mask | bit
                        current[key] = max(current.get(key,-1),value+degree)
        previous = current
    return previous[(1<<10)-1]


def projection_weights():
    # The determinant has raw k-degree at most ten. Evaluate at eleven
    # integers and reduce their Lagrange basis by k^2+2k-1 exactly.
    result = []
    for i in range(11):
        p = fmpq_poly([DEN])
        for j in range(11):
            if i != j:
                p = p*fmpq_poly([-j,1])/(i-j)
        p %= fmpq_poly([-1,2,1])
        assert all(c.denominator == 1 for c in p)
        result.append((int(p[0]),int(p[1])))
    return result


def verify_grid(rows, quotient):
    weight = projection_weights()
    row_terms = [[[(i,j,h,c) for (i,j,h),c in entry.items()] for entry in row] for row in rows]
    for s in range(2,51):
        partial = []
        for q in quotient:
            col = [[0]*21 for _ in range(2)]
            for i,j,h,c in q:
                col[h][j] += s**i*c
            partial.append(col)
        terms = [[[] for _ in row] for row in row_terms]
        for i,row in enumerate(row_terms):
            for j,entry in enumerate(row):
                d = {}
                for u,v,k,c in entry:
                    d[v,k] = d.get((v,k),0)+s**u*c
                terms[i][j] = [(v,k,c) for (v,k),c in d.items()]
        for r in range(51,112):
            powers = [r**i for i in range(21)]
            gate = s*r**28*(s-r)**4*(s-r**2)**4*(s-1)**8*(s+1)**9
            expected = [[DEN*gate*sum(c*b for c,b in zip(col,powers)) for col in q] for q in partial]
            values = [[0,0],[0,0]]
            pair = []
            for row in terms:
                rr = []
                for entry in row:
                    coeff = [0,0]
                    for b,k,c in entry:
                        coeff[k] += powers[b]*c
                    rr.append(coeff)
                pair.append(rr)
            for k,(a,b) in enumerate(weight):
                mat = fmpz_mat([[c+d*k for c,d in row]+[1] for row in pair])
                first = int(mat.det())
                for j in range(11):
                    mat[j,10] = j+1
                second = int(mat.det())
                for i,val in enumerate((first,second)):
                    values[i][0] += val*a
                    values[i][1] += val*b
            assert values == expected


def slice_univariate(terms, which, fixed):
    exp = 1-which
    vector = [0]*21
    for i,j,h,c in terms:
        pair = (i,j)
        vector[pair[which]] += c * K**h * fixed**pair[exp]
    return nmod_poly([x%P for x in vector],P)


def residual_fibres(polys):
    def highest(row):
        deg = int(row.degrees()[2])
        return [base.coefficient(base.coefficient(row,2,deg),4,i) for i in range(3)]
    aa,bb,cc,dd = [highest(row) for row in polys[:4]]
    quartics = []
    for c,unit in ((cc,base.r**9*base.s**2*(base.s-1)*(base.s+1)**3),
                   (dd,base.r**10*base.s**2*(base.s+1)**4)):
        determinant = base.reduced(sum(aa[i]*base.reduced(bb[(i+1)%3]*c[(i+2)%3]-bb[(i+2)%3]*c[(i+1)%3])
                                       for i in range(3)))
        quotient = base.exact(determinant,unit)
        vals = [0]*5
        for (s,r,l,k,j,y),n in quotient.to_dict().items():
            assert not (r or l or j or y) and s<=4 and int(n.denominator)==1
            vals[s] += int(n)*K**k
        quartics.append(nmod_poly([x%P for x in vals],P))
    assert [q.degree() for q in quartics] == [4,4]
    return int(quartics[0].resultant(quartics[1]))


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    polys = native_sources()
    rows = coefficient_rows(polys)
    assert [upper_degree(rows,j) for j in (0,1,2)] == [48,60,10]
    witness = (base.ROOT/"certificates"/WITNESS).read_bytes()
    assert hashlib.sha256(witness).hexdigest() == "14da3353fd0f2d6b91a7c30ca3f9543121deff9c20d22f7af8a8c61d2ff2ed12"
    quotients = json.loads(gzip.decompress(witness))
    for f in quotients:
        assert len(f)==642 and max(t[0] for t in f)==18 and max(t[1] for t in f)==20
        assert all(0<=s<=18 and 0<=r<=20 and 0<=k<=1 for s,r,k,c in f)
    verify_grid(rows,quotients)
    results = []
    for which,fixed,d in ((0,3,18),(1,2,20)):
        f,g = [slice_univariate(v,which,fixed) for v in quotients]
        assert f.degree() == g.degree() == d
        results.append(int(f.resultant(g)))
    results.append(residual_fibres(polys))
    assert all(results)
    print(f"PASS finite b=s+1 parent and phase, grid 49 x 61, resultant residues {results}")


if __name__ == "__main__":
    verify()
