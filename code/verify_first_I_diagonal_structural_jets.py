#!/usr/bin/env python3
"""Three exact jets at s=0 of the fifth-row parent minors (014),(123)."""
import gzip
import hashlib
import json
from math import comb, gcd, lcm
from pathlib import Path
import resource
import signal

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / ('certificates/first_I_diagonal_qplus_closed_H_fifth_positive_parent_row_'
                 'five_QQ_primitive_leading_unit_uniform_monic_n_six_all_base_parent_fibres_bounded.json.gz')
SHA256 = '096ba6ba7f859965e0861ce16d9bfa87073fbdc6acad50bf56e42e697cb3185c'
C = fmpq_mpoly_ctx.get(('x', 's', 'r', 'k'))
X, S, R, K = C.gens()
MINPOLY = K*K + 2*K - 1


def bounded(poly):
    for exp, c in poly.to_dict().items():
        x, s, r, k = exp
        assert 2*s+r+4*x <= 100 and r+2*x <= 100 and k <= 100
        assert max(abs(int(c.p)).bit_length(), int(c.q).bit_length()) <= 40000
    return poly


def normalized_face(poly, factors):
    face = bounded(poly.subs({1: 0}))
    r_order = min(m[2] for m in face.to_dict())
    denominator = lcm(*(int(c.q) for c in face.coeffs()))
    content = gcd(*(int(c*denominator) for c in face.coeffs()))
    scale = fmpq(content, denominator)
    divisor = bounded(scale*R**r_order*factors)
    quotient, rem = divmod(face, divisor)
    assert not rem and bounded(divisor*quotient) == face
    return bounded(quotient)


def make_jets(source):
    old = fmpq_mpoly_ctx.get(('n', 's', 'r', 'ell', 'k'))
    p = fmpq_mpoly(source, old)
    terms = {}
    # n = r(1+x)/s. Every original term contains s^n, so this is polynomial.
    for (i, b, c, ell, k), q in p.to_dict().items():
        assert ell == 0 and b >= i
        for h in range(i+1):
            m = h, b-i, c+i, k
            terms[m] = terms.get(m, 0) + q*comb(i, h)
    first = bounded(C.from_dict(terms))
    # x=s(1+b)/r. Multiply by r^d first to use only positive powers.
    terms = {}
    d = int(first.degrees()[0])
    for (i, b, c, k), q in first.to_dict().items():
        assert b+i >= 2
        for h in range(i+1):
            m = h, b+i-2, c+d-i, k
            terms[m] = terms.get(m, 0) + q*comb(i, h)
    second = bounded(C.from_dict(terms))
    # b=s*c. All monomials have s-order at least one after substitution.
    assert all(i+s >= 1 for i, s, r, k in second.to_dict())
    third = bounded(C.from_dict({(i, s+i-1, r, k): q for (i,s,r,k), q in second.to_dict().items()}))
    assert sum(len(v) for v in (p,first,second,third)) < 100000
    return first, second, third


def determinant_order(rows):
    # Minimum cost of a nonzero permutation term of the Sylvester matrix.
    m, n = [len(row)-1 for row in rows]
    costs = {0: 0}
    for row, count in zip(rows, (n,m)):
        for shift in range(count):
            new = {}
            for mask, weight in costs.items():
                for i, value in enumerate(row):
                    bit = 1 << (shift+i)
                    if not mask & bit:
                        key = mask | bit
                        new[key] = min(new.get(key, 1000), weight+value)
            costs = new
    return costs[(1 << (m+n))-1]


def boundary_orders(source, degree, s_roof, r_roof, sign):
    old = fmpq_mpoly_ctx.get(('n', 's', 'r', 'ell', 'k'))
    terms = fmpq_mpoly(source, old).to_dict()
    assert all(terms.get((i,s_roof-s,r_roof-r,l,k)) == sign*q
               for (i,s,r,l,k), q in terms.items())
    # r^d P((x+r^2+r+1)/r,s,r), with x=rn-r^2-r-1.
    translated = C.constant(0)
    for i in range(degree+1):
        group = C.from_dict({(0,s,r+degree-i,k): q
                             for (v,s,r,l,k), q in terms.items() if i == v})
        translated = bounded(translated+bounded(group*(X+R**2+R+1)**i))
    profiles = []
    for b in (0,1,2):
        shifted = bounded(translated.compose(X,S+R**b,R,K,ctx=C))
        profiles.append([min(s for j,s,r,k in shifted.to_dict() if j==i)
                         for i in range(degree+1)])
    return profiles


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    raw = SOURCE.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SHA256
    key = 'fresh_literal_five_QQ_leading_unit_and_whole_uniform_parent_n_monic_relation'
    rows = json.loads(gzip.decompress(raw))[key]['actual_five_parent_scalar_sources']
    jets = [make_jets(rows[i]) for i in (2,3)]
    faces = [[normalized_face(p, h) for p,h in zip(jet,(X**2,X,R-1))] for jet in jets]
    target = [-74*(244828874697776873*K - 101411440360362273),
              48*(5164*K-2139)*(R-1), -2*(3293*K-1364)*R*(R-1)**2]
    for i, expected in enumerate(target):
        left, right = faces[0][i], faces[1][i]
        det = bounded(left.resultant(right, 0))
        quotient, rem = divmod(bounded(det-expected), MINPOLY)
        assert not rem and bounded(quotient*MINPOLY) == det-expected
        assert left.degrees()[0] == right.degrees()[0] == [3,1,1][i]
    # Units used in passing from finite reductions to the next integral jet.
    assert faces[0][0].subs({0:0}) == 74 - 178*K
    assert faces[1][0].to_dict().get((3,0,0,1)) == -621
    assert faces[1][0].to_dict().get((3,0,0,0)) == 257
    assert faces[0][1].subs({0:0}) == (36*K-15)*(R-1)
    assert faces[1][0].subs({0:0}) == 2291*K-949
    assert faces[1][1].subs({0:0}) == (57*K-24)*(R-1)
    for unit in (74-178*K,257-621*K,36*K-15,2291*K-949,57*K-24,244828874697776873*K-101411440360362273,
                 5164*K-2139,3293*K-1364):
        conjugate = unit.compose(X,S,R,-2-K,ctx=C)
        norm = divmod(unit*conjugate,MINPOLY)[1]
        assert norm.is_constant() and norm
    # Degree in s after m=s*n. The index sum in each Sylvester term is 5*6.
    for idx, degree, roof in ((2,6,19),(3,5,16)):
        original = fmpq_mpoly(rows[idx], fmpq_mpoly_ctx.get(('n','s','r','ell','k')))
        assert original.degrees()[0] == degree
        assert all(0 <= s-i <= roof-2*i for i,s,r,ell,k in original.to_dict())
    boundary = [boundary_orders(rows[2],6,19,18,1), boundary_orders(rows[3],5,16,15,-1)]
    orders = [determinant_order(pair) for pair in zip(*boundary)]
    assert orders == [1,5,4]
    assert 131-2*5-sum(orders) == 111
    print('PASS three jets, reciprocal source identities and forbidden boundary orders; at most 111 (s,n) per admissible r,k')


if __name__ == '__main__':
    main()
