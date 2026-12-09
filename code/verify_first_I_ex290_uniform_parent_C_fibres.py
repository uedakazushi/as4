#!/usr/bin/env python3
"""Uniform finite C fibres of the unrestricted phase equations and the one-sided projection."""
from flint import fmpq_mpoly_ctx, nmod_mat

import verify_first_I_gdim280_unrestricted_parent as source
import verify_first_I_gdim283_generic_uak_empty as generic

RING = fmpq_mpoly_ctx.get(("u","A","k"))
u,A,k = RING.gens()
GATES = [u,A,u-1,u+1,u**2+1,k,k-1,k+1,k**2+2*k-1]
ROWS = [tuple(range(7))+(10,11),tuple(range(7))+(10,12)]
CAPS = (2,2,2,2,2,2,3,3,3,3,1,3,3,3,3)


def normalize(vector):
    if any(vector):
        for g in GATES:
            while all(not q%g for q in vector):
                vector = [q//g for q in vector]
    return vector


def highest(rows):
    out = []
    for i,row in enumerate(rows):
        entries = []
        for j,p in enumerate(row):
            bound = CAPS[i]-int(j in (1,3,6))
            assert all(en+ec<=bound for en,_,_,ec,_ in p.monoms())
            entries.append(RING.from_dict({(eu,ea,ek):v for (en,eu,ea,ec,ek),v in p.to_dict().items()
                                           if en==0 and ec==bound}))
        out.append(normalize(entries))
    return list(zip(*(normalize(list(col)) for col in zip(*out))))


def determinant(matrix,indices):
    data = [list(matrix[j]) for j in indices]
    previous = RING.constant(1)
    for j in range(8):
        pivot = next(i for i in range(j,9) if data[i][j])
        data[pivot],data[j] = data[j],data[pivot]
        for i in range(j+1,9):
            for h in range(j+1,9):
                cross = data[j][j]*data[i][h]-data[i][j]*data[j][h]
                data[i][h],rem = divmod(cross,previous)
                assert not rem
        previous = data[j][j]
    return normalize([data[-1][-1]])[0]


def check_uniform(rows):
    top = highest(rows)
    pair = [determinant(top,ids) for ids in ROWS]
    assert all(sum(CAPS[i] for i in ids)-3 == 16 for ids in ROWS)
    assert [q.degrees() for q in pair] == [(14,0,12),(14,0,12)]
    assert [len(q) for q in pair] == [103,101]
    # All powers of u are even. The univariate resultant is a projected scalar.
    assert all(not m[0]%2 for q in pair for m in q.monoms())
    pair = [RING.from_dict({(m[0]//2,0,m[2]):c for m,c in q.to_dict().items()}) for q in pair]
    result = pair[0].resultant(pair[1],2)
    assert result
    for g in (u,u-1,u+1):
        while not result%g:
            result //= g
    degree = result.degrees()[0]
    assert degree == 135
    reflected = RING.from_dict({(degree-m[0],0,0):c for m,c in result.to_dict().items()})
    assert result.gcd(reflected).is_constant()


def check_one_sided(rows):
    modulus = 65537
    assert 256**2%modulus == modulus-1
    # Only the finite-field rank witness uses the integer 256. The generic field
    # remains Q(i)(u,A). The formal total degrees come from the native rows.
    assert [generic.exact_degree(rows,ix)-6 for ix in generic.ROWS] == [11,11,12]
    sampled = [[p.subs({"k":256}) for p in row] for row in rows]
    generic.check_projective(sampled)
    inv9 = pow(9,-1,modulus)
    n0,c0 = -73*inv9%modulus,29*inv9%modulus
    vals = [[p(n0,3,2,c0,256) for p in row] for row in rows]
    residue = [[int(q.numerator)*pow(int(q.denominator),-1,modulus)%modulus for q in row] for row in vals]
    assert nmod_mat(residue,modulus).rank() == 8


if __name__ == "__main__":
    native = source.source_matrix()
    check_uniform(native)
    check_one_sided(native)
    print("PASS. Uniform finite C fibres of degree at most eleven and one-sided dimension at most two.")
