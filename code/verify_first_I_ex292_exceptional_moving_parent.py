#!/usr/bin/env python3
"""The special moving boundary is at most a curve and excludes both one-sided ratios."""
from functools import lru_cache

from flint import fmpq_mpoly_ctx

from verify_first_I_unrestricted_beta_phase_infinity import matrix as original_matrix

RING = fmpq_mpoly_ctx.get(("s","r","k"))
s,r,k = RING.gens()
ONE,ZERO = RING.constant(1),RING.constant(0)
GAUSSIAN = k**2+1
GATES = (s,s-1,s+1,s**2-s+1,s**2+1,r,r-1,r+1,s+r,s-r,k,k-1,k+1,k**2+2*k-1)
MONOMIALS = ((0,0,0,2),(0,0,1,1),(0,1,0,1),(0,1,1,0),(0,2,0,0),
             (1,0,0,1),(1,0,1,0),(1,1,0,0),(2,0,0,0))
INDICES = (tuple(range(6))+(7,10),tuple(range(6))+(8,10))


def strip(q,gates=GATES):
    for g in gates:
        while q and not q%g:
            q //= g
    return q


def normalize(row):
    g = ZERO
    for q in row:
        g = g.gcd(q)
        if g and g.is_constant():
            break
    if not g:
        return row
    g = g//strip(g)
    c = next(q.leading_coefficient() for q in row if q)/g.leading_coefficient()
    return [q//g/c for q in row]


def specialize(q,en):
    return sum((v*(s-s**2-1)**a*(r+s**2)**b*s**(j+en-a-b)*r**h*k**e
                for (a,j,h,b,e),v in q.to_dict().items()),ZERO)


def source():
    out = []
    for row in original_matrix():
        en = max(a+b for q in row for a,_,_,b,_ in q.monoms())
        after = {}
        for q,m in zip(row,MONOMIALS):
            val = specialize(q,en)
            after[m] = after.get(m,ZERO)+(1-s**2)*val
            if m[2]:
                a,b,c,d = m
                key = (a,b+1,0,d)
                after[key] = after.get(key,ZERO)+(1-s-s**2)*val
        assert not after[(0,2,0,0)]
        out.append([after[m] for m in MONOMIALS if m!=(0,2,0,0)])
    return out


def conjugate(poly):
    return RING.from_dict({m:(-1)**m[2]*c for m,c in poly.to_dict().items()})


def determinant(matrix,gaussian=False):
    data = [list(row) for row in matrix]
    prev = ONE
    sign = 1
    for j in range(7):
        p = next((i for i in range(j,8) if data[i][j]),None)
        if p is None:
            return ZERO
        if p!=j:
            data[p],data[j] = data[j],data[p]
            sign = -sign
        adj = conjugate(prev) if gaussian else ONE
        den = (adj*prev)%GAUSSIAN if gaussian else prev
        for i in range(j+1,8):
            for h in range(j+1,8):
                v = data[j][j]*data[i][h]-data[i][j]*data[j][h]
                if gaussian:
                    v = ((v%GAUSSIAN)*adj)%GAUSSIAN
                data[i][h],rem = divmod(v,den)
                assert not rem
        prev = data[j][j]
    return sign*data[-1][-1]


def normalized_matrix(mat):
    rows = [normalize(row) for row in mat]
    return list(zip(*(normalize(list(col)) for col in zip(*rows))))


def interpolate_minor(rows,indices):
    mat = normalized_matrix([rows[i] for i in indices])

    @lru_cache(None)
    def bound(mask):
        if not mask:
            return 0
        i = mask.bit_count()-1
        return max(q.degrees()[2]+bound(mask^(1<<j)) for j,q in enumerate(mat[i]) if mask>>j&1 and q)

    degree = bound(255)
    assert degree == 30
    values = [determinant([[q.subs({2:k0}) for q in row] for row in mat]) for k0 in range(3,degree+4)]
    common = values[0]//strip(values[0],[q for q in GATES if not q.degrees()[2]])
    for v in values[1:]:
        common = common.gcd(v)
    values = [v//common for v in values]
    output,basis = ZERO,ONE
    for i in range(degree+1):
        output += basis*values[0]
        if i<degree:
            basis = basis*(k-3-i)/(i+1)
        values = [b-a for a,b in zip(values,values[1:])]
    output = strip(output)
    return output/output.leading_coefficient()


def check():
    rows = source()
    forms = [interpolate_minor(rows,ids) for ids in INDICES]
    assert all(q.degrees()==(14,13,12) and len(q)==1804 for q in forms)
    assert forms[0].gcd(forms[1]).is_constant()
    # Reduce the exact three-variable necessities in the Gaussian coefficient ring.
    gates = [q for q in GATES if not q.degrees()[2]]
    special = []
    for q in forms:
        q %= GAUSSIAN
        a = q.subs({2:0})
        b = (q-a)//k
        g = a.gcd(b)
        q //= g//strip(g,gates)
        assert q.degrees()==(14,13,1)
        special.append(q)
    result = special[0].resultant(special[1],1)%GAUSSIAN
    assert result and not result.degrees()[1]
    norm = strip((result*conjugate(result))%GAUSSIAN,gates)
    degree = norm.degrees()[0]
    assert degree == 362
    reflected = RING.from_dict({(degree-m[0],0,0):v for m,v in norm.to_dict().items()})
    assert norm.gcd(reflected).is_constant()
    print("PASS. The special moving boundary has dimension at most one and has no one-sided ratios.")


if __name__ == "__main__":
    check()
