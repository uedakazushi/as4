#!/usr/bin/env python3
"""Replay the two rank-seven necessities and the full fixed (n,u,A) slice."""
import gzip
import hashlib
import json
import math
import resource
import signal
import time
from pathlib import Path

from flint import fmpq, fmpq_mat, fmpq_mpoly, fmpq_mpoly_ctx, fmpq_poly, fmpz_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ("certificates/first_I_diagonal_global_nonexceptional_parent_physical_beta_AS_"
          "unit_all15_original_Q_main_P_beta_square_linear_affine_three_phase_qplus_closed_units.json.gz")
SHA = "edad38f6403bb1ab1641cf8cd0cf8ac4263ae47a0303285b4c87bf3210419c9b"
NATIVE = fmpq_mpoly_ctx.get(("n", "u", "A", "C", "k"))
COVER = fmpq_mpoly_ctx.get(("t", "u", "A", "k"))
PLANE = fmpz_mpoly_ctx.get(("C", "k"))
C, k = PLANE.gens()
INDICES9 = [tuple(range(9)), (0,1,3,4,6,9,12,13,14), (0,1,2,3,4,5,7,8,11)]
INDICES8 = [(0,1,4,6,9,12,13,14), (0,2,3,4,5,6,7,8), (0,1,3,6,7,9,10,12),
            (0,3,5,6,8,10,11,14), (0,2,3,5,9,10,11,12)]
COLUMNS = [(0,0,0,2),(0,0,1,1),(0,1,0,1),(0,1,1,0),(0,2,0,0),
           (1,0,0,1),(1,0,1,0),(1,1,0,0),(2,0,0,0)]


def bounded(p):
    assert len(p) <= 100_000 and max(p.degrees()) <= 100
    for value in p.coeffs():
        assert max(abs(value.numerator).bit_length(), value.denominator.bit_length()) <= 40_000
    return p


def source_matrix():
    path = ROOT / SOURCE
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    with gzip.open(path) as f:
        section = json.load(f)["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
    assert list(map(tuple, section["actual_all_phase2_monomials"])) == COLUMNS
    rows = []
    for i, record in enumerate(section["all15_literal_original_Q_in_physical_unit_phase"]):
        assert i == record["owner"]
        data = {tuple(m): bounded(fmpq_mpoly(s, NATIVE)) for m,s in record["actual_x0_x1_x2_b_quadric"]}
        rows.append([data.get(m, NATIVE.constant(0)) for m in COLUMNS])
    assert len(rows) == 15
    return rows


def cover_value(p, n_degree, c_degree):
    """t^(n_degree+c_degree)u^c_degree times the original J-cover coefficient."""
    t, u, a, _ = COVER.gens()
    terms = {}
    for (i,j,h,l,m), coefficient in p.to_dict().items():
        terms.setdefault((i,l), {})[(0,j,h,m)] = coefficient
    value = COVER.constant(0)
    for (i,l), block in terms.items():
        multiplier = (t*t+t+1)**i * (-a*u*t*t-1)**l * t**(n_degree+c_degree-i-l) * u**(c_degree-l)
        value += bounded(COVER.from_dict(block) * multiplier)
    return bounded(value)


def check_ghosts(rows):
    n,u,a,c,_ = NATIVE.gens()
    s = u*u
    ell = u*(a+c)+1
    den = 2*(s+1)
    l_phase = [den, (1-s)*den, -n*(s+1)-2*s]
    t,u,_,_ = COVER.gens()
    s = u*u
    j_phase = [2*t*(t*s+1), 2*t*t*(1-s*s), -2*t**3*s-3*t*t*s-t-2]
    for row in rows:
        c_degree = max(p.degrees()[3] for p in row)
        n_degree = max(p.degrees()[0] for p in row)
        l_value = NATIVE.constant(0)
        j_value = COVER.constant(0)
        for (a,b,d,e),p in zip(COLUMNS,row):
            if not e and p:
                l_value += bounded(p * l_phase[0]**a * l_phase[1]**b * l_phase[2]**d)
                j_value += bounded(cover_value(p,n_degree,c_degree) * j_phase[0]**a * j_phase[1]**b * j_phase[2]**d)
        assert not bounded(l_value) % ell and not bounded(j_value)
    for n,c in [(2,fmpq(-7,3)), (fmpq(7,2),fmpq(-25,6))]:
        m = fmpq_mat([[p(n,3,2,c,3) for p in row] for row in rows])
        assert m.rank() == 8
        assert fmpq_mat([[m[i,j] for j in range(8)] for i in range(8)]).det()


def slice_matrix(rows):
    matrix = []
    for row in rows:
        spec = [p.subs({"n":2,"u":3,"A":2}) for p in row]
        den = math.lcm(*(int(v.denominator) for p in spec for v in p.coeffs()))
        base = [PLANE.from_dict({m[3:]:int((v*den).numerator) for m,v in p.to_dict().items()}) for p in spec]
        content = math.gcd(*(abs(int(v)) for p in base for v in p.coeffs()))
        matrix.append([p//content for p in base])
    for j,col in enumerate(zip(*matrix)):
        g=PLANE.constant(0)
        for p in col:
            g=g.gcd(p)
        assert all(h in [k-1,k+1] for h,e in g.factor()[1])
        for row in matrix:
            row[j]=row[j]//g
    return matrix


def minor(matrix, indices, ncols):
    """Bareiss with exact zero-remainder checks and rational-unit normalization."""
    m = [matrix[i][:ncols] for i in indices]
    previous = PLANE.constant(1)
    sign = 1
    for j in range(ncols-1):
        pivot = next((i for i in range(j,ncols) if m[i][j]), None)
        assert pivot is not None
        if pivot != j:
            m[pivot],m[j]=m[j],m[pivot]
            sign=-sign
        for i in range(j+1,ncols):
            for h in range(j+1,ncols):
                cross = bounded(bounded(m[i][h]*m[j][j])-bounded(m[i][j]*m[j][h]))
                quotient,rem = divmod(cross,previous)
                assert not rem
                m[i][h]=bounded(quotient)
        previous=m[j][j]
    p=sign*m[-1][-1]
    return p//math.gcd(*(abs(int(v)) for v in p.coeffs()))


def residue_rank(matrix, g):
    """Rank over Q[C]/g at k=0. Both chosen g are irreducible."""
    m=[]
    for row in matrix:
        r=[]
        for p in row:
            coeffs=p.subs({"k":0}).to_dict()
            degree=max((i for i,_ in coeffs),default=-1)
            r.append(fmpq_poly([int(coeffs.get((i,0),0)) for i in range(degree+1)])%g)
        m.append(r)
    rank=0
    for j in range(len(m[0])):
        pivot=next((i for i in range(rank,len(m)) if m[i][j]),None)
        if pivot is None:
            continue
        m[pivot],m[rank]=m[rank],m[pivot]
        for i in range(rank+1,len(m)):
            q=m[i][j]
            m[i]=[(m[rank][j]*a-q*b)%g for a,b in zip(m[i],m[rank])]
        rank+=1
    return rank


def check_slice(matrix):
    ell=3*C+7
    jac=9*C*C+21*C+31
    factors=[ell,jac,k-1,k+1]
    forms=[]
    for indices in INDICES9:
        d=minor(matrix,indices,9)
        for p in factors:
            while not d%p:
                d=d//p
        forms.append(d)
    scalar=[forms[0].resultant(p,"C") for p in forms[1:]]
    assert [p.degrees() for p in scalar]==[(0,289),(0,274)]
    assert all(len(p)<=300 and max(abs(v).bit_length() for v in p.coeffs())<40_000 for p in scalar)
    assert scalar[0].gcd(scalar[1]).factor()[1]==[(k+1,5)]
    minors=[minor(matrix,idx,8) for idx in INDICES8]
    for g,degree in [(ell,1),(jac,2)]:
        d=PLANE.constant(0)
        for p in minors:
            d=d.gcd(g.resultant(p,"C"))
        assert {str(h):m for h,m in d.factor()[1]}=={str(k):degree,str(k+1):5*degree,str(k-1):6*degree}
        residue=fmpq_poly([int(g.to_dict().get((i,0),0)) for i in range(degree+1)])
        assert len(residue.factor()[1])==1
        assert residue_rank(matrix,residue)==7 and residue_rank([row[1:] for row in matrix],residue)==6


def main():
    start=time.monotonic()
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    rows=source_matrix()
    check_ghosts(rows)
    signal.alarm(120)
    check_slice(slice_matrix(rows))
    signal.alarm(0)
    assert time.monotonic()-start<600
    print("PASS. Both full parent rank drops and the empty all-(C,k) slice (n,u,A)=(2,3,2).")


if __name__ == "__main__":
    main()
