#!/usr/bin/env python3
"""Positive intrinsic parent and its complete linear phase space on first form I."""
import hashlib
import itertools
import json
import resource
import signal
from functools import reduce
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'
RING = fmpq_mpoly_ctx.get(('x', 'y', 'u', 'A', 'C'))
x, y, u, A, C = RING.gens()
ZERO, ONE = RING.constant(0), RING.constant(1)
ORIGINAL = fmpq_mpoly_ctx.get(('x', 'y', 't'))
PAIRS = tuple(itertools.combinations(range(4), 2))
TWELVE = tuple(itertools.combinations(range(12), 2))
UNITS = (u, u - 1, u + 1)


def cancel_units(row):
    common = reduce(lambda a, b: a.gcd(b), (a for a in row if a), ZERO)
    if not common:
        return row
    divisor = ONE
    for prime in UNITS:
        while not common % prime:
            common = common / prime
            divisor *= prime
    return [a / divisor for a in row]


def kernel():
    assert hashlib.sha256(DATA.read_bytes()).hexdigest() == 'fcb3467c0462d9d5b36b721e06ebe862591d37518926d9f009137577f5b0377a'
    source = json.loads(DATA.read_text())
    def lift(value):
        terms = fmpq_mpoly(value, ORIGINAL).to_dict()
        assert all(d <= 2 for a,b,d in terms)
        return sum((q*x**a*y**b*(1+u*u)**d*u**(2-d) for (a,b,d),q in terms.items()), ZERO)
    matrix = [[lift(value) for value in row] for row in source['global_kernel_numerator']]
    for col, idx in enumerate(source['compact_free_rows']):
        assert matrix[idx] == [int(col==j)*u**2 for j in range(12)]
    return matrix


def frame():
    rows = []
    for i,j in itertools.product(range(4), repeat=2):
        pos = 4*i+j
        symmetric = [u*int(pos in (1,4)), u*int(pos in (3,12)),
                     u*(int(pos in (7,13))-2*int(pos==0)), u*int(pos in (11,14)),
                     u*(2*int(pos==15)-int(pos in (2,8))),
                     2*u*(int(pos in (5,10))+x*int(pos==0)) + y*u*int(pos in (2,8)) +(u*u+1)*int(pos in (6,9))]
        alternating = [2*u*(int((i,j)==(a,b))-int((i,j)==(b,a))) for a,b in PAIRS]
        rows.append(symmetric+alternating)
    return rows


def incidence(matrix, F, parent, ratio, axes):
    nil = (ZERO,u,-ONE,ZERO)
    def left(vector):
        return [sum((p*q*h for (p,q),h in zip(itertools.product(nil,vector),column) if p and q and h),ZERO) for column in zip(*F)]
    def coordinate(i):
        return [ONE*int(i==j) for j in range(4)]
    v1, v2 = (left(coordinate(i)) for i in axes)
    g = cancel_units([a*(-ratio if i<6 else ONE) for i,a in enumerate(left(parent))])
    rows = [[ZERO for j in range(12)] for i in range(12)]
    beta = [ZERO]*12
    imag = [ZERO]*12
    for (i,j),coeff in zip(TWELVE,matrix):
        wedge = v1[i]*v2[j] - v1[j]*v2[i]
        re = wedge*(int(j<6)-int(i>=6))
        im = wedge*int(i<6<=j)
        for l,q in enumerate(coeff):
            rows[i][l] += g[j]*q
            rows[j][l] -= g[i]*q
            beta[l] += re*q
            imag[l] += im*q
    assert imag == [-z for z in beta]
    return [cancel_units(r) for r in rows],cancel_units(beta)


def eliminate(equations, beta, pivots):
    rows = dict(enumerate([r+[ZERO] for r in equations]+[beta+[-ONE]]))
    used=[]
    for label,col in pivots:
        chosen=rows.pop(label)
        pivot=chosen[col]
        assert pivot and cancel_units([pivot])[0].is_constant()
        used.append((col,chosen))
        for i,row in rows.items():
            if row[col]:
                rows[i]=cancel_units([pivot*a-row[col]*b for a,b in zip(row,chosen)])
    assert all(not any(r[:12]) for r in rows.values())
    return {i:r[-1] for i,r in rows.items() if r[-1]},used


PIVOTS = (((12,0),(5,3),(0,2),(6,9),(8,10),(10,11)),
          ((5,0),(0,3),(3,2),(6,5),(8,11),(10,9)),
          ((0,0),(6,4),(2,3),(10,5),(8,8),(1,2)))


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    m,F=kernel(),frame()
    cases=(((A,ZERO,C,ONE),(0,2)),((ONE,ZERO,C,ZERO),(2,3)),((ZERO,ZERO,ONE,ZERO),(0,3)))
    for chart,(parent,axes) in enumerate(cases):
        equations,beta=incidence(m,F,parent,ONE,axes)
        residual,_=eliminate(equations,beta,PIVOTS[chart])
        if chart:
            assert residual=={12:ONE}
            continue
        p = x*u*A + u*u*A*C-1
        q = y*A-u*A*A+C
        assert set(residual)=={1,2,3,4} and (residual[2],residual[3],residual[4])==(p,p+A*q,q)
        assert A*residual[1]==(A*A-u*C)*p-u*q
        h=u*A
        assert h**3-y*h*h+x*h-1 == p-u*h*q
    signal.alarm(0)
    print('PASS all first-form coefficients, both projective boundaries, monic cubic positive parent and seven-dimensional full cyclic phase kernel')


if __name__=='__main__':
    verify()
