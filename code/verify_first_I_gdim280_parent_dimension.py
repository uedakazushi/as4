#!/usr/bin/env python3
"""The unrestricted five-parameter projection has codimension at least two."""
import itertools
import math
import resource
import signal
import time
from functools import lru_cache

from flint import fmpz_mpoly_ctx

import verify_first_I_gdim280_unrestricted_parent as source

BASE = fmpz_mpoly_ctx.get(("n", "u", "A"))
ZERO = BASE.constant(0)
ONE = BASE.constant(1)


def primitive(row):
    content = row[0].context().constant(0)
    for value in row:
        content = content.gcd(value)
    return ([value//content for value in row], content) if content else (row,content)


def integral_factor(p):
    p=p//p.content()
    return p if p.leading_coefficient()>0 else -p


def checked(p):
    assert max(p.degrees())<=100 and len(p)<=100_000
    assert all(abs(v).bit_length()<=40_000 for v in p.coeffs())
    return p


def three_variable_matrix(rows, c_value):
    matrix = []
    for row in rows:
        spec=[p.subs({"C":c_value,"k":3}) for p in row]
        denominator=math.lcm(*(int(q.denominator) for p in spec for q in p.coeffs()))
        data=[BASE.from_dict({m[:3]:int((q*denominator).numerator) for m,q in p.to_dict().items()}) for p in spec]
        content=math.gcd(*(abs(int(q)) for p in data for q in p.coeffs()))
        matrix.append([checked(p//content) for p in data])
    _,u,a=BASE.gens()
    known=[u,u-1,u+1,u*u+1,a]
    for j,col in enumerate(zip(*matrix)):
        col,content=primitive(list(col))
        assert all(p in known for p,e in content.factor()[1])
        for i,value in enumerate(col):
            matrix[i][j]=value
    return matrix


def three_variable_witness(rows,c_value):
    """Primitive exact determinant. Cancel all row scales before multiplying."""
    m=three_variable_matrix(rows,c_value)[:9]
    numerators=[]
    denominators=[]
    for j in range(8):
        pivot=min((i for i in range(j,9) if m[i][j]),key=lambda i:len(m[i][j]))
        m[j],m[pivot]=m[pivot],m[j]
        p=m[j][j]
        numerators.append(integral_factor(p))
        for i in range(j+1,9):
            q=m[i][j]
            if not q:
                continue
            common=p.gcd(q)
            left,right=p//common,q//common
            tail=[checked(checked(left*x)-checked(right*y)) for x,y in zip(m[i][j+1:],m[j][j+1:])]
            updated,content=primitive(tail)
            assert content
            m[i]=[ZERO]*(j+1)+updated
            denominators.append(integral_factor(left))
            numerators.append(integral_factor(content))
    numerators.append(integral_factor(m[-1][-1]))
    for divisor in denominators:
        for j,num in enumerate(numerators):
            if divisor.is_constant():
                break
            common=divisor.gcd(num)
            if not common.is_constant():
                divisor=divisor//common
                numerators[j]=num//common
        assert divisor.is_constant()
    p=ONE
    for num in numerators:
        p=checked(p*num)
    return p


def multiplication_bounds(row):
    """Maximal C-degree across determinant permutations, before any specialization."""
    @lru_cache(None)
    def best(mask):
        if not mask:
            return 0
        i=mask.bit_count()-1
        return max(row[i][j].degrees()[3]+best(mask^(1<<j)) for j in range(9) if mask>>j&1 and row[i][j])
    return best(511)


def check_c_projection(rows):
    assert multiplication_bounds(rows[:9])==16
    plane=source.slice_matrix(rows)
    plane=[[p.subs({"k":3}) for p in row] for row in plane]
    d,e=[source.minor(plane,ix,9) for ix in source.INDICES9[:2]]
    C=source.C
    assert d.degrees()==(16,0)
    g=d.gcd(e)
    assert g==((3*C+7)*(9*C*C+21*C+31))**2


def jet_source(rows, branch):
    ring=source.COVER
    t,u,A,_=ring.gens()
    s=u*u
    one=ring.constant(1)
    zero=ring.constant(0)
    if branch=="L":
        phase=[2*(s+1),2*(1-s)*(s+1),-t*(s+1)-2*s,zero]
    else:
        phase=[2*t*(t*s+1),2*t*t*(1-s*s),-2*t**3*s-3*t*t*s-t-2,zero]

    def value(p,n_deg,c_deg):
        if branch=="J":
            return source.cover_value(p,n_deg,c_deg)
        blocks={}
        for (i,j,h,l,m),coeff in p.to_dict().items():
            blocks.setdefault(l,{})[(i,j,h,m)]=coeff
        return sum((ring.from_dict(c)*(-A*u-1)**l*u**(c_deg-l) for l,c in blocks.items()),zero)

    def monomial(degrees):
        return math.prod((v**d for v,d in zip(phase,degrees)),start=one)

    matrix=[]
    for row in rows:
        n_deg=max(p.degrees()[0] for p in row)
        c_deg=max(p.degrees()[3] for p in row)
        linear=[zero]*4
        for mon,p in zip(source.COLUMNS,row):
            if not p:
                continue
            q=value(p,n_deg,c_deg)
            for j in (1,2,3):
                if mon[j]:
                    small=list(mon)
                    small[j]-=1
                    linear[j-1]+=source.bounded(mon[j]*q*monomial(small))
            linear[3]+=source.bounded(value(p.derivative(3),n_deg,c_deg)*monomial(mon))
        normalized,content=primitive(linear)
        assert content and all(a*b==c for a,b,c in zip(normalized,[content]*4,linear))
        matrix.append(normalized)
    return matrix


def verify_jets(rows,branch):
    matrix=jet_source(rows,branch)
    row_ids=(0,1,10)
    kernel=[]
    for omit in range(4):
        cols=[j for j in range(4) if j!=omit]
        d=source.COVER.constant(0)
        for order in itertools.permutations(range(3)):
            parity=sum(order[i]>order[j] for i in range(3) for j in range(i+1,3))
            val=source.COVER.constant((-1)**(omit+parity))
            for row,j in zip(row_ids,order):
                val=source.bounded(val*matrix[row][cols[j]])
            d+=val
        kernel.append(d)
    kernel,content=primitive(kernel)
    assert kernel[-1] and content
    for row in matrix:
        assert not sum((source.bounded(v*w) for v,w in zip(kernel,row)),source.COVER.constant(0))


def main():
    started=time.monotonic()
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    def stage():
        remaining=600-(time.monotonic()-started)
        assert remaining>0
        signal.alarm(min(120,math.ceil(remaining)))
    stage()
    rows=source.source_matrix()
    source.check_ghosts(rows)
    for branch in ("L","J"):
        stage()
        verify_jets(rows,branch)
    stage()
    check_c_projection(rows)
    stage()
    d=three_variable_witness(rows,0)
    assert d.degrees()==(13,67,32) and len(d)==7991
    stage()
    e=three_variable_witness(rows,7)
    assert e.degrees()==(13,71,32) and len(e)==17976
    _,u,a=BASE.gens()
    assert d.gcd(e)==u*a**6*(u*u-1)**20
    signal.alarm(0)
    assert time.monotonic()-started<600
    print("PASS. Both first-order lifts, degree-16 C witness, and coprime localized three-parent determinants.")


if __name__=="__main__":
    main()
