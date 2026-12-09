#!/usr/bin/env python3
"""The entire M=0, b!=s+1 chart is empty on the original general qplus AS domain."""
from functools import lru_cache
import gzip
import hashlib
import json
from math import gcd, lcm
from pathlib import Path
import resource
import signal

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'certificates/first_I_diagonal_qplus_h_one_closed_H_b_equals_s_plus_one_all_AS_empty_actual_J_original_n_graph_twelve_QQ_unit_global_closed_H_phase_unit.json.gz'
SOURCE_SHA = 'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c'
GOLD = ROOT/'certificates/first_I_qplus_mzero_open_phase.json.gz'
C = fmpq_mpoly_ctx.get(('s','r','l','k','X','Y'))
s,r,l,k,B,Y = C.gens()
f = k*k+2*k-1
S = s+1
R = r*r+r+1
q = (r-1)**2*(r+1)
BASE_UNITS = [s,s-1,s+1,r,r-1,r+1,r*r+1,R]
MONOMIALS = [(0,2),(0,3),(1,0),(1,1),(1,2),(2,0)]
ROW_IDS = [1,2,3,4,5,7,8,9,10]  # reference row 0


def bound(p):
    terms=p.to_dict()
    assert len(terms)<100000
    for (ds,dr,dl,dk,db,dy),v in terms.items():
        assert 2*ds+dr+dl<=100 and max(ds,dr,dl,dk,db,dy)<=100
        assert max(abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())<=40000
    return p


def red(p):
    quotient, ans=divmod(bound(p),f)
    assert bound(quotient*f)+ans==p
    return bound(ans)


def exact_div(p,g):
    quotient,rem=divmod(p,g)
    assert not rem and bound(quotient*g)==p
    return bound(quotient)


def strip(p,units):
    assert p
    for g in units:
        while not p%g:
            p=exact_div(p,g)
    return p


def normalize(p,units):
    p=strip(red(p),units)
    den=lcm(*(int(c.denominator) for c in p.coeffs()))
    p=bound(p*den)
    return exact_div(p,C.constant(gcd(*(int(c) for c in p.coeffs()))))


def n_graph(terms):
    degree=max(m[0] for m,c in terms)
    out=C.constant(0)
    for i in range(degree+1):
        coeff=C.from_dict({(m[1],m[2]+degree-i,m[3],m[4],0,0):fmpq(c)
                           for m,c in terms if m[0]==i})
        out+=bound(coeff*R**i)
    return bound(out),r**degree


def coeff(poly,idx,degree):
    return C.from_dict({m[:idx]+(0,)+m[idx+1:]:v for m,v in poly.to_dict().items() if m[idx]==degree})


def original_row(row):
    num=C.constant(0)
    den=C.constant(1)
    for (x,y,b),entry in row:
        assert not entry['imag']
        n,nd=n_graph(entry['real'])
        d,dd=n_graph(entry['den'])
        assert strip(d,BASE_UNITS).is_constant() and strip(nd,BASE_UNITS).is_constant()
        term=bound(S**(x+b)*(r-B/2)**x*Y**y*B**b*n*dd)
        denom=bound(nd*d)
        shared=den.gcd(denom)
        num=bound(num*exact_div(denom,shared)+term*exact_div(den,shared))
        den=bound(den*exact_div(denom,shared))
    assert strip(den,BASE_UNITS).is_constant()
    num=exact_div(num,num.gcd(den))
    return normalize(num,BASE_UNITS)


def matrix(source):
    originals=[original_row(source[i]) for i in [0]+ROW_IDS]
    assert all(F.degrees()[5]<=1 for F in originals)
    c1,c0=coeff(originals[0],5,1),coeff(originals[0],5,0)
    assert c1==4*(s-1)*r*r
    out=[]
    for F in originals[1:]:
        g=normalize(coeff(F,5,0)*c1-coeff(F,5,1)*c0,BASE_UNITS)
        assert g.degrees()[2]==2
        # Now l denotes U. Multiply by [r(U-1)]^2 before expanding.
        h=normalize(sum(coeff(g,2,i)*q**i*(r*(l-1))**(2-i) for i in range(3)),BASE_UNITS)
        assert set((m[2],m[4]) for m in h.to_dict())<=set(MONOMIALS+[(0,1)])
        terms=[coeff(coeff(h,2,i),4,j) for i,j in MONOMIALS]
        assert 2*coeff(coeff(h,2,0),4,1)==-terms[2]
        vector=[B**2,B**3,l-B/2,l*B,l*B**2,l*l]
        assert h==sum(c*v for c,v in zip(terms,vector))
        out.append(terms)
    return out


def verify():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==SOURCE_SHA
    doc=json.loads(gzip.decompress(SOURCE.read_bytes()))
    src=doc['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    # Recheck the entire specialized reflection equation at (X,Y,b).
    m=src['actual_reference_difference_phase_monomials']
    old_X,old_b=B,Y
    reflected=C.constant(0)
    for (xx,yy,bb),entry in zip(m,src['actual_reference_difference_coefficients'],strict=True):
        assert yy==0 and not entry['imag']
        numerator,den=n_graph(entry['real']);v,w=n_graph(entry['den'])
        assert v==w
        reflected+=exact_div(numerator,den)*old_X**xx*old_b**bb
    assert bound(reflected)==bound((k-1)*r*(s-1)*l*(old_b-S)*(old_X+old_b/2-r*S))
    A=matrix(src['actual_h_one_all15_original_quadratics'])
    @lru_cache(maxsize=None)
    def determinant(rows):
        if not rows:
            return C.constant(1)
        col=len(rows)-1
        terms=[bound(A[i][col]*determinant(rows[:j]+rows[j+1:])) for j,i in enumerate(rows)]
        assert sum(len(p) for p in terms)<100000
        return red(sum((-1)**(j+col)*t for j,t in enumerate(terms)))
    # Match the conventional order used to remove monomial/unit factors.
    units=[s,r,s+1,s-1,r+1,r-1,r*r+1,R]
    with gzip.open(GOLD,'rt') as file:
        cert=json.load(file)
    assert cert['source_sha256']==SOURCE_SHA and cert['source_row_ids']==ROW_IDS
    total=C.constant(0)
    for rows, expected, w in cert['minor_weights']:
        assert len(rows)==6 and rows==sorted(set(rows)) and all(0<=i<9 for i in rows)
        d=normalize(determinant(tuple(rows)),units)
        assert str(d)==expected
        total+=bound(d*fmpq_mpoly(w,C))
    target=bound(s*(s-1)*r*(r+1)**3*(r-1)**3)
    assert red(total-target)==0
    print('PASS M=0, b!=s+1: nine true necessary rows, sixteen original 6x6 minors and positive AS-unit identity.')


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
