#!/usr/bin/env python3
"""Verify finiteness of all (n,C,k) over a generic (u,A)."""
import math
import resource
import signal
import time

from flint import nmod_mpoly_ctx

import first_I_gdim289_parent_infinity as geo
import verify_first_I_gdim280_unrestricted_parent as source

P=65537
MOD=nmod_mpoly_ctx.get(("z","k"),P)
Z,K=MOD.gens()
ZERO=MOD.constant(0)
ONE=MOD.constant(1)


def residue(q):
    return int(q.numerator)*pow(int(q.denominator),-1,P)%P


def det(matrix,indices):
    w=[matrix[i][:] for i in indices]
    prev=ONE
    for j in range(8):
        pivot=next((i for i in range(j,9) if w[i][j]),None)
        assert pivot is not None
        w[j],w[pivot]=w[pivot],w[j]
        p=w[j][j]
        for i in range(j+1,9):
            for h in range(j+1,9):
                value=w[i][h]*p-w[i][j]*w[j][h]
                assert max(value.degrees())<=100 and len(value)<=100_000
                w[i][h],rem=divmod(value,prev)
                assert not rem
        prev=p
    return w[-1][-1]


def homogeneous_resultant(p,q,d,e):
    a,b=p.degrees()[0],q.degrees()[0]
    assert a<=d and b<=e
    if a<d and b<e:
        return ZERO
    def lc(f,target):
        return MOD.from_dict({(0,j):v for (i,j),v in f.to_dict().items() if i==target})
    return p.resultant(q,0)*lc(q,b)**(d-a)*lc(p,a)**(e-b)


def specialized_top(matrix):
    m=[]
    for row in matrix:
        out=[]
        for p in row:
            t=p.subs({"u":3,"A":2})
            out.append(MOD.from_dict({(exp[3],exp[2]):residue(q) for exp,q in t.to_dict().items()}))
        m.append(out)
    forms=[]
    for ix in (geo.I,geo.J,geo.K):
        h,rem=divmod(det(m,ix),((Z+3)*(2*Z+1))**2)
        assert not rem
        forms.append(h)
    h0=homogeneous_resultant(forms[0],forms[1],geo.plane_degree(geo.I),geo.plane_degree(geo.J))
    assert h0.degrees()==(0,288)
    hm=homogeneous_resultant(forms[1],forms[2],geo.plane_degree(geo.J),geo.plane_degree(geo.K))
    hm,rem=divmod(hm,(K+1)**5)
    assert not rem and hm.subs({"k":-1})
    return h0,hm


def full_quadrics(rows):
    n,u,a,_,k=source.NATIVE.gens()
    gate=k*k-1
    out=[]
    for i,row in enumerate(rows):
        rr=[]
        for mon,p in zip(source.COLUMNS,row):
            power=2-mon[3]-int(i==10)
            if power>=0:
                value,rem=divmod(p,gate**power)
                assert not rem
            else:
                value=p*gate
            rr.append(value)
        out.append(rr)
    coeffs=[4*a,n*u-4*u*u*a-2*a,-2*u,2*u**3+4*u,-4*u,2,0,-6*u,8*u]
    for j in range(9):
        assert not sum((c*out[i][j].subs({"k":1}) for i,c in enumerate(coeffs)),source.NATIVE.constant(0))
    return out


def line_witnesses(rows,slope):
    m=[]
    n=2+slope*Z
    for row in rows:
        r=[]
        for p in row:
            v=p.subs({"u":3,"A":2})
            q=ZERO
            for (i,_,_,j,l),c in v.to_dict().items():
                q+=residue(c)*n**i*Z**j*K**l
            r.append(q)
        m.append(r)
    denom=((3*Z+7)*(9*Z*Z+21*(n-1)*Z+6*(n-1)**2+25))**2
    forms=[]
    for ix in (geo.I,geo.J,geo.FIRST):
        d=det(m,ix)
        if ix==geo.FIRST:
            d,rem=divmod(d,K-1)
            assert not rem
        q,rem=divmod(d,denom)
        assert not rem
        forms.append(q)
    a=homogeneous_resultant(forms[0],forms[1],geo.plane_degree(geo.I),geo.plane_degree(geo.J))
    b=homogeneous_resultant(forms[0],forms[2],geo.plane_degree(geo.I),geo.plane_degree(geo.FIRST))
    return a.gcd(b)


def main():
    start=time.monotonic()
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    def stage():
        remaining=600-(time.monotonic()-start)
        assert remaining>0
        signal.alarm(min(120,math.ceil(remaining)))
    stage()
    rows=source.source_matrix()
    matrix=geo.leading_matrix(rows)
    stage()
    geo.k_minus_sections(matrix)
    stage()
    leading,first,root,derivative=geo.k_infinity(matrix)
    stage()
    geo.tangent(leading,first)
    for ix,expected in [(geo.I,10),(geo.J,9)]:
        stage()
        assert geo.degree_of_determinant([derivative[i] for i in ix],root)==expected
        assert expected+1==geo.plane_degree(ix)
    stage()
    h0,hminus=specialized_top(matrix)
    stage()
    full=full_quadrics(rows)
    for slope in (1,2):
        g=line_witnesses(full,slope)
        assert g==(K+1)**5 and h0.gcd(hminus).gcd(g).is_constant()
    signal.alarm(0)
    assert time.monotonic()-start<600
    print("PASS. No (n,C) curve for any k over generic (u,A), hence the generic three-coordinate fibre is finite.")

if __name__=="__main__":
    main()
