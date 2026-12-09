#!/usr/bin/env python3
"""Exact generic exclusion in the (u,A,k) projection of the unrestricted parent."""
import gzip
import itertools
import json
import math
import resource
import signal
import time
from functools import lru_cache

from flint import fmpq, fmpq_mat, fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat, nmod_mpoly_ctx, nmod_poly

import verify_first_I_gdim280_parent_dimension as dimension
import verify_first_I_gdim280_unrestricted_parent as source

BASE=fmpq_mpoly_ctx.get(("u","A","k"))
U,A,K=BASE.gens()
R=U*A
ZERO=BASE.constant(0)
PLANE=nmod_mpoly_ctx.get(("n","C"),65537)
ROWS=[(1,2,3,4,5,6,10,11,14),(0,2,3,4,5,7,10,11,12),tuple(range(9))]


def section(name):
    if name=="first":
        return 1+R+R**2,R,-(R+1),U
    return R+U*U+A*A,R,-(A**3+U),R


def clear(p,n_degree,c_degree,site):
    n,n_den,c,c_den=site
    blocks={}
    for (i,j,l,m,h),value in p.to_dict().items():
        blocks.setdefault((i,m),{})[(j,l,h)]=value
    out=ZERO
    for (i,m),block in blocks.items():
        out+=source.bounded(BASE.from_dict(block)*n**i*c**m*n_den**(n_degree-i)*c_den**(c_degree-m))
    return source.bounded(out)


def primitive(row):
    out,g=dimension.primitive(row)
    if not g:
        return out
    scale=next(q.leading_coefficient() for q in out if q)
    return [q/scale for q in out]


def verify_section(rows,gamma,name):
    site=section(name)
    w=[]
    for row in rows:
        nd=max(p.degrees()[0] for p in row)
        cd=max(p.degrees()[3] for p in row)
        def ev(p):
            return clear(p,nd,cd,site)
        entries=[ev(p) for p in row]
        if name=="second":
            num=A*(1-U**4)
            den=(R+1)*U
            def kernel_values(z):
                return [z[3]*num+z[6]*den,
                        z[4]*num**2+z[7]*num*den+z[8]*den**2]
            assert not any(kernel_values(entries))
            cols=[entries[i] for i in [0,1,2,3,4,5,7]]
            for axis in [0,3]:
                cols.extend(kernel_values([ev(p.derivative(axis)) for p in row]))
        else:
            cols=entries
        w.append(primitive(cols))
    count=3 if name=="first" else 7
    for j in range(count):
        pivot=min((i for i in range(j,15) if w[i][j]),key=lambda i:len(w[i][j]))
        w[j],w[pivot]=w[pivot],w[j]
        p=w[j][j]
        for i in range(j+1,15):
            q=w[i][j]
            if q:
                g=p.gcd(q)
                left,right=p//g,q//g
                changed=[source.bounded(source.bounded(left*x)-source.bounded(right*y)) for x,y in zip(w[i],w[j])]
                w[i]=primitive(changed)
                assert not w[i][j]
    assert not any(q for row in w[count:] for q in row)
    for p in gamma:
        assert not clear(p,p.degrees()[0],p.degrees()[3],site)


def exact_degree(rows,indices):
    costs=[[max((m[0]+m[3] for m in p.monoms()),default=-1000) for p in rows[i]] for i in indices]
    @lru_cache(None)
    def best(mask):
        if not mask:
            return 0
        return max(costs[mask.bit_count()-1][j]+best(mask^(1<<j)) for j in range(9) if mask>>j&1)
    return best(511)


def specialized_forms(rows):
    n,c=PLANE.gens()
    modulus=65537
    mat=[]
    for row in rows:
        special=[]
        for p in row:
            h=p.subs({"u":3,"A":2,"k":3})
            special.append(PLANE.from_dict({(m[0],m[3]):int(q.numerator)*pow(int(q.denominator),-1,modulus)%modulus
                                            for m,q in h.to_dict().items()}))
        mat.append(special)
    divisor=((7+3*c)*(9*c*c+21*(n-1)*c+6*(n-1)**2+25))**2
    out=[]
    for indices in ROWS:
        w=[mat[i][:] for i in indices]
        previous=PLANE.constant(1)
        for j in range(8):
            pivot=next(i for i in range(j,9) if w[i][j])
            w[j],w[pivot]=w[pivot],w[j]
            for i in range(j+1,9):
                for h in range(j+1,9):
                    v=w[i][h]*w[j][j]-w[i][j]*w[j][h]
                    assert max(v.degrees())<=100 and len(v)<=100_000
                    w[i][h],remainder=divmod(v,previous)
                    assert not remainder
            previous=w[j][j]
        quotient,rem=divmod(w[-1][-1],divisor)
        assert not rem
        out.append(quotient)
    return out


def check_projective(rows):
    # In (n,C), L has total degree one, J total degree two.
    degrees=[exact_degree(rows,ix)-6 for ix in ROWS]
    assert degrees==[11,11,12]
    forms=specialized_forms(rows)
    assert [p.total_degree() for p in forms]==[11,11,10]
    tops=[]
    for p in forms[:2]:
        d=p.to_dict()
        tops.append(nmod_poly([int(d.get((a,11-a),0)) for a in range(12)],65537))
    assert max(p.degree() for p in tops)==11 and tops[0].gcd(tops[1]).degree()==0
    # Homogeneous degree 32, with the third residual homogenized to its generic bound 12.
    monomials=[(x,y) for x in range(33) for y in range(33-x)]
    index={v:i for i,v in enumerate(monomials)}
    macaulay=[]
    for p,d in zip(forms,degrees):
        terms=p.to_dict()
        for x,y in monomials:
            if x+y<=32-d:
                row=[0]*len(monomials)
                for (i,j),v in terms.items():
                    row[index[x+i,y+j]]=int(v)
                macaulay.append(row)
    assert (len(macaulay),len(monomials))==(737,561)
    assert nmod_mat(macaulay,65537).rank()==555


def boundary(rows):
    # Recover the primitive four signed cofactors in each cover, including where the last vanishes.
    t,u,a,k=source.COVER.gens()
    for name in ("L","J"):
        m=dimension.jet_source(rows,name)
        kernel=[]
        for omit in range(4):
            cols=[i for i in range(4) if i!=omit]
            value=source.COVER.constant(0)
            for order in itertools.permutations(range(3)):
                parity=sum(order[i]>order[j] for i in range(3) for j in range(i+1,3))
                term=source.COVER.constant((-1)**(omit+parity))
                for i,j in zip((0,1,10),order):
                    term=source.bounded(term*m[i][cols[j]])
                value+=term
            kernel.append(value)
        kernel,_=dimension.primitive(kernel)
        assert all(not sum((source.bounded(v*w) for v,w in zip(kernel,row)),source.COVER.constant(0)) for row in m)
        last=kernel[-1]/kernel[-1].leading_coefficient()
        expected=(k*(u-a)*(u**2+1)*(t*u*a-u**2*a**2-u*a-1) if name=="L" else
                  k*(u*a-1)*(t*u-a)*(t*u*a-1)*(t*u**2+1))
        assert last==expected/expected.leading_coefficient()
    # t=-1/s on J. An eight-minor is a unit over the generic triple field.
    sample=fmpq_mat([[p(fmpq(-73,9),3,2,fmpq(29,9),3) for p in row] for row in rows])
    assert sample.rank()==8


def main():
    start=time.monotonic()
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    def stage():
        remaining=600-(time.monotonic()-start)
        assert remaining>0
        signal.alarm(min(120,math.ceil(remaining)))
    stage()
    rows=source.source_matrix()
    with gzip.open(source.ROOT/source.SOURCE) as f:
        packet=json.load(f)["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    gamma=[fmpq_mpoly(p,source.NATIVE) for p in packet["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]]
    for name in ("first","second"):
        stage()
        verify_section(rows,gamma,name)
    stage()
    check_projective(rows)
    stage()
    boundary(rows)
    signal.alarm(0)
    assert time.monotonic()-start<600
    print("PASS. The generic (u,A,k) plane has exactly two residual double points, both excluded by the original Pfaffian.")


if __name__=="__main__":
    main()
