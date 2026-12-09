#!/usr/bin/env python3
"""Exclude normalized b=2(s+1) throughout the original q+ locus r != -1."""
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import gzip
import hashlib
import json
import resource
import signal
from flint import fmpq, fmpq_mpoly_ctx, nmod_mat, nmod_poly

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ('first_I_diagonal_qplus_h_one_closed_H_b_equals_s_plus_one_all_AS_empty'
          '_actual_J_original_n_graph_twelve_QQ_unit_global_closed_H_phase_unit.json.gz')
SHA = 'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c'
C = fmpq_mpoly_ctx.get(('s','r','n','l','k','Y'))
s,r,n,l,k,Y = C.gens()
zero,one = C.constant(0),C.constant(1)
S,R = s+1,r*r+r+1
M = n*r-R
E = (s-r)*M+r*(s-1)*l
UNITS = [s,s-1,S,r]
F = k*k+2*k-1
P,K = 65537,4079
MONS = [(0,0),(0,1),(0,2),(1,0),(1,1),(2,0)]
MAX_PHYS = 0


def check(p):
    global MAX_PHYS
    if p:
        size = max(2*a+b+d for a,b,c,d,e,f in p.to_dict())
        MAX_PHYS=max(MAX_PHYS,int(size))
        assert size<=100 and max(p.degrees())<=100 and len(p)<=100000
        assert max(v.height_bits() for v in p.coeffs())<=40000
    return p


def red(p):
    return check(check(p)%F)


def decode(terms):
    return C.from_dict({(m[1],m[2],m[0],m[3],m[4],0):fmpq(v) for m,v in terms})


def coefficient(p,i,h):
    return C.from_dict({m[:i]+(0,)+m[i+1:]:v for m,v in p.to_dict().items() if m[i]==h})


def primitive(p):
    mult=lcm(*(int(v.q) for v in p.coeffs()))
    p*=mult
    return p/gcd(*(int(v.p) for v in p.coeffs()))


def strip(p,units):
    for g in units:
        while p and not p%g:
            p//=g
    return p


def source_matrix():
    raw=(ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==SHA
    src=json.loads(gzip.decompress(raw))['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    slope,constant=zero,zero
    for (i,j,h),v in zip(src['actual_reference_difference_phase_monomials'],
                         src['actual_reference_difference_coefficients'],strict=True):
        assert not v['imag'] and decode(v['den'])==one and j==0 and i in (0,1)
        term=decode(v['real'])*Y**h  # here Y stands for b
        if i:slope+=term
        else:constant+=term
    assert slope==(k-1)*E*(Y-S)
    assert constant+slope*(r*S-Y/2)==(k-1)*r*(r-1)*S*M*(2*S-Y)/2
    # At b=2S this fixes X=(r-1)S. From here Y is the actual normalized Y.
    src=src['actual_h_one_all15_original_quadratics']
    forms=[]
    for j in (0,1,2,3,4,5,10):
        num,den=zero,one
        for (a,h,b),v in src[j]:
            assert h<=1 and not v['imag']
            N,D=decode(v['real']),decode(v['den'])
            assert strip(D,UNITS).is_constant() and D
            common=den.gcd(D)
            num=check(num*(D//common)+N*(r-1)**a*2**b*S**(a+b)*Y**h*(den//common))
            den=check(den*(D//common))
        forms.append(primitive(strip(red(num//num.gcd(den)),UNITS)))
    p0,p1=coefficient(forms[0],5,0),coefficient(forms[0],5,1)
    assert p1==2*r**2*(s-1)**2
    rows=[]
    for g in forms[1:]:
        eq=primitive(strip(red(coefficient(g,5,0)*p1-coefficient(g,5,1)*p0),UNITS))
        row=[coefficient(coefficient(eq,2,a),3,b) for a,b in MONS]
        assert eq==sum((c*n**a*l**b for c,(a,b) in zip(row,MONS)),zero)
        rows.append(row)
    return rows


def determinant(mat):
    partial={0:one}
    for row in mat:
        nxt={}
        for mask,value in partial.items():
            for j,x in enumerate(row):
                if mask & (1<<j):continue
                index=mask | (1<<j)
                product=check(value*x)
                if (mask>>(j+1)).bit_count()%2:product=-product
                nxt[index]=nxt.get(index,zero)+product
        partial={i:red(p) for i,p in nxt.items()}
    return partial[(1<<len(mat))-1]


def divided(p,q):
    value,remainder=divmod(p,q)
    assert not remainder and check(value*q)==p
    return value


def plane():
    rows=source_matrix()
    P0=divided(determinant(rows),r**8*(s-1)**15*(r-1)**3*(r+1))
    forms=[primitive(P0)]
    for owners,cols,extra in [([0,1,2,3,4],(0,4,1,3),1),([0,1,3,4,5],(3,3,0,5),2)]:
        u={}
        for j in set(cols):
            minor=determinant([[rows[i][h] for h in range(6) if h!=j] for i in owners])
            u[j]=(-1)**j*divided(minor,r**6*(s-1)**11)
        a,b,c,d=cols
        assert tuple(x+y for x,y in zip(MONS[a],MONS[b]))==tuple(x+y for x,y in zip(MONS[c],MONS[d]))
        relation=red(check(u[a]*u[b])-check(u[c]*u[d]))
        forms.append(primitive(divided(relation,r**2*(s-1)**extra*(r-1)**3*(r+1))))
    assert [tuple(g.degrees()[:2]) for g in forms]==[(13,12),(23,21),(24,20)]
    return forms


# Exact lower bounds on local intersection multiplicity by point blowups.
# The truncation stores a jet and a guaranteed lower order for its omitted tail.
def jet(g,a,b,precision=19):
    ds,dr=g.degrees()[:2]
    T=C.from_dict({(ds-i if a is None else i,dr-j if b is None else j,0,0,e,0):v
                   for (i,j,_,_,e,_),v in g.to_dict().items()})
    T=check(T.compose(s+(a or 0),r+(b or 0),n,l,k,Y))
    return {(i,j,e):v for (i,j,_,_,e,_),v in T.to_dict().items() if i+j<precision},precision


def jet_order(q):
    part,precision=q
    order=min(i+j for i,j,k in part)
    assert order<precision
    return int(order)


def blow(q,axis):
    part,precision=q
    h=jet_order(q)
    out={}
    for (i,j,k),v in part.items():
        a,b=(i,i+j-h) if axis==0 else (i+j-h,j)
        if a+b<precision-h:out[a,b,k]=v
    return out,precision-h


def lower(d,c,s0,r0,path):
    f,g=jet(d,s0,r0),jet(c,s0,r0)
    bound=jet_order(f)*jet_order(g)
    for axis in path:
        f,g=blow(f,axis),blow(g,axis)
        bound+=jet_order(f)*jet_order(g)
    return bound


def boundary(forms):
    assert all(jet_order(jet(forms[0],2,r0))==0 for r0 in (0,1,-1,None))
    out=[]
    for i,c in enumerate(forms[1:]):
        exp=[
            lower(forms[0],c,0,0,(0,) if i==0 else (0,1)) + lower(forms[0],c,None,0,()),
            lower(forms[0],c,1,1,()) + lower(forms[0],c,-1,1,()),
            lower(forms[0],c,1,-1,()),
            lower(forms[0],c,None,None,(0,1) if i==0 else (0,)) + lower(forms[0],c,0,None,())]
        out.append(exp)
    assert out==[[37,150,15,49],[44,141,15,32]]
    return out


def sampled_residual_rank(forms,exps):
    assert (K*K+2*K-1)%P==0
    squares=[]
    for g in forms:
        ds,dr=map(int,g.degrees()[:2])
        array=[[0]*(dr+1) for _ in range(ds+1)]
        for (i,j,_,_,h,_),v in g.to_dict().items():
            assert v.q==1 and h in (0,1)
            array[i][j]=(array[i][j]+int(v.p)*K**int(h))%P
        squares.append([nmod_poly(row,P) for row in array])
    a,b=map(int,forms[0].degrees()[:2])
    degrees=[a*int(g.degrees()[1])+b*int(g.degrees()[0])-sum(e)
             for g,e in zip(forms[1:],exps)]
    assert degrees==[298,316]
    N=sum(degrees)
    rows=[]
    for t in range(2,P-1):
        src=[nmod_poly([q(t) for q in family],P) for family in squares]
        if t==2:
            assert all(src[0].resultant(q) for q in src[1:])
        if any(q.degree()!=int(g.degrees()[0]) for q,g in zip(src,forms)):continue
        row=[]
        for q,e,ncols in zip(src[1:],exps,reversed(degrees)):
            gate=pow(t,e[0],P)*pow(t-1,e[1],P)*pow(t+1,e[2],P)%P
            value=int(src[0].resultant(q))*pow(gate,-1,P)%P
            for _ in range(ncols):
                row.append(value)
                value=value*t%P
        rows.append(row)
        if len(rows)==N:break
    assert len(rows)==N and N*N==376996 and nmod_mat(rows,P).rank()==N
    return N


def main():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    forms=plane()
    exps=boundary(forms)
    size=sampled_residual_rank(forms,exps)
    print('PASS b=2(s+1), r!=-1: actual reflection graph, six quadrics, boundary',exps,
          'residual determinant rank',size,'max original physical degree',MAX_PHYS)


if __name__=='__main__':
    main()
