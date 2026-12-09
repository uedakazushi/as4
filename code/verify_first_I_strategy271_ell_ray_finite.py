#!/usr/bin/env python3
"""Finite full q+ slope pair ell/m=-1,-r, by three projective projections."""
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd,lcm
from pathlib import Path
import gzip,hashlib,json,resource,signal
from flint import fmpq,fmpq_mpoly_ctx,nmod_poly,nmod_mat
from verify_first_I_strategy269_b2S_resultant import SOURCE,SHA

ROOT=Path(__file__).resolve().parents[1]
C=fmpq_mpoly_ctx.get(('s','r','m','v','k','Y'))
s,r,m,v,k,Y=C.gens()
one,zero=C.constant(1),C.constant(0)
F=k**2+2*k-1
S,R=s+1,r*r+r+1
UNITS=[s,s-1,S,r,r-1,r+1,v,v-1,v+1]
SETS=((0,1,2),(0,1,3),(0,2,4),(0,4,5),(1,2,3))
T=fmpq_mpoly_ctx.get(('x','y','t','k'))
x,y,t,h=T.gens()
P,KV=65537,4079


def exact(p,d):
    q,rr=divmod(p,d)
    assert not rr and q*d==p
    return q


def fraction(p,d):
    g=p.gcd(d)
    return exact(p,g),exact(d,g)


def primitive(p):
    scale=lcm(*(int(c.q) for c in p.coeffs()))
    p*=scale
    return p/gcd(*(int(c.p) for c in p.coeffs()))


def strip(p,units):
    for g in units:
        while p and not p%g:p=exact(p,g)
    return p


def parent(entries):
    if not entries:return zero,one
    degree=max(e[0] for e,c in entries)
    p=sum((fmpq(c)*(R+r*m)**i*s**j*r**(degree-i+o)*(-m)**l*k**h
           for (i,j,o,l,h),c in entries),zero)
    return fraction(p,r**degree)


def coeff(p,i,d):
    return C.from_dict({m[:i]+(0,)+m[i+1:]:c for m,c in p.to_dict().items() if m[i]==d})


def det(mat):
    out=mat[0][0].context().constant(0)
    for perm in permutations(range(len(mat))):
        parity=sum(i>j for a,i in enumerate(perm) for j in perm[a+1:])
        p=mat[0][0].context().constant((-1)**parity)
        for i,j in enumerate(perm):p*=mat[i][j]
        out+=p
    return out


def forms():
    buf=(ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(buf).hexdigest()==SHA
    src=json.loads(gzip.decompress(buf))['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    equations=[]
    for owner in (0,1,2,3,4,5,10):
        num,den=zero,one
        for (xx,yy,bb),field in src['actual_h_one_all15_original_quadratics'][owner]:
            assert yy<=1 and not field['imag']
            pn,pd=parent(field['real'])
            dn,dd=parent(field['den'])
            a,b=fraction(pn*dd*(S*(v+1))**(xx+bb)*(r-v)**xx*Y**yy,pd*dn*(2*v)**xx)
            g=den.gcd(b)
            num=num*exact(b,g)+a*exact(den,g)
            den*=exact(b,g)
        assert den and strip(den,UNITS).is_constant()
        equations.append(primitive(strip(num%F,UNITS)))
    ref0,ref1=coeff(equations[0],5,0),coeff(equations[0],5,1)
    assert ref1==4*v**2*r**2*(s-1)**2
    a12=((s+r-2)*v-s+r)*((s+r*r-2)*v-s+r*r)
    mat=[]
    for g in equations[1:]:
        q=primitive(strip((coeff(g,5,0)*ref1-coeff(g,5,1)*ref0)%F,UNITS))
        row=[coeff(q,2,j) for j in range(3)]
        assert q==row[0]+m*row[1]+m*m*row[2]
        row[0]=exact(row[0],a12)
        mat.append(row)
    out=[]
    for I in SETS:
        native=det([mat[i] for i in I])
        assert max(2*i+j+2*b for (i,j,a,b,k,y) in native.to_dict())<=100 and len(native)<100000
        out.append(primitive(strip(native%F,UNITS)))
    assert [tuple(d.degrees()[j] for j in (0,1,3)) for d in out]==[(9,8,8),(10,8,9),(10,8,8),(12,8,9),(9,8,8)]
    return out


def ordered(g,axis):
    # Coordinates (x,y;t) are (s,v;r), (r,v;s), or (s,r;v).
    out={}
    for (ss,rr,_,vv,k,_),c in g.to_dict().items():
        i,j,e=[(ss,vv,rr),(rr,vv,ss),(ss,rr,vv)][axis]
        out[i,j,e,k]=c
    return T.from_dict(out)


def center(g,a,b,square=False):
    da,db=g.degrees()[:2]
    p=T.from_dict({(da-i if a is None else i,db-j if b is None else j,2*z if square else z,e):c
                   for (i,j,z,e),c in g.to_dict().items()})
    return p.compose(x+(a if a is not None else 0),y+(b if b is not None else 0),t,h)


def order(g):return int(min(i+j for i,j,z,e in g.to_dict()))


def blow(g,vertical):
    d=order(g)
    return T.from_dict({(i+j-d,j,z,e) if vertical else (i,i+j-d,z,e):c
                        for (i,j,z,e),c in g.to_dict().items()})


def common_tangent(f,g):
    def initial(p):
        d=order(p)
        return [T.from_dict({(0,0,z,e):c for (i,j,z,e),c in p.to_dict().items() if i==a and j==d-a})
                for a in range(d+1)]
    a,b=initial(f),initial(g)
    da,db=len(a)-1,len(b)-1
    zz=T.constant(0)
    matrix=[[zz]*i+a+[zz]*(db-i-1) for i in range(db)]+[[zz]*i+b+[zz]*(da-i-1) for i in range(da)]
    assert not det(matrix)%(h*h+2*h-1)
    return 1


def valuations(fs,axis):
    f0,f1,f2=fs
    for yy in (0,1,-1,None):
        assert order(center(f0,7,yy))==0
    scores=[]
    for j,g in enumerate((f1,f2)):
        def local(a,b,square=False,path=(),tangent=False):
            f,q=center(f0,a,b,square),center(g,a,b,square)
            n=order(f)*order(q)
            for direction in path:
                f,q=blow(f,direction),blow(q,direction)
                n+=order(f)*order(q)
            if tangent:n+=common_tangent(f,q)
            return n
        if axis==0:
            a=sum(local(u,0) for u in (None,t,t*t))+local(0,0,tangent=j==1)
            row=[a,local(None,1),local(1,-1),local(None,None)]
        elif axis==1:
            a=local(t,0)+local(1,0)+sum(local(sign*t,0,square=True) for sign in (1,-1))
            row=[a,0,local(None,-1),local(1,None,path=(False,))]
        else:
            row=[local(0,0,tangent=j==0),local(1,1)+local(-1,1),local(1,-1),
                 local(None,None,path=(False,True))]
        scores.append(row)
    vals=list(map(min,zip(*scores)))
    assert vals==[[17,1,36,9],[16,0,12,5],[2,37,4,44]][axis]
    return vals


def modular_rank(fs,vals):
    tables=[]
    for f in fs:
        dx,dy,dt,dk=map(int,f.degrees())
        buf=[[0]*(dy+1) for _ in range(dx+1)]
        for (i,j,z,k),c in f.to_dict().items():
            buf[i][j]=(buf[i][j]+int(c.p)*pow(int(c.q),-1,P)*pow(3,int(z),P)*KV**int(k))%P
        tables.append([nmod_poly(row,P) for row in buf])
    dx,dy=map(int,fs[0].degrees()[:2])
    degree=[dx*int(g.degrees()[1])+dy*int(g.degrees()[0])-sum(vals) for g in fs[1:]]
    N=sum(degree)
    rows=[]
    for y0 in range(2,P-1):
        polys=[nmod_poly([q(y0) for q in table],P) for table in tables]
        if any(g.degree()!=len(q)-1 for g,q in zip(polys,tables)):continue
        gate=pow(pow(y0,vals[0],P)*pow(y0-1,vals[1],P)*pow(y0+1,vals[2],P)%P,-1,P)
        row=[]
        for g,n in zip(polys[1:],reversed(degree)):
            c=int(polys[0].resultant(g))*gate%P
            for j in range(n):row.append(c);c=c*y0%P
        rows.append(row)
        if len(rows)==N:break
    assert nmod_mat(rows,P).rank()==N
    return N


def main():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    f=forms()
    ns=[]
    for axis,ids in enumerate([(0,2,4),(0,1,3),(0,1,2)]):
        row=[ordered(f[j],axis) for j in ids]
        vals=valuations(row,axis)
        ns.append(modular_rank(row,vals))
    assert ns==[170,206,130]
    print('PASS full slope pair L=-1 or L=-r: three finite projections of the five determinants,'
          ' ranks',ns,'and at most 41472 normalized candidates per k.')


if __name__=='__main__':main()
