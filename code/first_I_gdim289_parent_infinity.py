"""Rational leading equations of the (n,C) plane at slope z=n/C."""
import gzip
import json
from functools import reduce

from flint import fmpq_mpoly, fmpq_mpoly_ctx

import verify_first_I_gdim280_unrestricted_parent as source

RING=fmpq_mpoly_ctx.get(("u","A","k","z"))
u,a,k,z=RING.gens()
ZERO=RING.constant(0)
ONE=RING.constant(1)
BASE=fmpq_mpoly_ctx.get(("u","A"))
B_U,B_A=BASE.gens()
DEGREES=(4,2,3,1,2,2,0,1,0)
I=(0,2,3,4,5,7,10,11,12)
J=(0,1,2,3,4,5,6,10,13)
K=(0,1,2,3,5,6,10,11,14)
FIRST=tuple(range(9))


def primitive(row):
    g=reduce(lambda x,y:x.gcd(y),row)
    if not g:
        return row
    first=next(p for p in row if p)
    scale=first.leading_coefficient()/g.leading_coefficient()
    return [q//g/scale for q in row]


def checked(p):
    assert len(p)<=100_000 and max(p.degrees())<=100
    assert all(max(abs(q.numerator).bit_length(),q.denominator.bit_length())<=40_000 for q in p.coeffs())
    return p


def echelon(matrix,back=False):
    w=[primitive(row) for row in matrix]
    pivots=[]
    for j in range(len(w[0])):
        rank=len(pivots)
        c=min((i for i in range(rank,len(w)) if w[i][j]),key=lambda i:len(w[i][j]),default=None)
        if c is None:
            continue
        w[c],w[rank]=w[rank],w[c]
        p=w[rank][j]
        for i in range(0 if back else rank+1,len(w)):
            if i==rank or not w[i][j]:
                continue
            q=w[i][j]
            g=p.gcd(q)
            l,r=p//g,q//g
            w[i]=primitive([checked(checked(l*x)-checked(r*y)) for x,y in zip(w[i],w[rank])])
        pivots.append(j)
    return w[:len(pivots)],pivots


def highest(p,degree):
    return RING.from_dict({(m[1],m[2],m[4],m[0]):b for m,b in p.to_dict().items() if m[0]+m[3]==degree})


def kcoefficient(p,degree):
    return RING.from_dict({(i,j,0,v):c for (i,j,l,v),c in p.to_dict().items() if l==degree})


def caps():
    return [2,2,2,2,2,2,3,3,3,3,1,3,3,3,3]


def plane_degree(indices):
    return sum(caps()[i] for i in indices)-3-6


def true_phase_frame():
    with gzip.open(source.ROOT/source.SOURCE) as f:
        packet=json.load(f)["fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps"]
    native=[[fmpq_mpoly(p,source.NATIVE) for p in row] for row in packet["actual_original_raw_twelve_phase_map_in_x0_x1_x2_b"]]
    gates=[]
    leading=[]
    for col in zip(*native):
        gate=reduce(lambda p,q:p.gcd(q),col)
        gates.append(highest(gate,0))
        assert all(m[0]==0 and m[3]==0 for m in gate.monoms())
        cc=[p//gate for p in col]
        d=max(m[0]+m[3] for p in cc for m in p.monoms())
        leading.append([highest(p,d) for p in cc])
    assert [max(p.degrees()[2] for p in col) for col in leading]==[1,1,0,3]
    lc=[[kcoefficient(p,d) for p in col] for d,col in zip((1,1,0,3),leading)]
    r0,r1,_,r3=[col[0] for col in lc]
    g=r0.gcd(r1).gcd(r3)
    r0,r1,r3=[q//g for q in (r0,r1,r3)]
    assert r1-(u*u+1)*r0==2*(u*a-1)
    for col,coef in ((1,r1),(3,r3)):
        assert all(p*r0==q*coef for p,q in zip(lc[col],lc[0]))
    transform=[[-r1,r0,ZERO,ZERO],[-(u*u+1),ONE,ZERO,ZERO],[ZERO,ZERO,ONE,ZERO],
               [(u*u+1)*r3*k*k,-r3*k*k,ZERO,2*(u*a-1)]]
    changed=[[sum((x*y for x,y in zip(row,col)),ZERO) for col in zip(*leading)] for row in transform]
    assert [max(p.degrees()[2] for p in col) for col in changed]==[0,1,0,2]
    common=ONE
    for p in gates:
        common*=p//common.gcd(p)
    return [[val*(common//g) for val in row] for g,row in zip(gates,zip(*transform))]


def leading_matrix(rows):
    transform=true_phase_frame()
    out=[]
    for i,row in enumerate(rows):
        result=[ZERO]*9
        for j,(mon,p) in enumerate(zip(source.COLUMNS,row)):
            d=caps()[i]-int(j in (1,3,6))
            assert all(m[0]+m[3]<=d for m in p.monoms())
            q=highest(p,d)
            left,right=[h for h,exponent in enumerate(mon) for _ in range(exponent)]
            for h in range(4):
                for l in range(4):
                    term=checked(q*transform[left][h]*transform[right][l])
                    key=tuple(int(a==h)+int(a==l) for a in range(4))
                    if key in source.COLUMNS:
                        result[source.COLUMNS.index(key)]+=term
                    else:
                        assert not term
        g=reduce(lambda p,q:p.gcd(q),result)
        for p,exp in g.factor()[1]:
            if p in (k-1,k+1) or max(p.degrees()[2:])==0:
                result=[h//p**exp for h in result]
        out.append(result)
    assert [max(h.degrees()[2] for h in col) for col in zip(*out)]==list(DEGREES)
    return out


def restrict(p,num,den,degree):
    """den^degree times evaluation at z=num/den of a k-free polynomial."""
    blocks={}
    for (i,j,l,m),val in p.to_dict().items():
        assert not l
        blocks.setdefault(m,{})[(i,j)]=val
    return checked(sum((BASE.from_dict(v)*num**j*den**(degree-j) for j,v in blocks.items()),BASE.constant(0)))


def k_minus_sections(matrix):
    U,A=B_U,B_A
    roots=[(0*U,U**0),(U**0,U-A),(-U**2,U-A),(1-U**2,U-A),(A-U**3,U**2-A**2)]
    assert len({str(x(3,2)/y(3,2)) for x,y in roots})==5
    for num,den in roots:
        mat=[]
        for row in matrix:
            v=[q.subs({"k":-1}) for q in row]
            mx=max(q.degrees()[3] for q in v)
            mat.append([restrict(q,num,den,mx) for q in v])
        assert len(echelon(mat)[1])<=8


def k_infinity(matrix):
    leading=[[kcoefficient(p,h) for p,h in zip(row,DEGREES)] for row in matrix]
    first=[[kcoefficient(p,h-1) for p,h in zip(row,DEGREES)] for row in matrix]
    w,pivs=echelon(leading,back=True)
    assert pivs==list(range(8))
    den=ONE
    for j,row in enumerate(w):
        den*=row[j]//den.gcd(row[j])
    kernel=primitive([-(den//row[j])*row[-1] for j,row in enumerate(w)]+[den])
    assert all(not sum((x*y for x,y in zip(row,kernel)),ZERO) for row in leading)
    extra=[sum((p*v for p,v in zip(row,kernel)),ZERO) for row in first]
    deriv=[row[:8]+[h] for row,h in zip(leading,extra)]
    return leading,first,kernel[-1],deriv


def degree_of_determinant(matrix,root):
    """Track only z-degrees of exact row factors over Q(u,A)[z]."""
    w=[row[:] for row in matrix]
    d=0
    for j,col in enumerate(zip(*w)):
        g=reduce(lambda x,y:x.gcd(y),col)
        d+=g.degrees()[3]
        for row in w:
            row[j]=row[j]//g
    for i,row in enumerate(w):
        g=reduce(lambda x,y:x.gcd(y),row)
        d+=g.degrees()[3]
        w[i]=[p//g for p in row]
    for j in range(8):
        c=min((i for i in range(j,9) if w[i][j]),key=lambda i:len(w[i][j]))
        w[j],w[c]=w[c],w[j]
        p=w[j][j]
        d+=p.degrees()[3]
        for i in range(j+1,9):
            if not w[i][j]:
                continue
            q=w[i][j]
            g=p.gcd(q)
            left,right=p//g,q//g
            tail=[checked(checked(left*x)-checked(right*y)) for x,y in zip(w[i][j+1:],w[j][j+1:])]
            g=reduce(lambda x,y:x.gcd(y),tail)
            d+=g.degrees()[3]-left.degrees()[3]
            w[i]=[ZERO]*(j+1)+[v//g for v in tail]
    return d+w[-1][-1].degrees()[3]-root.degrees()[3]-4


def tangent(leading,first):
    U,A=B_U,B_A
    num,den=1-U*U,U-A
    zero=BASE.constant(0)
    g=U*U*(U+A)
    one=BASE.constant(1)
    v1=[zero,one,zero,zero,zero,zero,g,zero,zero]
    v2=[one,zero,zero,zero,zero,g,zero,zero,g*g]
    dot=lambda r,v:sum((p*q for p,q in zip(r,v)),zero)
    enlarged=[]
    for l,w in zip(leading,first):
        dl=[p.derivative(3) for p in l]
        d=max(p.degrees()[3] for group in (l,w,dl) for p in group)
        r,p,q=[[restrict(v,num,den,d) for v in group] for group in (l,w,dl)]
        assert not dot(r,v1) and not dot(r,v2)
        enlarged.append(r+[dot(p,v1),dot(q,v1),dot(q,v2),dot(p,v2)])
    pivs=echelon(enlarged)[1]
    assert pivs==[0,1,2,3,4,5,7,11]
