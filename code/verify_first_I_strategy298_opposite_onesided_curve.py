#!/usr/bin/env python3
"""Bound both opposite one-sided endpoint scales over the three physical invariant parents."""
from functools import reduce
from itertools import combinations
import resource
import signal

from flint import fmpq_mpoly_ctx

from verify_first_I_strategy294_mobius_parent_chart import (
    R,n,L,l,s,r,H,k,d,zero,coeffs,strip,parent_vector,equations,det3,
)
from verify_first_I_strategy295_opposite_onesided_scales import invariant_rows,specialized

BASE=fmpq_mpoly_ctx.get(("Y","t","w","g"))
Y,t,w,g=BASE.gens()


def cubics():
    forms=[]
    for source in equations(parent_vector()):
        for f in invariant_rows(source):
            if f not in forms:
                forms.append(f)
    fixed=specialized(forms,1)
    rows=[]
    for f in forms:
        f=f%(k*k+1)
        groups=coeffs(f,(7,))
        degree=max(i for i, in groups)
        f=sum((q*(k+d)**i*(k-d)**(degree-i) for (i,),q in groups.items()),zero)
        f=f.compose(n,L,l,k*s,r,k*H,k,d)%(k*k+1)
        parts=list(coeffs(f,(6,)).values())
        assert len(parts)==1
        # g=k(V-1)/(V+1), so g and 1+g^2 are units under V(V^2-1)!=0.
        f=strip(parts[0],(n,H,s,d*d+1,d))
        powers={(m[0],m[3]-m[0],m[5],m[7]):q for m,q in f.to_dict().items()}
        low=min(i[1] for i in powers)
        f=BASE.from_dict({(a,b-low,c,e):q for (a,b,c,e),q in powers.items()})
        rows.append(strip(f,(Y,t,w,1+Y*t)))
    assert len(rows)==6 and all(f.degrees()[3]==3 for f in rows)
    for f,h in zip(rows,fixed):
        old=BASE.from_dict({(m[0],m[3],m[5],0):q for m,q in h.to_dict().items()})
        assert strip(f.subs({"g":0}),(Y,t,w))==strip(old,(Y,t,w))
    return rows


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    source=cubics()
    matrix=[[BASE.from_dict({(*m[:3],0):q for m,q in f.to_dict().items() if m[3]==i})
             for i in range(4)] for f in source]
    selected=[matrix[i] for i in (0,1,4)]
    cofactors=[(-1)**j*det3([row[:j]+row[j+1:] for row in selected]) for j in range(4)]
    divisor=reduce(lambda a,b:a.gcd(b),cofactors)
    gate=Y*(1+w*w)-4*t+4*w
    assert strip(divisor,(t,w,1+Y*t,gate))==1
    v=[q//divisor for q in cofactors]
    assert all(not sum((a*b for a,b in zip(row,v)),BASE.constant(0)) for row in matrix)
    first=strip(v[0]*v[2]-v[1]**2,(w,gate))
    second=strip(v[0]*v[3]-v[1]*v[2],(w,gate))
    assert first.degrees()[:3]==(10,9,17) and second.degrees()[:3]==(9,8,15)
    assert first.gcd(second)==1

    # If an entire scale fibre were present, g=0 would satisfy the six equations.
    # Certificate 295 then fixes t,Y by w with 4w^2-w+4=0.
    t0=-(2*w+1)/4
    Y0=t0*(148-80*w)/33
    slope=matrix[0][1].compose(Y0,t0,w,g)%(4*w*w-w+4)
    assert strip(slope,(2*w+1,))==1 and slope.gcd(4*w*w-w+4)==1
    print("PASS. Opposite one-sided Aa!=1 has dimension at most one and at most three scales per invariant parent.")


if __name__=="__main__":
    main()
