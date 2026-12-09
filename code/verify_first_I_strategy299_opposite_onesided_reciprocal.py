#!/usr/bin/env python3
"""Exclude Aa=1 for opposite one-sided nil ratios by the native phase resultants."""
import resource
import signal

import sympy as sy

from verify_first_I_ex297_shifted_one_sided_reciprocal import (
    RING,r,t,D,i,MODULUS,rr,dd,K,mul,conjugate,convert,reduced,fraction,strip,
    joint_rows,substitute_joint,phase_rows,minor,
)


def graph():
    j=-K
    a=j*(K**2-1)*dd**3+K*(j**2-1)
    b=K*(j**2-2*j-1)*dd+j*(K**2-2*K-1)*dd**2
    assert sy.gcd(a,b,extension=K)==1
    eta=reduced(b/a)
    def scalar(k,v):
        beta=2*k/(k*k-1)
        return reduced(-1-beta*eta/(v*eta+beta-1))
    f=scalar(K,dd)
    second=scalar(j,1/dd)
    w=reduced(second-f)
    s=rr*(eta-rr)/(eta*rr-1)
    values=(rr,rr-1,rr+1,dd,dd-1,dd+1,a,eta,sy.denom(f),sy.denom(second),w,s,s-1,s+1,s-rr)
    units=[]
    for unit in values:
        for poly in sy.fraction(reduced(unit)):
            for fac,_ in sy.factor_list(poly,extension=K)[1]:
                v=convert(fac)
                if v not in units:
                    units.append(v)
    return tuple(map(fraction,(f,w,s))),units+[t]


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    data,units=graph()
    joint=[]
    for source in joint_rows():
        args=list(source.context().gens())
        args[5]=-args[4]
        source=source.compose(*args)
        assert not source.derivative(5)
        joint.append(substitute_joint(source,data,units))
    h=minor(*joint,units)
    phase=phase_rows(data,units)
    a,b=[minor(phase[0],q,units) for q in phase[1:]]
    assert h.degrees()==(5,0,11,1)
    rs=[strip(h.resultant(q,0)%MODULUS,units) for q in (a,b)]
    ns=[mul(q,conjugate(q)) for q in rs]
    assert [q.degrees()[2] for q in ns]==[214,300]
    c=D**3-(1+i)*D**2+(1-i)*D-1
    sextic=mul(c,conjugate(c))
    assert ns[0].gcd(ns[1])==sextic**4

    def rem(q,mod):
        return ((q%MODULUS)%mod)%MODULUS
    residue=rem(rs[0],conjugate(c))
    assert mul(residue,conjugate(residue)).gcd(sextic)==1

    # On c(D)=0, (r-1)^2 is an allowed divisor of both remainders.
    reduced_rows=[rem(q,c)//((r-1)**2) for q in (h,a)]
    assert all(rem(q,c)==(r-1)**2*p for q,p in zip((h,a),reduced_rows))
    z=rem(reduced_rows[0].resultant(reduced_rows[1],0),c)
    assert mul(z,conjugate(z)).gcd(sextic)==1
    print("PASS. The reciprocal parent Aa=1 is empty for both opposite one-sided nil ratios.")


if __name__=="__main__":
    main()
