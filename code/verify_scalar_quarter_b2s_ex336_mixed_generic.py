"""Exclude every nonexceptional opposite ratio on the B2s positive-parent chart."""
from itertools import combinations

from scalar_quarter_b2s_ex336_mixed_rows import (
    B,O,R,X,Y,Z,adapt,c,d,divide,e,h,i,j,mod,parent,pf_function,principal,q,r,
    scalar_multiple,setvar,substitute,trim,unit,update_inputs,
)

PREFIX=('us','ut','su','sv','uv','st')
ORIGINAL_PREFIX=('zw','zy','wz','yz')
ORIGINAL_REST=('zx','xz','wx','xw','wy','yw','xx','yy','xy','yx')


def common_units(words,gates):
    for u in gates:
        while all(divide(q,u) is not None for q in words.values()):
            words={w:divide(q,u) for w,q in words.items()}
    return words


def polar_borders(words):
    return [pf_function(words)(ORIGINAL_PREFIX+pair) for pair in combinations(ORIGINAL_REST,4)]


def open_chart():
    F,W=parent('open')
    base=[e,q,j-1,j-i,j+i]
    adapted=common_units(adapt(W),base[:4])
    pf=pf_function(adapted)
    P=principal(W)
    f=F['yy']
    bnum,bden=-setvar(f,1,Z),f.derivative(1)
    assert unit(bden,base)
    def project_b(v):
        return trim(substitute(v,1,bnum,bden),base)
    p=project_b(P)
    assert not setvar(p,3,Z)
    law=(q-2)**2*(j*j+1)*e-2*q*(j-1)**2
    extra=base+[r,j,j+1]
    assert scalar_multiple(project_b(pf(PREFIX+('vs','tu'))),law,extra)
    gates=extra+[q-2]
    enum,eden=2*q*(j-1)**2,(q-2)**2*(j*j+1)
    def project_e(f):
        return trim(substitute(f,5,enum,eden),gates)
    f=project_e(project_b(F['xy']))
    hnum,hden=-setvar(f,0,Z),f.derivative(0)
    assert unit(hden,gates)
    def finish(f):
        return trim(substitute(project_e(f),0,hnum,hden),gates)
    p=finish(p)
    assert p.degrees()[3]==1
    constants=[]
    for cols in [('vs','tv'),('tu','vt')]:
        a=finish(project_b(pf(PREFIX+cols)))
        assert a.degrees()[3]==1
        b=setvar(a,3,Z)
        assert not (a*setvar(p,3,Z)-b*p)%mod
        constants.append(trim(b,gates))
    f,g=constants
    assert f.degrees()[2]==g.degrees()[2]==1
    assert unit((f*g.derivative(2)-g*f.derivative(2))%mod,gates)


def intersecting():
    F,W=parent('intersecting')
    gates=[e,j-1,j-i,j+i,j+1]
    f,g=F['wy'],F['zx']
    assert unit(f.derivative(1),gates)
    assert scalar_multiple((f*g.derivative(1)-g*f.derivative(1))%mod,r,gates)
    f=setvar(f,3,Z)
    assert not substitute(setvar(principal(W),3,Z),1,-setvar(f,1,Z),f.derivative(1))


def pole():
    F,W=parent('pole')
    gates=[e,j-i,j-1,j+1,j+i]
    for key,col in [('yz',3),('xx',1),('xy',0)]:
        F,W=update_inputs(F,W,key,col,gates)
    W=common_units(W,gates)
    eq=(j*j+1)*e+2*(j-1)**2
    pf=pf_function(W)
    assert scalar_multiple(pf(ORIGINAL_PREFIX+('zx','xw','yw','yy')),eq,gates)
    enum,eden=-2*(j-1)**2,j*j+1
    n=max(f.degrees()[5] for f in W.values())
    W=common_units({k:substitute(f,5,enum,eden,n) for k,f in W.items()},gates[1:])
    f=pf_function(W)(ORIGINAL_PREFIX+('wx','xw','yw','xx'))
    sn,sd=-setvar(f,9,Z),f.derivative(9)
    assert unit(sd,gates)
    assert not substitute(principal(W),9,sn,sd)


if __name__=='__main__':
    open_chart()
    intersecting()
    pole()
    print('PASS. All ordinary nonexceptional opposite ratios are excluded in three exhaustive direction charts.')
