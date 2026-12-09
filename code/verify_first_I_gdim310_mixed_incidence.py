#!/usr/bin/env python3
"""Exclude intersecting nonzero mixed ratios and transverse exceptional sections of first form I."""
import resource
import signal

from first_I_gdim310_mixed_incidence import A,BASE,C,O,Z,check_zero_P,eliminate,h,j,normal,p,ratio_is_unit,source,specialize,strip,u


def multiple_of_row(row,reference,factor,units):
    i=next(i for i,v in enumerate(reference) if v)
    q,r=divmod(row[i],reference[i]*factor)
    assert not r and q and strip([q],units)[0].is_constant()
    assert row==[q*factor*v for v in reference]


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    raw,_=source();base=BASE+(j-1,j+1)
    maps=[(h,O),(p,O),(u,O),(A,O),(C,O),(j,O)]
    # The same slope A=h/u is exactly the intersection of the two moving planes.
    slope=list(maps);slope[3]=(h,u)
    rows=specialize(raw,slope,base); remain,free,pivots=eliminate(rows[:12],base)
    assert free==[2,4] and all(not f for r in (remain[3],remain[4]) for i,f in enumerate(r) if i not in (2,6))
    det=remain[3][2]*remain[4][6]-remain[3][6]*remain[4][2]
    assert ratio_is_unit(det,j*(h**3+h*u*C+u*u)**2,base)
    first=list(slope);first[4]=(-h**3-u*u,h*u)
    rows=specialize(raw,first,base);remain,free,pivots=eliminate(rows[:12],base)
    multiple_of_row(remain[3],normal(rows[-1],pivots,base),h**3+h*h*p*u*u+u**4,base)
    closed=list(first); closed[1]=(-h**3-u**4,h*h*u*u)
    rows=specialize(raw,closed,base);remain,free,pivots=eliminate(rows[:12],base)
    assert not remain and free==[3,4]
    check_zero_P(closed,free,pivots,base)
    # The transverse chart with A!=0 and h^2 A+h C+u=0.
    transverse=base+(A,h-u*A)
    graph=list(maps);graph[4]=(-h*h*A-u,h)
    rows=specialize(raw,graph,transverse);remain,free,pivots=eliminate(rows[:12],transverse)
    multiple_of_row(remain[6],normal(rows[-1],pivots,transverse),j*(h*p*u*A+h*A*A+u*u),transverse)
    # p in the using ring now denotes the second candidate cubic root A/u.
    cubic=[(h,O),(-h*p*p-1,h*p),(u,O),(u*p,O),(-u*(h*h*p+1),h),(j,O)]
    old_units=base+(p,h-p*u*u)
    rows=specialize(raw,cubic,old_units);remain,free,pivots=eliminate(rows[:12],old_units)
    check_zero_P(cubic,free,pivots,old_units)
    # At j=0 the generic transverse chart already forces the same graph.
    nilratio=list(maps);nilratio[-1]=(Z,O)
    rows=specialize(raw,nilratio,transverse);remain,_,_=eliminate(rows[:12],transverse)
    assert not any(remain[6][:6]); assert ratio_is_unit(remain[6][6],h*h*A+h*C+u,transverse)
    graph[-1]=(Z,O)
    rows=specialize(raw,graph,transverse);remain,free,pivots=eliminate(rows[:12],transverse)
    R,S=remain[1],remain[8]
    m,n=strip([R[4]/(h*u+A),S[4]/(h*u-A)],transverse)
    combination=strip([n*r+m*s for r,s in zip(R,S)],transverse)
    assert strip([combination[4]],transverse)[0].is_constant()
    final,_,extra=eliminate(list(remain.values())+[combination],transverse)
    assert not final and [i for i,row in extra]==[4]
    check_zero_P(graph,[i for i in free if i!=4],pivots+extra,transverse)
    signal.alarm(0)
    print('PASS positive first parent, nonexceptional second ratio: intersecting nonzero ratios excluded; transverse j=0 and h^2 A+h C+u=0 excluded')


if __name__=='__main__':
    verify()
