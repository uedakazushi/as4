#!/usr/bin/env python3
"""Close the ordinary second-ratio boundary on the positive first-parent locus."""
import resource
import signal

import first_I_gdim310_mixed_incidence as src
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric,phases_on_chart,proportional


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    h,p,u,A,C,j=src.B.gens();one,zero=src.O,src.Z
    images=[(h,one),(p,one),(u,one),(zero,one),(C,one),(j,one)]
    units=src.BASE+(j,j-1,j+1)
    S,lift,phase,rows,beta=phases_on_chart(images,units)
    q=original_quadric(10,phase,lift,[(1-h*h*p,h),(h-p,one),(u*u+1,u)])
    assert len(S.gens())==7
    proportional(q,beta**2,list(map(lift,units)))
    images[-1]=(zero,one)
    S,lift,phase,rows,beta=phases_on_chart(images,src.BASE)
    d=S.gens()[-1]
    proportional(rows[6],d*lift(h*C+u),list(map(lift,src.BASE)))
    images[4]=(-u,h)
    original=src.specialize(src.source()[0],images,src.BASE)
    remain,free,pivots=src.eliminate(original[:12],src.BASE)
    assert free==[1] and not remain
    src.check_zero_P(images,free,pivots,src.BASE)
    signal.alarm(0)
    print('PASS second A=0 boundary for every nonexceptional ratio paired with a positive first ratio; reversal also excludes D=0')


if __name__=='__main__':
    verify()
