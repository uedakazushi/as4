#!/usr/bin/env python3
"""The transverse +i/ij parent pair on the ordinary A,D chart is empty."""
import resource
import signal

import first_I_gdim310_mixed_incidence as source
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric,phases_on_chart,proportional


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    h,p,u,A,C,j=source.B.gens();one=source.O
    units=source.BASE+(A,h-u*A,j,j-1,j+1)
    S,lift,phase,_,beta=phases_on_chart([(v,one)for v in source.B.gens()],units)
    q=original_quadric(10,phase,lift,[(1-h*h*p,h),(h-p,one),(u*u+1,u)])
    d=S.gens()[-1]
    proportional(q,d*beta*lift(h*h*A+h*C+u),list(map(lift,units)))
    signal.alarm(0)
    print('PASS transverse j(j²−1)A(h−uA) ≠ 0: original Q10 equals first pairing times second pairing times the excluded section up to a unit')


if __name__=='__main__':
    verify()
