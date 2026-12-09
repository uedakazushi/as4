#!/usr/bin/env python3
"""The admissible cubic sheets of two negative first-form parents are incompatible."""
import resource
import signal

from first_I_gdim310_mixed_incidence import BASE,O,h,p,u
from first_I_gdim315_negative_joint import negative_chart
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric,proportional
from verify_first_I_opposite_parent_curve import conic


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    s=u*u;X=h**3;Y=h*h*p
    units=BASE+(p,h-p,h*s-p,h*h*p*s-1,h*p*p-s)
    xy=[(h*h*p*p+h+p,h*p),(h*h*p+h*p*p+1,h*p),(s+1,u)]
    images=[(h,O),(-h*p*p-1,h*p),(u,O),(p,u),(-p**3-s,p*u),(-O,O)]
    S,lift,phase,rows,beta=negative_chart(images,units)
    d=S.gens()[-1]
    proportional(original_quadric(10,phase,lift,xy),d*d,list(map(lift,units)))
    units=BASE+(X*s*s+Y*s+1,X+Y*s+s*s)
    xy=[(1-Y,h),(h-p,O),(s+1,u)]
    images=[(h,O),(p,O),(u,O),(h,u),(-X-s,h*u),(-O,O)]
    S,lift,phase,rows,beta=negative_chart(images,units)
    d=S.gens()[-1]
    proportional(original_quadric(10,phase,lift,xy),d*d*lift(X*s+Y*s+s*s-s+1),list(map(lift,units)))
    numerator,denominator=-X*s-s*s+s-1,h*h*s
    images[1]=(numerator,denominator)
    xy=[(denominator-h*h*numerator,h*denominator),(h*denominator-numerator,denominator),(s+1,u)]
    units=BASE+(X-1,)
    S,lift,phase,rows,beta=negative_chart(images,units)
    d=S.gens()[-1];Q=X*s+s*s-3*s+1;R=(s+1)*(3*X*s+4*s*s-11*s+4)
    for index,target in [(3,Q),(4,R)]:
        proportional(original_quadric(index,phase,lift,xy),d*d*lift(target),list(map(lift,units)))
    assert R-3*(s+1)*Q==(s+1)*(s-1)**2
    assert conic(5,-2,-1)==-160
    signal.alarm(0)
    print('PASS two negative intrinsic ratios on all first-form coefficients, distinct and coinciding cubic roots, including s = −1')


if __name__=='__main__':
    verify()
