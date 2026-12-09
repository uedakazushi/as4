#!/usr/bin/env python3
"""The only ordinary partner of a negative parent is 3i, or has one prescribed slope."""
import resource
import signal

import first_I_gdim310_mixed_incidence as native
from first_I_gdim315_negative_joint import negative_chart
from first_I_gdim316_negative_reduction import (
    A,C,J,T,X,Y,Z,gate,h,j,linear_forms,monic,one,p,params,r,s,s0,three_det,u,zero,
)
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric,proportional


def chart(images,units):
    S,lift,phase,rows,beta=negative_chart(images,units)
    return S.gens()[-1],lift,original_quadric(10,phase,lift,params),rows,beta


def check_axes_and_zero():
    maps=[(h,one),(p,one),(u,one),(A,one),(C,one),(zero,one)]
    units=native.BASE+(gate,A,A-h*u)
    d,lp,q,rows,beta=chart(maps,units)
    L=h*h*u**3*A+h*u*C+1
    proportional(rows[0],d*lp(L),list(map(lp,units)))
    maps[4]=(-h*h*u**3*A-1,h*u)
    d,lp,q,rows,beta=chart(maps,units)
    proportional(q,d*d,list(map(lp,units)))
    maps[3]=(zero,one);maps[4]=(C,one)
    units=native.BASE+(gate,)
    d,lp,q,rows,beta=chart(maps,units)
    proportional(rows[0],d*lp(h*u*C+1),list(map(lp,units)))
    maps[4]=(-one,h*u)
    d,lp,q,rows,beta=chart(maps,units)
    proportional(rows[2],d,list(map(lp,units)))
    maps[4]=(C,one);maps[-1]=(j,one)
    units=native.BASE+(gate,j,j-1,j+1)
    d,lp,q,rows,beta=chart(maps,units);g=list(map(lp,units))
    proportional(beta,d*lp(h*u*C+1),g)
    residual=monic(q/(d*d),g)-monic(rows[0]/d,g)
    proportional(residual,lp((j-3)*(h*u*C+1)**2),g)


def check_ordinary():
    fs=linear_forms();matrix=[]
    for f in [fs[0],fs[1],fs[3]]:
        a,b,c=[f.derivative(i) for i in (4,5,6)]
        d=a*X+b*Y+c*Z-f
        assert max(sum(m[4:7]) for m in f.to_dict())==1 and not f.degrees()[7]
        matrix.append([a,b,c,d])
    D=three_det(matrix,(0,1,2));N=three_det(matrix,(3,1,2));M=three_det(matrix,(0,3,2))
    assert N*s*s+M*s+D==0
    proportional(D,(J-3)*(J+2*T-1),(s,r,r-1,s-1,T,J,J-1,J+1))


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    check_axes_and_zero();check_ordinary()
    signal.alarm(0)
    print('PASS negative first: no zero partner, axis ratio 3i, ordinary Cramer restriction (j−3)(j+2T−1)=0 and native pairing normalization')


if __name__=='__main__':
    verify()
