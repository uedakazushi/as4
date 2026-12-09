"""Complete the exceptional primitive-fourth-root surface by a Koszul filtration."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    a,b,beta,c,check_dimension,d,g,gamma,i,l,m,native_columns,p,t,u,
)
from verify_scalar_minus_zero_rank_five_complement_three_fourth import (
    A,D,I,off,special_charts,special_matrix,support,u0,
)
from verify_scalar_minus_zero_rank_five_complement_three_koszul import (
    certificate,p as pd,prescribed_minor,q as qd,x,y,
)

h = sp.Symbol("h")
delta = sp.expand(A*(h+1)**2+1-I)


def columns(aa,hh,parameters):
    S = special_matrix().subs(special_charts()[0],simultaneous=True)
    S = S.subs({A:aa,D:aa*hh},simultaneous=True).applyfunc(lambda e:sp.cancel(e,extension=I))
    values = {**support,a:S[0,0],b:S[0,1],c:S[0,2],d:S[0,3],g:S[1,1],
              i:S[1,3],l:S[2,2],m:S[2,3],p:S[3,3],u:u0,t:1/u0,beta:-4*I,gamma:0}
    C = native_columns(off,-4*I,0,I,values,parameters)
    return C.applyfunc(lambda e:sp.factor(e,extension=I))


def unit(value):
    num,den = sp.fraction(sp.cancel(value,extension=I))
    assert num!=0
    for part in (num,den):
        assert all(f in (A,h,delta) for f,_ in sp.factor_list(part,A,h,extension=I)[1]),value


def good_surface():
    # Keep the same generic basis of six native columns for all lower bounds.
    C = columns(A,h,[A,D])
    w1 = (-1+I)*x+qd
    w2 = (-1+I)*(x+y)+pd
    points,planes,blocks = certificate(C,sp.S.Zero,w1,w2,(qd,pd))
    # The final two point products duplicate the preceding pair at d=0.
    witnesses = [
        ((1,2,3),(0,1,2)),((1,2,3),(3,4,5)),
        ((0,2,3),(1,2,3)),((0,2,3),(0,1,5)),
        ((0,1,2),(0,4,5)),((0,1,2),(0,2,3)),
        ((1,2,3,4,6),(0,1,2,3,4)),((0,1,3,4,5),(0,1,3,4,5)),
        ((0,2,3,4,5),(1,2,3,4,5)),((0,1,2,6,7),(0,2,3,4,5)),
    ]
    for N,(rows,cols) in zip(points[:6]+planes,witnesses,strict=True):
        unit(prescribed_minor(N,rows,cols))
    for block in blocks:
        for entry in block:
            unit(sp.fraction(sp.cancel(entry,extension=I))[1])
        unit(block.det())


def bad_curves():
    aa = -(1-I)/(h+1)**2
    check_dimension(columns(aa,h,[h]),GaussianMultivariateFunctionField(h),4,37)
    check_dimension(columns(A,0,[A]),GaussianMultivariateFunctionField(A),7,121)


if __name__=="__main__":
    good_surface()
    bad_curves()
    print("PASS: every point of the primitive fourth-root three-entry surface is classified")
