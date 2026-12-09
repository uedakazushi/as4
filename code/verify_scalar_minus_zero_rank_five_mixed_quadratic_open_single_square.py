"""Certify the nonzero-j single-square chart on its full projective conic."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_mixed_quadratic_open import (
    P,a,b,columns,d,e,f,g,i,j,lifted,native_mixed,t,u,
)
from verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final import (
    I,check_minor,check_supported_tensor,field,intersecting_planes,vector,w,z,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth


def verify():
    extra=sp.diag(0,1,1,0)
    gram,odd,_,_=native_mixed(extra)
    den=z*(1+w*w)-2*w
    param=2*w/den
    imag=z*(1-w*w)/den
    assert sp.factor(imag**2-(1+param)**2+(z*param)**2)==0
    assert sp.factor(z*param/(1+param+imag)-w)==0
    F=1-z**2
    G=F*(param+1)
    B=-2*F*(G+imag)/z
    D=-2*(F*(imag+param)+1)/z
    A=F**2-2*F*(B+D)/z
    free={a:A,b:B,j:z,f:F,e:-F,d:D,P:param,i:imag,g:G,u:1,t:1}
    C=columns(extra,gram,odd,lifted(0,free)).applyfunc(sp.factor)
    native=list(map(vector,C.tolist()))
    mats=intersecting_planes(native,0,vector([-I/(z+1),I,0,1]),vector([-1/(z-1),1,0,0]))
    plus=z*w+z-2
    minus=z*w-z-2
    block_e=[(z+1)*plus/z,w+1,minus/z,(w-1)/(z-1)]
    block_f=[-(z-1)*minus/z,plus/z,-(w-1),(w+1)/(z+1)]
    for matrix,ids,block,det in [(mats[8],[0,1,12,13],block_e,2*den/(z*(z-1))),
                                 (mats[9],[0,3,4,7],block_f,2*den/(z*(z+1)))]:
        check_supported_tensor(native,matrix,ids,block,det)
    units={z,z-1,z+1,sp.expand(den),w-I,w+I}
    for matrix in mats[:4]:
        check_minor(matrix,(0,1,3),(2,3,4),units,set())
    for matrix in mats[4:8]:
        check_minor(matrix,(0,1,2),(0,2,3),units,set())
    for idx,(rows,first,second,sign) in enumerate([
        ((0,1,3,4,5),(0,1,2,3,5),(1,2,3,4,5),1),
        ((0,1,2,4,6),(0,1,2,3,5),(1,2,3,4,5),-1)]):
        check_minor(mats[8+idx],rows,first,units,{w+sign})
        check_minor(mats[8+idx],rows,second,units,{w-sign})
    check_minor(mats[10],(0,1,3,4,5),(0,1,2,3,5),units,set())
    check_minor(mats[11],(0,1,2,4,7),(0,1,2,3,5),units,set())
    for root,point in [(-I,[0,1,I,0]),(I,[0,1,-I,0])]:
        check_growth(field,list(map(vector,C.subs(w,root).tolist())),vector(point))
    infinity=C.applyfunc(lambda entry:sp.cancel(entry.subs(w,1/w)).subs(w,0))
    assert not infinity.has(sp.zoo,sp.nan)
    check_growth(field,list(map(vector,infinity.tolist())),vector([0,0,0,1]))


if __name__=="__main__":
    verify()
    print("PASS: entire single-square projective conic, exactly three growth points in every fiber")
