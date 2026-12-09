"""The complete j=0 part of the two mixed Jordan quadratic charts when ut is nonzero."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_mixed_quadratic_open import (
    P,a,b,columns,d,e,f,g,i,j,lifted,native_mixed,s,t,u,
)
from verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final import (
    I,check_minor,check_supported_tensor,intersecting_planes,vector,w,z,
)


def verify(eps):
    extra=sp.diag(0,1,1,eps)
    gram,odd,_,_=native_mixed(extra)
    uv=z/(z**2-eps)
    tv=z*uv
    assert sp.factor(tv**2-eps*uv**2-tv)==0
    F=1/z
    free={a:4*F*(F-w)/w+F**2/uv,b:0,j:0,f:F,e:-z*F,d:0,
          P:z**2*w-z,i:-z*w,g:w,u:uv,t:tv}
    coeffs=lifted(eps,free)
    coeffs[s]=eps*uv
    C=list(map(vector,columns(extra,gram,odd,coeffs).tolist()))
    w1=vector([-I*z,I*z,0,1])
    w2=vector([z/(z+eps),1,0,0])
    matrices=intersecting_planes(C,eps,w1,w2)
    check_supported_tensor(C,matrices[8],[0,1,12,13],[1,w*z,z,-w*z**2],-2*w*z**2)
    check_supported_tensor(C,matrices[9],[0,3,4,7],[1,z,-w*z,w*z**2],2*w*z**2)
    units={w,z,z-1,z+1,w*z+w-1,w*z-w-1} if eps else {w,z,w*z-1}
    for idx,matrix in enumerate(matrices[:8]):
        check_minor(matrix,(0,1,3) if idx<4 else (0,1,2),(0,1,2),units,set())
    rows=[(0,1,3,4,5),(0,1,2,4,6),(0,1,3,4,5),(0,1,2,4,7)]
    for idx,(matrix,rr) in enumerate(zip(matrices[8:],rows)):
        last=5 if bool(eps)!=(idx==3) else 4
        check_minor(matrix,rr,(0,1,2,3,last),units,set())


if __name__=="__main__":
    for epsilon in (0,1):
        verify(epsilon)
    print("PASS: twelve unit minors, two unit determinants and four colons on both j=0 charts")
