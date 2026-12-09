"""All remaining points of the nonzero-self, zero-cross Jordan axis."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_mixed_quadratic_axis import axis_coefficients,columns,i,native_mixed,p,u
from verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final import (
    I,check_minor,check_supported_tensor,factors,intersecting_planes,vector,w,z,
)


def verify():
    a=(w-1/w)/2
    b=(w+1/w)/2
    P=-z*a/(z-a)
    value=-z*b/(z-a)
    assert sp.factor(value**2-P**2-(P/z-1)**2)==0
    assert sp.factor((value+P)/(P/z-1)-w)==0
    unit=w**2-2*z*w-1
    units={w,z,z-I,z+I,unit}

    extra=sp.diag(0,1,1,1)
    gram,odd,_,_=native_mixed(extra)
    C=columns(extra,gram,odd,axis_coefficients()).subs({u:z,p:P,i:value},simultaneous=True)
    C=list(map(vector,C.tolist()))
    matrices=intersecting_planes(C,1,vector([z/(z-I),0,0,1]),vector([-I*z/(z+I),1,0,0]))
    plus,minus=w+I,w-I
    block_e=[I*plus,-z*minus/(z-I),I*z*minus/(z-I),-z**2*plus/(z**2+1)]
    block_f=[-I*minus,-I*z*plus/(z+I),z*plus/(z+I),z**2*minus/(z**2+1)]
    det_e=-2*z**2*unit/((z-I)**2*(z+I))
    det_f=2*z**2*unit/((z-I)*(z+I)**2)
    for matrix,ids,block,determinant in [
        (matrices[8],[0,1,12,13],block_e,det_e),(matrices[9],[0,3,4,7],block_f,det_f)]:
        determinant=sp.factor(determinant,extension=I)
        num,den=determinant.as_numer_denom()
        assert num and (factors(num) | factors(den)) <= units
        check_supported_tensor(C,matrix,ids,block,determinant)

    for index,matrix in enumerate(matrices[:4]):
        sign=1 if index%2==0 else -1
        check_minor(matrix,(0,1,3),(0,1,4),units,{w+sign*I})
        check_minor(matrix,(0,1,3),(0,1,5),units,{w-sign*I})
    for matrix in matrices[4:8]:
        check_minor(matrix,(0,1,2),(0,2,3),units,set())
    for matrix,rows,sign in [(matrices[8],(0,1,3,4,5),1),(matrices[9],(0,1,2,4,6),-1)]:
        check_minor(matrix,rows,(0,1,2,3,4),units,{w+sign*I})
        check_minor(matrix,rows,(0,1,2,3,5),units,{w-sign*I})
    check_minor(matrices[10],(0,1,3,4,5),(0,1,2,3,4),units,set())
    check_minor(matrices[11],(0,1,2,4,7),(0,1,2,3,4),units,set())


if __name__=="__main__":
    verify()
    print("PASS: rational axis inverse, two unit determinants, all twelve ranks and all four colons")
