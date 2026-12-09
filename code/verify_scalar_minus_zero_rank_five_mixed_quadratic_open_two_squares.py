"""The full two-square mixed-Jordan chart, including four moving growth sections."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth
from verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final import (
    I,check_supported_tensor,intersecting_planes,minor_value,vector,w,z,
)
from verify_scalar_minus_zero_rank_five_mixed_quadratic_open import (
    P,a,b,columns,d,e,f,g,i,j,lifted,native_mixed,s,t,u,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import product_rows

v=sp.Symbol("v")
domain=GaussianMultivariateFunctionField(w,v,z)
ratio=z*(v+1/v)/2
shift=z*(v-1/v)/2
den=z*(1+w*w)-2*w
base_units=(z,z-1,z+1,v,v-1,v+1,v-I,v+I,z*(v*v+1)-2*v,z*(v*v+1)+2*v)
fiber_units=(den,w-I,w+I,w-v,w+v)


def native_columns():
    factor=sp.factor
    H=factor(ratio**2-1)
    U=factor(shift/H)
    power=factor(z**2/U**2-H)
    param=2*w*shift/den
    imag=z*(1-w*w)/den
    G=factor((ratio**2*(1-z**2)-power*param*U)/(ratio**2*shift))
    F=factor(-U*power/ratio**2)
    E=-ratio*F
    B=factor(2*(E*G-F*imag)/z)
    D=factor(2*(E*imag-F*param-1)/z)
    A=factor(F**2/U+2*(B*E-D*F)/z)
    free={a:A,b:B,j:z,f:F,e:E,d:D,P:param,i:imag,g:G,u:U,t:ratio*U}
    coeffs=lifted(1,free)
    coeffs[s]=U
    extra=sp.diag(0,1,1,1)
    gram,odd,_,_=native_mixed(extra)
    assert factor(shift**2+z**2-ratio**2)==0
    assert factor((z**2+H**2*U**2)-ratio**2)==0
    assert factor(power*param**2*U+ratio**2*shift*(imag**2-1)-2*ratio**2*param)==0
    return columns(extra,gram,odd,coeffs).applyfunc(factor)


def native(matrix):
    return [vector(row,domain) for row in matrix.tolist()]


def unit_minor(matrix,rows,cols,units):
    value=minor_value(matrix,rows,cols,domain)
    assert value
    num,dd=sp.cancel(domain.to_sympy(value),extension=I).as_numer_denom()
    for expr in (num,dd):
        polynomial=sp.Poly(expr,w,v,z,domain=sp.QQ_I)
        for unit in units:
            divisor=sp.Poly(unit,w,v,z,domain=sp.QQ_I)
            while True:
                quotient,remainder=polynomial.div(divisor)
                if remainder:
                    break
                polynomial=quotient
        assert polynomial.total_degree()==0,polynomial


def verify():
    C=native_columns()
    cols=native(C)
    X,Y,b0,b1=([0,1,I,0],[0,1,-I,0],[0,0,1,1],[0,0,-1,1])
    w1=vector([-I*shift/(z+1),I*ratio,0,1],domain)
    w2=vector([-shift/((z-1)*(ratio+1)),1,0,0],domain)
    mats=intersecting_planes(cols,1,w1,w2,domain)
    plus=(w+1)*ratio-v-w/v
    minus=(w-1)*ratio-v+w/v
    block_e=[(z+1)*plus/shift,w+1,minus,shift*(w-1)/(z-1)]
    block_f=[(z-1)*minus/shift,-plus,w-1,-shift*(w+1)/(z+1)]
    check_supported_tensor(cols,mats[8],[0,1,12,13],block_e,2*shift*den/(z*(z-1)),domain)
    check_supported_tensor(cols,mats[9],[0,3,4,7],block_f,2*shift*den/(z*(z+1)),domain)
    units=base_units+fiber_units
    for idx,mat in enumerate(mats[:4]):
        sign=1 if idx%2==0 else -1
        unit_minor(mat,(0,1,3),(0,1,5),units+(w+sign,))
        special=native(C.subs(w,-sign))
        side=product_rows(special,vector(X if idx<2 else Y,domain),idx%2==0)
        unit_minor(side,(0,1,3),(2,3,4),base_units)
    for mat in mats[4:8]:
        unit_minor(mat,(0,1,2),(0,2,3),units)
    for index,(rows,sign) in enumerate([((0,1,3,4,5),1),((0,1,2,4,6),-1)]):
        unit_minor(mats[8+index],rows,(0,1,2,3,5),units+(w+sign,))
        unit_minor(mats[8+index],rows,(1,2,3,4,5),units+(w-sign,))
    unit_minor(mats[10],(0,1,3,4,5),(0,1,2,3,5),units)
    unit_minor(mats[11],(0,1,2,4,7),(0,1,2,3,5),units)
    for root,pt,partner in ((-I,X,None),(I,Y,None),(v,b0,b1),(-v,b1,b0)):
        check_growth(domain,native(C.subs(w,root)),vector(pt,domain),
                     vector(partner,domain) if partner else None)


if __name__=="__main__":
    verify()
    print("PASS: all two-square bases, four growth sections, and the full intersecting-plane filtration")
