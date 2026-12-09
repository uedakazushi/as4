"""Certify ranks and colons on both u=0 mixed Jordan charts over all closed points."""
from functools import lru_cache
import sympy as sp
from flint import fmpq

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary import (
    boundary_coefficients,columns,h,i,k,native_mixed,t,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_two_even_secant_twisted_cubic_growth import advance

I=sp.I
w,z=sp.symbols("w z")
field=GaussianMultivariateFunctionField(w,z)


def vector(row,domain=field):
    return [domain.from_sympy(sp.sympify(a)) for a in row]


def factors(value):
    return {sp.Poly(f,w,z,domain=sp.QQ_I).monic().as_expr()
            for f,power in sp.factor_list(value,extension=I)[1]}


def minor_value(matrix,rows,cols,domain=field):
    @lru_cache(None)
    def minor(rr,cc):
        if len(rr)==1:
            return matrix[rr[0]][cc[0]]
        return sum(((-1)**idx*matrix[rr[0]][j]*minor(rr[1:],cc[:idx]+cc[idx+1:])
                    for idx,j in enumerate(cc) if matrix[rr[0]][j]),domain.zero)
    return minor(rows,cols)


def check_minor(matrix,rows,cols,units,expected):
    value=minor_value(matrix,rows,cols)
    assert value
    num,den=sp.cancel(field.to_sympy(value),extension=I).as_numer_denom()
    assert factors(den)<=units and factors(num)-units==expected


def intersecting_planes(C,eps,w1,w2,domain=field):
    x,y,b,bp,p=[vector(pt,domain) for pt in ([0,1,I,0],[0,1,-I,0],[0,0,eps,1],[0,0,-eps,1],[0,0,1,0])]
    planes=((x,y),(b,p),(y,w1),(b,w2))
    matrices=[]
    for pt,partner in ((x,x),(y,y),(b,bp),(bp,b)):
        for left in (True,False):
            rows=product_rows(C,pt,left)
            assert all(not dot(partner,col) for col in zip(*rows))
            matrices.append(rows)
    for pt,other in planes:
        rows=product_rows(C,pt)+product_rows(C,other)
        assert rank(rows,domain)==5
        matrices.append(rows)
    for src,extra,plane in ((x,y,planes[2]),(y,w1,planes[1]),(b,p,planes[3]),(b,w2,planes[0])):
        rows=product_rows(C,extra)
        assert rank(product_rows(C,src)+[[dot(v,col) for col in zip(*rows)] for v in plane],domain)==3

    return matrices


def check_supported_tensor(C,matrix,ids,block,det,domain=field):
    assert sp.factor(block[0]*block[3]-block[1]*block[2]-det)==0
    rel,=nullspace(matrix,domain)
    tensor=[dot(row,rel) for row in C]
    target=[domain.zero]*16
    for idx,val in zip(ids,vector(block,domain)):
        target[idx]=val
    assert tensor[0] and all(a*target[0]==b*tensor[0] for a,b in zip(tensor,target))


def verify(eps):
    extra=sp.diag(0,1,1,eps)
    gram,odd,_,_=native_mixed(extra)
    T,K=((z+1/z)/2,(z-1/z)/(2*I)) if eps else (1,1)
    substitution={k:K,t:T,h:(w-1/w)/(2*I),i:(w+1/w)/2}
    original=columns(extra,gram,odd,boundary_coefficients())
    # The separate minors trade places at w=I, where one normalized tensor has a pole.
    sample=original.subs({h:1,i:0,k:sp.Rational(3,5) if eps else 1,
                          t:sp.Rational(4,5) if eps else 1})
    relations=[{divmod(n,4):fmpq(str(sample[n,j])) for n in range(16) if sample[n,j]}
               for j in range(6)]
    dims=[1,4]
    coordinates=[{idx:fmpq(1)} for idx in range(4)]
    for degree in range(2,7):
        dimension,coordinates=advance(dims[-1],dims[-2],coordinates,relations)
        dims.append(dimension)
    assert dims==[1,4,10,20,35,56,84]
    C=original.subs(substitution,simultaneous=True)
    C=list(map(vector,C.tolist()))
    w1=vector([-(z*z+1)/(z*z-1),2*z/(z*z-1),0,1] if eps else [I,-I,0,1])
    w2=vector([I*(z-I)/(z+I),1,0,0] if eps else [1,1,0,0])
    matrices=intersecting_planes(C,eps,w1,w2)
    theta=-I*(z*z-1)/(z*z+1) if eps else 1
    plus,minus=w+I,w-I
    for matrix,ids,block,det in [
        (matrices[8],[0,1,12,13],[theta*minus,I*theta*plus,I*plus,-minus],4*I*w*theta),
        (matrices[9],[0,3,4,7],[-theta*plus,-I*minus,-I*theta*minus,plus],-4*I*w*theta)]:
        check_supported_tensor(C,matrix,ids,block,det)

    units={w,z,z-1,z+1,z-I,z+I,w+z,w*z+1} if eps else {w,w+1}
    for idx,mat in enumerate(matrices[:4]):
        rows=(0,1,3)
        if eps:
            sign=1 if idx%2 else -1
            check_minor(mat,rows,(0,1,4),units,{w+sign*I})
            check_minor(mat,rows,(0,1,5),units,{w-sign*I})
        else:
            check_minor(mat,rows,(2,3,4),units,set())
    for mat in matrices[4:8]:
        check_minor(mat,(0,1,2),(0,2,3),units,set())
    for mat,rows,sign in [(matrices[8],(0,1,3,4,5),-1),(matrices[9],(0,1,2,4,6),1)]:
        check_minor(mat,rows,(0,1,2,3,4),units,{w+sign*I})
        check_minor(mat,rows,(0,1,2,3,5),units,{w-sign*I})
    check_minor(matrices[10],(0,1,3,4,5),(0,1,2,4,5) if eps else (0,1,2,3,4),units,set())
    check_minor(matrices[11],(0,1,2,4,7),(0,1,2,3,4) if eps else (0,1,2,3,5),units,set())


if __name__=="__main__":
    for epsilon in (0,1):
        verify(epsilon)
    print("PASS: exact ranks on both mixed Jordan boundary charts and colons for intersecting planes")
