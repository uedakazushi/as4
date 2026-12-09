#!/usr/bin/env python3
"""Exclude both equal intrinsic ratios from the original two-parent matching rows."""
from functools import reduce

from verify_first_I_strategy292_equal_ratio_quadric import (
    R,n,L,l,s,r,H,k,d,one,zero,qm,units,rows,chart,linear_row,det3,projected_forms,
)


def monic(f):
    return f/f.leading_coefficient() if f else f


def strip(f,gates):
    if f:
        for u in gates:
            while not f%u:
                f//=u
    return monic(f)


def coeffs(f,indices):
    out={}
    for m,v in f.to_dict().items():
        key=tuple(m[j] for j in indices)
        e=list(m)
        for j in indices:
            e[j]=0
        out.setdefault(key,{})[tuple(e)]=v
    return {key:R.from_dict(t) for key,t in out.items()}


def root2(f,degree=None):
    # Old H=a/A, new H=r_2=a/u. Substitute H_old=s H_new/r.
    c=coeffs(f,(5,))
    if degree is None:
        degree=max(m[0] for m in c)
    return sum((w*(s*H)**i*r**(degree-i) for (i,),w in c.items()),zero)


endpoint_gates=(s,r,H,k,d,r-1,H-1,r-s,H*s-1,s-1,s+1,r-H,1-r*H,r-s*H)


def physical_quadrics():
    affine=rows()
    matrix=[linear_row(strip(affine[i]%qm,units)) for i in (0,1,3)]
    vector=[(-1)**j*(det3([row[:j]+row[j+1:] for row in matrix])%qm) for j in range(4)]
    degree=max(q.degrees()[5] for q in vector)
    vector=[root2(q,degree) for q in vector]
    common=reduce(lambda a,b:a.gcd(b),vector)
    assert strip(common,endpoint_gates)==one
    u0,u1,u2,den=[q//common for q in vector]
    D=r*(r-1)-H*(H-1)*d**3
    assert strip(den,endpoint_gates)==monic(D)
    native=projected_forms()
    output=[]
    for i in (1,5):
        f=root2(strip(chart(native[i]),units)%qm)
        bag=coeffs(f,(0,1,2))
        degree=max(sum(m) for m in bag)
        f=sum((w*u0**a*u1**b*u2**c*den**(degree-a-b-c) for (a,b,c),w in bag.items()),zero)
        output.append(strip(f%qm,endpoint_gates))
    return output


def involution_parts(f):
    # In the intermediate ring r=a, H=b, s=tau, d=v.
    degree_a=max(m[4]+m[7] for m in f.monoms())
    degree_b=f.degrees()[5]
    degree_t=f.degrees()[3]
    result=zero
    for (_,_,_,t,a,b,K,j),value in f.to_dict().items():
        result+=(value*(s+1)**t*(1-s)**(degree_t-t)*(r+1)**a*(r-1)**(degree_a-a-j)
                 *(H+1)**b*(H-1)**(degree_b-b+j)*k**K*d**j)
    result=strip(result,(s-1,s+1,r-1,r+1,H-1,H+1,H-r,H+r,d))
    # Set A=a+b, w=(a-b)/A, t=tau/A; n below represents U=A^2.
    data={}
    for (_,_,_,t,a,b,K,j),value in result.to_dict().items():
        key=(a+b+t,t,K,j)
        data[key]=data.get(key,zero)+value*(1+H)**a*(1-H)**b/2**(a+b)
    out=[]
    for parity in (0,1):
        q=sum((w*n**(m//2)*s**t*k**K*d**j for (m,t,K,j),w in data.items() if m%2==parity),zero)
        out.append(strip(q,(n,H,d,k,k-1,k+1)))
    return out


def main():
    q0,q1=physical_quadrics()
    eq,odd=involution_parts(q0)
    ev,_=involution_parts(q1)
    assert strip((odd.compose(n,L,l,s,r,H,k,one))%qm,(n,H,k,k+1))==one
    z=H*(d*d+1)-d*d+1
    assert strip(eq,(d-1,))==monic(2*k*(d-1)**2*s-(k-2)*z)
    coeff=coeffs(ev,(3,))
    degree=max(i for i, in coeff)
    numerator,denominator=(k-2)*z,2*k*(d-1)**2
    value=sum((q*numerator**j*denominator**(degree-j) for (j,),q in coeff.items()),zero)%qm
    invariant=n*((H-1)**2*d**3-(H+1)**2)-4*(d**3-1)
    impossible=(k-3)*n*z*z+(28*k+12)*(d-1)**4
    gates=(n,H,d,d-1,k,k-1,k+1)
    assert strip(value,gates)==strip((invariant*impossible)%qm,gates)
    assert (4*k*k*(k-3)+(28*k+12)*(k-2)**2)%qm==0
    assert (28*k+12).gcd(qm).is_constant()
    print('PASS. The remaining two equal intrinsic ratios lead to a product of two physical units equal to zero.')


if __name__=='__main__':
    main()
