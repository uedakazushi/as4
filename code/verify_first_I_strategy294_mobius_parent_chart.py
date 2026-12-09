#!/usr/bin/env python3
"""Recover both parent planes over the entire Mobius ratio branch with Aa!=1."""
from collections import defaultdict
from functools import reduce

from verify_first_I_strategy292_equal_ratio_quadric import (
    Q,R,n,L,l,s,r,H,k,d,one,zero,qm,chart,linear_row,det3,projected_forms,reciprocal,
)
from verify_first_I_strategy293_equal_ratios_empty import coeffs,monic,strip,root2


old_units=(s,r,H,k,d,s-1,s+1,H-1,k-1,k+1,k*k+2*k-1)
endpoint_units=(s,r,H,k,d,k+1,k-1,k*k+2*k-1,r-1,H-1,r-s,H*s-1,
                s-1,s+1,r-H,1-r*H,r-s*H)


def mobius(pair):
    # j=(k+1)/(k-1). The two columns must use a common power of k-1 and of u.
    degree=max(m[-1] for q in pair for m in q.monoms())
    groups=defaultdict(dict)
    for side,q in enumerate(pair):
        for (n,U,A,C,K,a,c,J),value in q.to_dict().items():
            m=n,C,c,U-A-C-a-c,A+a,a,K,side
            bag=groups[J]
            bag[m]=bag.get(m,0)+value
    low=min(m[3] for bag in groups.values() for m,v in bag.items() if v)
    out=zero
    for J,bag in groups.items():
        assert all((m[3]-low)%2==0 for m,v in bag.items() if v)
        val=R.from_dict({(a,b,c,(u-low)//2,r,H,k,d):v for (a,b,c,u,r,H,k,d),v in bag.items() if v})
        out+=val*(k+1)**J*(k-1)**(degree-J)
    return strip(out,old_units)


def parent_vector():
    m,U,A,C,K,a,c,J=Q.gens()
    ee=m*U*A-m*A*A+(U*U-1)*A*C+U*A**3-1
    bb=m*U*U*A*a-m*U*A-U*U*A*C+(U*U-1)*A*c+U*U*C*a+U*U-U*A*A*a
    first=mobius((2*U*U*K*ee,(K*K-1)*bb))
    second=mobius((U*U*(J*J-1)*reciprocal(bb,2),2*J*reciprocal(ee,2)))
    E=n*r*(s-r)+(s-1)*r*L+r**3-s
    M=n*r-r*r-r-1
    C=k*k-1
    g=C*s*(r-1)*M*(1-H)*(d*(1-H)+s-1)+E*(s-H)*(C*d*(1-H)+qm*(s-1))
    matrix=[linear_row(q) for q in (first,second,strip(g,old_units))]
    vec=[(-1)**j*det3([t[:j]+t[j+1:] for t in matrix]) for j in range(4)]
    degree=max(t.degrees()[5] for t in vec)
    vec=[root2(t,degree) for t in vec]
    common=reduce(lambda a,b:a.gcd(b),vec)
    assert strip(common,endpoint_units)==one
    vec=[f//common for f in vec]
    bordered=r*vec[0]-(r*r+r+1)*vec[3]
    gate=C*d*(r-s*H)+qm*r*(s-1)
    assert strip(bordered,endpoint_units)==monic(gate)
    return vec


def equations(vector):
    output=[]
    for i,q in enumerate(projected_forms()):
        if i not in (1,3,4,5):
            continue
        parent=root2(mobius(q))
        groups=coeffs(parent,(0,1,2))
        degree=max(sum(m) for m in groups)
        val=sum((w*vector[0]**a*vector[1]**b*vector[2]**c*vector[3]**(degree-a-b-c)
                 for (a,b,c),w in groups.items()),zero)
        row=strip(val,endpoint_units)
        if row not in output:
            output.append(row)
    return output


def main():
    eqs=equations(parent_vector())
    assert len(eqs)==3 and [q.degrees()[3] for q in eqs]==[3,5,4]
    print('PASS. Outside Aa=1 the Mobius pair has unique n,uC,uc and three residual matching forms.')


if __name__=='__main__':
    main()
