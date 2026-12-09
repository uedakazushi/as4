#!/usr/bin/env python3
"""Force the two unrestricted ratio correspondences to coincide outside reciprocal parents."""
from verify_first_I_strategy294_mobius_parent_chart import (
    R,s,r,H,k,parent_vector,equations,
)


def main():
    vector=parent_vector()
    f0,_,f2=equations(vector)
    crossing=k*k-2*k+3
    gate=4*s*k*(k+1)*(r-H)*(s*H-r)
    assert (s*H+r)*f0-f2+gate*crossing*vector[3]==0
    numerator=(k+1)-(2-k)*(k-1)
    assert numerator==crossing
    print("PASS. On Aa!=1 all physical Mobius ratios satisfy k^2-2k+3=0 and j=2-k.")


if __name__=="__main__":
    main()
