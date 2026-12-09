#!/usr/bin/env python3
"""Normalize the moving boundary ghost with x1 fixed over the entire J cover."""
from itertools import permutations
from math import prod

from verify_first_I_gdim280_unrestricted_parent import COVER,source_matrix
from verify_first_I_gdim280_parent_dimension import jet_source,primitive


def verify():
    t,u,A,k = COVER.gens()
    s = u**2
    rows = jet_source(source_matrix(),'J')
    zero = COVER.constant(0)
    kernel = []
    for drop in range(4):
        columns = [j for j in range(4) if j!=drop]
        terms = []
        for order in permutations(range(3)):
            parity = sum(a>b for i,a in enumerate(order) for b in order[i+1:])
            terms.append((-1)**(drop+parity)*prod(rows[i][columns[j]] for i,j in zip((0,1,10),order)))
        kernel.append(sum(terms,zero))
    kernel,_ = primitive(kernel)
    assert all(not sum((p*q for p,q in zip(row,kernel)),zero) for row in rows)
    x0,x1,x2 = 2*t*(t*s+1),2*t**2*(1-s**2),-2*t**3*s-3*t**2*s-t-2
    shifted = [-kernel[0]*x0,kernel[1]*x1-kernel[0]*x2,kernel[2]*x1,kernel[3]*x1]
    shifted,common = primitive(shifted)
    assert common and [len(q) for q in shifted] == [12,37,8,8]
    for d1,d2,db,dc in rows:
        # Euler's identity gives x0*d0 = -x1*d1-x2*d2 on the ghost.
        derivatives = [-x1*d1-x2*d2,x0*d2,x0*db,x0*dc]
        assert not sum((q*v for q,v in zip(derivatives,shifted)),zero)
    assert shifted[3] == 4096*k*(u*A-1)*(t*u-A)*(t*u*A-1)
    print("PASS. The J ghost has a transverse jet at every admissible physical parent, including t=-1/u².")


if __name__ == "__main__":
    verify()
