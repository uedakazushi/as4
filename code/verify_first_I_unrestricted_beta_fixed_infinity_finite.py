"""Exclude the unique possible line at the fixed infinity point over L=0."""
from math import prod

import verify_first_I_unrestricted_beta_phase_infinity as infinity

B = infinity.B
n,s,r,h,k = B.gens()
ZERO = B.constant(0)
ONE = B.constant(1)
UNITS = infinity.cubic.PARENT_UNITS + (s-r, n*r-r**2-r-1)
PHASE = [(0,0,0,2),(0,0,1,1),(0,1,0,1),(0,1,1,0),(0,2,0,0),
         (1,0,0,1),(1,0,1,0),(1,1,0,0),(2,0,0,0)]
DIRECTION = [2*(s+1),2*(1-s)*(s+1),-n*(s+1)-2*s,ZERO]


def clean(row):
    return infinity.cubic.primitive(row,UNITS)


def evaluate(row, point):
    return sum((q*prod(x**a for x,a in zip(point,e)) for e,q in zip(PHASE,row)),ZERO)


def jacobian(rows):
    result = []
    for row in rows:
        assert not evaluate(row,DIRECTION)
        linear = [ZERO]*3
        for powers, q in zip(PHASE,row):
            for i,j in enumerate((0,2,3)):
                if powers[j]:
                    term = prod(x**(a-int(index==j)) for index,(x,a) in enumerate(zip(DIRECTION,powers)))
                    linear[i] += q*powers[j]*term
        result.append(clean(linear))
    return result


def minor(matrix,ids):
    a,b,c = [matrix[i] for i in ids]
    det = a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    return clean([det])[0]


def main():
    rows = [[q.compose(n,s,r,-1-r,k) for q in row] for row in infinity.matrix()]
    linear = jacobian(rows)
    assert minor(linear,(3,4,10)) == k*(s-r*r)
    assert minor(linear,(0,1,10)) == k*(s*r+s-2*r*r)
    zero_k = [[q.compose(n,s,r,h,ZERO) for q in row] for row in linear]
    num0, den0 = -(2*s+r+1)/2, s*s-1
    num2 = (3*n*s*s-3*n*s*r+n*s-2*n*r*r+n*r-2*s*s*r+s*s+4*s*r*r+2*s*r-3*r*r-2)/4
    den2 = (s*s-1)*(s-r)
    assert all(not (a*num0*den2+b*num2*den0+c*den0*den2) for a,b,c in zero_k)
    point = [num0*den2,ZERO,num2*den0,den0*den2]
    equations = [clean([evaluate([q.compose(n,s,r,h,ZERO) for q in rows[i]],point)])[0] for i in (1,2)]
    a,b = equations
    assert 2*s*s*a == n*2*s**3-n*s*s*r-3*s**4+2*s**3*r-2*s**3+s*s*r-s*s
    assert b == n*s*s-2*s**3+s*s*r-s*s-r
    assert 2*s*s*a-(2*s-r)*b == (r-s)**2*(s*s-1)
    print("PASS fixed L infinity point, all parent phase fibers finite, lengths at most 6 and 5 for k=0.")


if __name__ == "__main__":
    main()
