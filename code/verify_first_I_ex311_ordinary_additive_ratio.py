"""The two ordinary intrinsic ratios add to 2 on the transverse all-coefficient chart."""
from functools import cache,reduce
from math import prod
from first_I_ex311_ordinary_joint import (A,C,J,R,TWELVE,UNITS,AXES,O,Z,a,c,d,j,k,u,x,y,
    determinant,joint_phases,linear,normalize,original,quadric,transform)


def verify():
    residual,theta=joint_phases(); q=quadric(10); qj=transform(q,J)
    forms=[residual[10],residual[15],residual[19],q]
    mat=[linear(row) for row in forms]
    minors=[(-1)**i*determinant([r[:i]+r[i+1:] for r in mat]) for i in range(5)]
    common=reduce(lambda a,b:a.gcd(b),minors)
    F=k+j-2; E=A*(j-1)+a*d*(k-1)
    assert normalize(common)==normalize(F*E)
    V=(u*u*A+u*A*A*a*a+a, u*u*A*A*a+u+A*a*a, -u*A-A*A*a*a, -u*u*A*A*a*a-u*a, u*A*a)
    assert all(minors[i]*V[4]==minors[4]*V[i] for i in range(4))
    def graph(pol,degree):
        if pol:assert max(sum(m[i] for i in AXES) for m in pol.monoms())<=degree
        return sum((co*V[4]**(degree-sum(m[i] for i in AXES))*
                    prod((V[AXES.index(i)] if i in AXES else R.gens()[i])**n for i,n in enumerate(m) if n)
                    for m,co in pol.to_dict().items()),Z)
    assert all(not graph(row,1) for row in forms+[qj])
    phases=[graph(v,2) for v in theta[:12]]
    gcd=reduce(lambda a,b:a.gcd(b),phases)
    assert normalize(gcd)==O
    phases=[v/gcd for v in phases]
    _,kernel=original()
    matrix={ix:sum((graph(co,2)*z for co,z in zip(row,phases)),Z) for ix,row in zip(TWELVE,kernel) if ix[1]<6}
    @cache
    def pf(indices):
        if not indices:return O
        return sum(((-1)**(j+1)*matrix[indices[0],indices[j]]*pf(indices[1:j]+indices[j+1:]) for j in range(1,len(indices))),Z)
    assert not pf(tuple(range(6)))
    assert transform(E,J)==normalize(j-1+u*u*d*(k-1))
    exceptional=((x,O),(y,O),(u,O),(A,O),(C,O),(k,O),(u*u*A,O),(c,O),(j,O),(1-j,u*u*(k-1)))
    # On this closed set each transformed row is an exact unit multiple of the restriction.
    closed=[linear(transform(row,exceptional)) for row in (residual[10],residual[19],q,qj)]
    assert normalize(determinant([r[:4] for r in closed]))==normalize(F**2)
    print('PASS transverse finite nonzero ordinary parents force k+j=2 at all first-form coefficients, with both nil and true reflection charts')


if __name__=='__main__':verify()
