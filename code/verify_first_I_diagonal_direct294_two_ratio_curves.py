"""Prove the two physical ratios lie on two explicit curves, including Aa=1."""
from collections import defaultdict

from flint import fmpq_mpoly_ctx

from verify_first_I_strategy279_joint_nil_phase import Q, projected_forms, reciprocal
from verify_first_I_strategy292_equal_ratio_quadric import det3

RING = fmpq_mpoly_ctx.get(("n","L","l","s","r","H","k","j","d"))
n,L,l,s,r,H,k,j,d = RING.gens()
zero,one = RING.constant(0),RING.constant(1)
UNITS = (s,r,H,k,j,d,k-1,k+1,j-1,j+1,s-1,s+1,H-1,r-1,s-r*H,s-r,s-H,r*H-1)
ETA_UNITS = (r,r-1,r+1,H,H-r,H*r-1,d,k,k-1,k+1,j,j-1,j+1,k*k+2*k-1,j*j+2*j-1)
F = (k+j-2)*(k*j-k-j-1)


def strip(f,gates=UNITS):
    if not f:
        return f
    for unit in gates:
        while not f % unit:
            f //= unit
    return f / f.leading_coefficient()


def chart(pair):
    terms = defaultdict(int)
    for i,p in enumerate(pair):
        for (m,b,A,C,K,a,c,J),v in p.to_dict().items():
            terms[m,C,c,b-A-C-a-c,A+a,a,K,J,i] += v
    least = min(m[3] for m,v in terms.items() if v)
    assert all((m[3]-least)%2 == 0 for m,v in terms.items() if v)
    return RING.from_dict({(n,L,l,(u-least)//2,r,H,k,j,d):v
                           for (n,L,l,u,r,H,k,j,d),v in terms.items() if v})


def rows():
    m,u,A,C,K,a,c,J = Q.gens()
    e = m*u*A-m*A*A+(u*u-1)*A*C+u*A**3-1
    b = m*u*u*A*a-m*u*A-u*u*A*C+(u*u-1)*A*c+u*u*C*a+u*u-u*A*A*a
    first = chart((2*u*u*K*e,(K*K-1)*b))
    second = chart((u*u*(J*J-1)*reciprocal(b,2),2*J*reciprocal(e,2)))
    joint = projected_forms()
    M = n*r-r*r-r-1
    E = n*r*(s-r)+(s-1)*r*L+r**3-s
    c = k*k-1
    graph = c*s*(r-1)*M*(1-H)*(d*(1-H)+s-1)+E*(s-H)*(c*d*(1-H)+(c-2*k)*(s-1))
    return [strip(f) for f in (first,second,chart(joint[0]),graph)]


def linear_row(f):
    coeffs = [f.derivative(i) for i in range(3)]
    col = f-sum((q*t for q,t in zip(coeffs,(n,L,l))),zero)
    assert all(not q or q.degrees()[:3] == (0,0,0) for q in coeffs+[col])
    return coeffs+[col]


def cofactors(rows):
    return [(-1)**j*det3([q[:j]+q[j+1:] for q in rows]) for j in range(4)]


def sub(f, index, numerator, denominator):
    """Clear the common denominator after one coordinate substitution."""
    blocks = {}
    power = f.degrees()[index]
    for mon,c in f.to_dict().items():
        e = mon[index]
        ex = list(mon)
        ex[index] = 0
        blocks.setdefault(e,{})[tuple(ex)] = c
    return sum((RING.from_dict(row)*numerator**e*denominator**(power-e) for e,row in blocks.items()),zero)


def reciprocal_parent_rows(source):
    table = [linear_row(strip(sub(f,5,s,r*r))) for f in source]
    result = []
    for ids in ((0,1,3),(0,1,2),(0,2,3)):
        vec = cofactors([table[i] for i in ids])
        # The cofactor vector is v3*(n,L,l,1) at any compatible point.
        assert r*vec[0]-(r*r+r+1)*vec[3] == 0
        f = -vec[3]
        f = sub(f,8,r*d,one)
        f = sub(f,3,r*(H-r),H*r-1)
        result.append(strip(f,ETA_UNITS))
    return result


def check():
    source = rows()
    table = [linear_row(f) for f in source]
    v = cofactors(table[1:])
    assert strip(sum((a*b for a,b in zip(table[0],v)),zero)) == strip(F*(s-r*r*H))
    v = cofactors([table[i] for i in (0,1,3)])
    graph_unit = (s-1)*(k*k-2*k-1)+(1-H)*d*(k*k-1)
    assert strip(r*v[0]-(r*r+r+1)*v[3]) == strip((s-r*r*H)*graph_unit)
    p,w,q = reciprocal_parent_rows(source)
    a,b = j*(k*k-1),k*(j*j-1)
    A = a*d**3+b
    B = (b-2*k*j)*d+(a-2*k*j)*d*d
    assert p == strip(H*A-B,ETA_UNITS)
    def same(f,h):
        assert strip(f,ETA_UNITS) == strip(h,ETA_UNITS)
    same(q.resultant(p,5), F*A*(r*A-B))
    assert q.degrees()[4] == 1
    slope = q.derivative(4)
    px = j*d*(k-1)-k*(j-1)
    C = (k*k-1)**2*j*d**3+2*k*k*(j*j-1)
    same(w.resultant(slope,5),F*px*C)
    assert C-(k*k-1)*A == -k*(j*j-1)*(k*k-2*k-1)
    same(sub(B,8,k*(j-1),j*(k-1)),F)
    print("PASS unrestricted two-ratio curves: native determinant, reciprocal-parent rank and both resultants")


if __name__ == "__main__":
    check()
