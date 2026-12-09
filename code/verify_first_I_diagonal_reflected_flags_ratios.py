#!/usr/bin/env python3
"""Exclude generator reflection exchanging both nil-parent planes, for arbitrary intrinsic ratios."""
import gzip
import json
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_gdim280_unrestricted_parent import NATIVE, ROOT, SOURCE

from verify_first_I_strategy279_joint_nil_phase import projected_forms

R = fmpq_mpoly_ctx.get(("m","u","A","l","k","j","d"))
m,u,A,l,k,j,d = R.gens()
zero, one = R.constant(0), R.constant(1)
s,r = u*u,u*A
K = k*k-1
units = (u,A,u-1,u+1,s+1,k,k-1,k+1,j,j-1,j+1,d,
         k*k+2*k-1,j*j+2*j-1,r-1,u-A,A-1,A+1)


def trim(p, more=()):
    if not p:
        return p
    for v in units+tuple(more):
        while not p % v:
            p //= v
    return p/p.leading_coefficient()


def joint_rows():
    """Substitute both reflected parent flags with a common monomial denominator in each row."""
    out = []
    for f,g in projected_forms():
        terms = [(mon,c,delta) for p,delta in ((f,False),(g,True)) for mon,c in p.to_dict().items()]
        du = max(0,max(n+h-b-shift for (n,b,aa,h,kk,a,c,jj),_,shift in terms))
        da = max(0,max(n+a+c-aa-shift for (n,b,aa,h,kk,a,c,jj),_,shift in terms))
        val = zero
        for (n,b,e,h,kk,a,c,jj),v,shift in terms:
            val += (v*(-d if shift else one)*(m+r*r+r+1)**n*(l-r-1)**(h+c)*
                    u**(du+b-n-h+shift)*A**(da+e-n-a-c+shift)*k**kk*j**jj)
        out.append(trim(val))
    return out


def substitute(p, replacements):
    if not p:
        return p
    degree = p.degrees()
    acc = zero
    for powers, value in p.to_dict().items():
        term = one*value
        for i,power in enumerate(powers):
            if i in replacements:
                numerator,denominator = replacements[i]
                term *= numerator**power*denominator**(degree[i]-power)
            else:
                term *= R.gen(i)**power
        acc += term
    return trim(acc)


def reduce_scale_square(p):
    """Clear the unit denominator in d²=k(j²−1)/(jK)."""
    q = p.degrees()[6]//2
    return trim(sum((v*m**a*u**b*A**c*l**e*k**f*j**g*d**(h%2)*
                     (k*(j*j-1))**(h//2)*(j*K)**(q-h//2)
                     for (a,b,c,e,f,g,h),v in p.to_dict().items()),zero))


def determinant(p,q,var1,var2):
    return trim(p.derivative(var1)*q.derivative(var2)-q.derivative(var1)*p.derivative(var2))


def evaluate_common(polys, args):
    """Clear the same denominator for a list of native five-parent polynomials."""
    degrees = [max(0,max(p.degrees()[i] for p in polys)) for i in range(5)]
    denominator = prod(b**h for (_,b),h in zip(args,degrees))
    values = []
    for p in polys:
        values.append(sum((v*prod(a**w*b**(h-w) for (a,b),w,h in zip(args,mon,degrees))
                           for mon,v in p.to_dict().items()),zero))
    return values, denominator


def coincident_parent():
    # Here A=a=±1. Compare both actual source maps modulo the common Y column.
    with gzip.open(ROOT / SOURCE, "rt") as stream:
        data = json.load(stream)["fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps"]
    raw = [[fmpq_mpoly(p,NATIVE) for p in row] for row in
           data["actual_original_raw_twelve_phase_map_in_x0_x1_x2_b"]]
    for sign in (1,-1):
        rr = sign*u
        narg = (m+rr*rr+rr+1,rr)
        first = (narg,(u,one),(sign*one,one),(l-rr-1,u),(k,one))
        second = (narg,(one,u),(sign*one,one),(l-rr-1,sign*one),(1-k,1+k))
        pden = 2*K*(1-u**4)
        pvec = [(K-2*k)*u*(u+sign),-(K+2*k)*(1-u**4),pden]
        sden = 4*k*sign*(u**4-1)
        svec = [(2*k-K)*(u+sign)*u*u,-(K+2*k)*sign*(u**4-1),sden]
        vals = []
        # For these rows the V_i/V_7 coordinates are respectively 0, 2, and -2.
        for i, direction in ((1,0),(2,2),(10,-2)):
            polys = [raw[i][h]-direction*raw[7][h] for h in (0,1,2,3)]
            p,b = evaluate_common(polys,first)
            q,c = evaluate_common(polys,second)
            assert not p[2] and not q[2]
            pv = p[0]*pvec[0]+p[1]*pvec[1]+p[3]*pvec[2]
            qv = q[0]*svec[0]+q[1]*svec[1]+q[3]*svec[2]
            vals.append(trim(2*pv*c*sden+rr*u**6*(k+1)**2*qv*b*pden))
        assert vals[0] == l
        # E=(s-r)m at l=0, so m is a unit.
        p,q = [trim(v.compose(m,u,A,zero,k,j,d),(m,)) for v in vals[1:]]
        assert p.degrees()[0]==q.degrees()[0]==1
        minor = trim(p.derivative(0)*q.compose(zero,u,A,l,k,j,d)-
                     q.derivative(0)*p.compose(zero,u,A,l,k,j,d))
        assert minor == k*k+1
        assert trim(p%(k*k+1)) == trim((u*k+sign)*(m+(rr-1)**2))


def verify():
    rows = joint_rows()
    coincident_parent()
    E = (s-r)*m + r*(s-1)*l
    F = trim(-d*K*(s-r)*(m+(r+1)*l)+2*k*E)
    # Both vanish on the nonzero vector (m,l) because E is a unit.
    for p in (rows[0],F):
        assert all(mon[0]+mon[3]==1 for mon in p.monoms())
    minor = reduce_scale_square(determinant(rows[0],F,0,3))
    # r−1 was removed by the existing entire-r=1 theorem.
    assert minor == trim(((k-1)*d+j-1)*(k*j-k-j-1))
    ratio = j*K*d*d-k*(j*j-1)
    assert substitute(ratio,{6:(1-j,k-1)}) == trim((j-k)*(k*j+k+j-1))

    # For the two admissible Möbius ratios, d=+2k/K forces l=0.
    positive = {6:(2*k,K)}
    assert substitute(F,positive) == l
    # Thus E!=0 makes m a unit. Each of the following joint rows is affine in m.
    for index,jcoord in enumerate(((k+1,k-1),(1-k,k+1))):
        repl = {**positive,5:jcoord}
        assert not substitute(ratio,{**repl})
        vals = [trim(substitute(rows[h],repl).compose(m,u,A,zero,k,j,d),(m,)) for h in (1,4,5)]
        assert all(p.degrees()[0]<=1 for p in vals)
        def affine_minor(a,b):
            return trim(a.derivative(0)*b.compose(zero,u,A,l,k,j,d)-b.derivative(0)*a.compose(zero,u,A,l,k,j,d))
        if index==1:
            assert affine_minor(vals[0],vals[1]) == k*k+1
        else:
            assert affine_minor(vals[0],vals[2]) == trim((k*k+1)*(2*u*k-A*K))
            assert substitute(vals[0],{2:(2*u*k,K)}) == trim((k*k+1)*(2*s*k-K))
    # At k²=−1 the positive scale has j=d=−k. The residual linear
    # factor m+(r−1)²=r(n−3) is an actual unit at both specializations.
    special = lambda p: trim(p.compose(m,u,A,zero,k,-k,-k) % (k*k+1), (m,))
    assert special(rows[1]) == trim((u*k+A)*(m+(r-1)**2), (m,))
    last = trim(rows[4].compose(m,u,-u*k,zero,k,-k,-k) % (k*k+1), (m,))
    assert last == trim((m+(-s*k-1)**2) % (k*k+1), (m,))
    # In the remaining case j=(k+1)/(k−1), j!=k makes qminus a unit.
    # Since s-r and E are units, F at D=-1 also makes l a unit.
    qminus = k*k-2*k-1
    params = {5:(k+1,k-1),6:(-2*k,K)}
    val_m = -l*(2*u*u*A-u*A*A+u-2*A)
    reduced = []
    for i in (1,5):
        v = trim(substitute(rows[i],params),(qminus,l))
        reduced.append(trim(substitute(v,{0:(val_m,2*(u-A))}),(qminus,l)))
    p,q = reduced
    assert p.degrees()[3]==q.degrees()[3]==1
    assert q.derivative(3)==(A*A+1)*p.derivative(3)
    difference = q-(A*A+1)*p
    expected = qminus*(A*A-1)*u*(u-A)*(r-1)*A*A
    assert difference and difference/difference.leading_coefficient() == expected/expected.leading_coefficient()
    print("PASS: the generator reflection never exchanges the two nil-parent planes, including unequal intrinsic ratios.")


if __name__ == "__main__":
    verify()
