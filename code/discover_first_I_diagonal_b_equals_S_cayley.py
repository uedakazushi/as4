"""Build and export the unresolved b=S Cayley unit-membership problem."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

from flint import nmod_mpoly_ctx

import verify_first_I_diagonal_b_equals_S_two_parent_boundaries as base

C = base.C
s,r,l,k,X,Y = C.gens()


def strip(poly, units):
    return base.normalize([poly],units)[0]


def first_chart(row):
    # l hereafter denotes v=(s-r)(s-r^2)/(sr*ell). X denotes T in the notes.
    delta = (s-r)*(s-r**2)
    xn = s*r*X+r*(s*s-1)-s*(s+1)
    degree_l, degree_x = int(row.degrees()[2]),int(row.degrees()[4])
    result = base.ZERO
    for i in range(degree_l+1):
        for j in range(degree_x+1):
            c = base.coefficient(base.coefficient(row,2,i),4,j)
            result += base.checked(c*delta**i*(s*r*l)**(degree_l-i)
                                   *xn**j*(2*s)**(degree_x-j))
    return strip(result,(s,r,s-1,s+1,r-1,r+1,r*r+1,r*r+r+1,s-r,s-r*r,l,l+1))


def signs(poly):
    n,m = map(int,poly.degrees()[:2])
    cayley = base.ZERO
    for i in range(n+1):
        block = base.ZERO
        for j in range(m+1):
            c = base.coefficient(base.coefficient(poly,0,i),1,j)
            block += base.checked(c*(1+r)**j*(1-r)**(m-j))
        cayley += base.checked(block*(1+s)**i*(1-s)**(n-i))
    result = []
    # In the sum above s and r are the Cayley parameters for original s,r.
    # Write their ratio as j and the square of the second one as q.
    for parity in (0,1):
        h = C.from_dict({(a,(a+b-parity)//2,c,d,e,f):v
                         for (a,b,c,d,e,f),v in cayley.to_dict().items() if (a+b)%2==parity})
        if not h:
            continue
        h = strip(h,(s,r,s-1,s*r+s-2,l,l+1,1-r,1-r*s**2))
        # Use m=j^2*q (square of the first Cayley parameter). j is a unit.
        low = min(t[0]-2*t[1] for t in h.to_dict())
        result.append(C.from_dict({(a-2*b-low,b,c,d,e,f):v
                                   for (a,b,c,d,e,f),v in h.to_dict().items()}))
    return result


def polynomials():
    raw = (base.ROOT/'certificates'/base.SOURCE).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == 'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c'
    source = json.loads(gzip.decompress(raw))['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    q = base.quadratics(source['actual_h_one_all15_original_quadratics'])
    results = []
    for p in q[:4]:
        for h in signs(first_chart(p)):
            if h not in results and -h not in results:
                results.append(h)
    assert list(map(len,results)) == [175,162,174,186,162,568,238]
    return results


def export_msolve(polys, path):
    p = 65537
    kv = next(i for i in range(p) if (i*i+2*i-1)%p==0)
    out = nmod_mpoly_ctx.get(('j','m','v','T'),p)
    result = []
    for h in polys+[l*(s*s-r)]:
        reduced = {}
        for (j,m,v,kk,t,unused),q in h.to_dict().items():
            assert unused == 0
            ix = (j,m,v,t)
            reduced[ix] = (reduced.get(ix,0)+int(q.numerator)*pow(int(q.denominator),-1,p)*kv**kk)%p
        result.append(str(out.from_dict(reduced)).replace(' ',''))
    path.write_text('j,m,v,T\n65537\n'+',\n'.join(result)+'\n')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--msolve-input',type=Path,required=True)
    parser.add_argument('--rational-input',type=Path)
    args = parser.parse_args()
    polys = polynomials()
    export_msolve(polys,args.msolve_input)
    if args.rational_input:
        args.rational_input.write_text(json.dumps(
            {'variables':['j','m','v','k','T','unused'],
             'terms':[[[list(map(int,mon)),str(c)] for mon,c in sorted(h.to_dict().items())] for h in polys]},
            separators=(',',':')))
