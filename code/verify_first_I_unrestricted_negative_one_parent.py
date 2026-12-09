"""Exclude r=-1 on both unrestricted two-ratio curves using the native physical rows."""
import gzip
import json
from pathlib import Path

from flint import fmpq_mat, fmpq_mpoly_ctx, fmpz

from first_I_direct290_phase_parity_rows import normalize, parity_rows
from verify_first_I_diagonal_direct294_two_ratio_curves import chart, projected_forms, rows, strip, sub
from verify_first_I_unrestricted_beta_phase_infinity import primitive

BASE = fmpq_mpoly_ctx.get(("th","y","p","u","v","k"))
COVER = fmpq_mpoly_ctx.get(("t","y","p","u","v","k"))
theta,y,p,H,v,k = BASE.gens()
zero = BASE.constant(0)
a,b = k*k-1,k*k-2*k-1
delta = y*y-theta
xn,xd = a-b*v,a*(v-1)
wn,wd = 2*v,H+1
nn = 3*y*y+theta-p*delta
certificate = Path(__file__).resolve().parents[1]/"certificates/first_I_unrestricted_negative_one_parent.json.gz"


def unit_list(polys):
    result = []
    for q in polys:
        g = normalize(q,result)
        assert g
        if not g.is_constant() and g not in result:
            result.append(g)
    return result


base_units = unit_list((theta,theta-1,delta,y-1,p,H+1,H+y,v,v-1,k,k-1,k+1,k*k+2*k-1,xn,
                        (wn-2*wd)**2-theta*wn**2,(1-y)*wn-2*wd,(1-theta)*wn-2*(y+1)*wd,
                        nn,nn-delta,nn+delta,nn-3*delta,
                        p*delta*(H*H-theta)+4*theta*(y*y+2*y*H+theta)))


def native(row):
    # P=2/(H+1), W=P*v, X=xn/xd and L=p/P.
    coeffs = {}
    degree = row.degrees()
    terms = row.to_dict()
    bound = max(m[3]+m[5]-m[2] for m in terms)
    for (i,j,l,h,x,w,e),c in terms.items():
        coeffs.setdefault((l,h+w,x,w),{})[(i,j,l,0,0,e)] = c
    result = zero
    for (l,h,x,w),values in coeffs.items():
        result += BASE.from_dict(values)*2**(degree[2]+h-l)*wd**(bound+l-h)*xn**x*xd**(degree[4]-x)*v**w
    return normalize(result,base_units)


def joint_rows():
    first,second = rows()[:2]
    # Opposite u*c enters the first reciprocal equation with a nonzero linear coefficient.
    denominator = first.derivative(2)
    numerator = -first.subs({"l":0})
    _,_,_,s,r,_,k,_,d = first.context().gens()
    assert 2*denominator==d*(k*k-1)*r*(s-1)
    return [strip(sub(q,2,numerator,denominator)) for q in [second]+[chart(v) for v in projected_forms()[:4]]]


def joint_parity(row,branch):
    t,y,p,H,v,k = COVER.gens()
    theta = t*t
    a,b = k*k-1,k*k-2*k-1
    xn,xd = a-b*v,a*(v-1)
    bp,bm = (1+t)*v-H-1,(1-t)*v-H-1
    nn = 3*y*y+theta-p*(y*y-theta)
    ln = p*(y+H)-2*y
    cover_units = (t,t-1,t+1,y-t,y+t,y-1,p,H+1,H+y,v,v-1,k,k-1,k+1,k*k+2*k-1,xn,bp,bm)
    jn,jd = (2-k,COVER.constant(1)) if branch==0 else (k+1,k-1)
    terms = row.to_dict()
    assert all(m[2]==0 for m in terms)
    bounds = tuple(map(max,zip(*[(s+h,i+l+r,i-r,h-d,d,j) for i,l,_,s,r,h,_,j,d in terms])))
    out = COVER.constant(0)
    for (i,l,_,s,r,h,e,j,d),c in terms.items():
        value = nn**i*ln**l*(1+t)**(s+h)*(1-t)**(bounds[0]-s-h)
        value *= (y-t)**(bounds[1]-i-l-r)*(y+t)**(bounds[2]-i+r)
        value *= bm**h*bp**(bounds[3]-h+d)*xn**d*xd**(bounds[4]-d)*(H+1)**(bounds[4]-d)
        out += c*value*k**e*jn**j*jd**(bounds[5]-j)
    out = normalize(out,cover_units)
    return [normalize(BASE.from_dict({(i//2,j,p,u,v,k):c for (i,j,p,u,v,k),c in out.to_dict().items() if i%2==parity}),base_units)
            for parity in (0,1)]


def branch_sources(native_rows,other_rows,branch):
    e = v-H-1
    norm_d = e*e-theta*v*v
    nonreciprocal = (theta+y*y-2*y)*v+2*y*(H+1)
    extra = [nonreciprocal]
    if branch==0:
        extra += [k-2,k-3,k*k-6*k+7]
    extra += [p*delta*norm_d+4*theta*v*nonreciprocal,(H+1)**2*xd+xn*norm_d]
    gates = unit_list([q.subs({"y":0}) for q in base_units+extra]+[b])
    sources = []
    for q in native_rows+[h for row in other_rows for h in joint_parity(row,branch)]:
        q = normalize(q.subs({"y":0}),gates)
        if q and q not in sources:
            sources.append(q)
    return sources,gates


def positive_combination(history, indices, gate, packed):
    # Solve only the indicated coefficient equations over Q. Divisibility and
    # the terminal identity are checked independently on the full polynomials.
    size = len(indices)-1
    assert size==len(packed) and size>0 and all(0<=i<len(history) for i in indices)
    monomials = []
    for value in packed:
        powers = tuple((value//64**i)%64 for i in range(5))
        assert value<64**5
        monomials.append((powers[0],0,*powers[1:]))
    matrix = fmpq_mat(size,size)
    rhs = fmpq_mat(size,1)
    for col,index in enumerate(indices):
        row = history[index] if gate is None else history[index]%gate
        for j,mon in enumerate(monomials):
            if col==size:
                rhs[j,0] = -row[mon]
            else:
                matrix[j,col] = row[mon]
    solution = matrix.solve(rhs,algorithm="dixon" if size>=18 else "fflu")
    nums,den = solution.numer_denom()
    return den*history[indices[-1]]+sum((nums[j,0]*history[i] for j,i in enumerate(indices[:-1])),zero)


def replay(tape,sources,gates):
    history = []
    variables = (theta,p,H,v,k)
    for op,*args in tape:
        if op=="source":
            i, = args
            assert 0<=i<len(sources)
            q = sources[i]
        elif op=="solve":
            indices,gate,packed = args
            assert -1<=gate<len(gates)
            q = positive_combination(history,indices,gates[gate] if gate>=0 else None,packed)
        elif op=="combine":
            q = zero
            for i,w in args:
                assert 0<=i<len(history)
                q += fmpz(w)*history[i]
        else:
            i,j = args
            assert 0<=i<len(history)
            if op=="multiply":
                assert 0<=j<len(variables)
                q = history[i]*variables[j]
            else:
                assert op=="divide" and 0<=j<len(gates)
                q,rem = divmod(history[i],gates[j])
                assert not rem
        history.append(primitive(q))
    assert history[-1] in (1,-1)


def main():
    with gzip.open(certificate,"rt") as stream:
        tapes = json.load(stream)
    assert [len(t) for t in tapes]==[1769,1416]
    original,_ = parity_rows()
    initial = []
    for q in map(native,original):
        if q and q not in initial:
            initial.append(q)
    assert len(initial)==20
    other = joint_rows()
    for branch,tape in enumerate(tapes):
        sources,gates = branch_sources(initial,other,branch)
        replay(tape,sources,gates)
    print("PASS both unrestricted nilpotent parents avoid minus one on both ratio curves.")


if __name__=="__main__":
    main()
