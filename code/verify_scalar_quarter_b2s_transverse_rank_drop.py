#!/usr/bin/env python3
"""Exact B2s finite transverse rank-drop exclusion for two-sided ordinary parents with (k,j) nonzero as a pair."""
from functools import reduce
from itertools import combinations

from scalar_quarter_b2s_transverse_centered import (
    D,H,U,V,adapted_entries,complex_pfaffian,det3,e,incidence,j,k,monic,one,ordinary,
    pfaffians,ring,s,six,strip,t,zero)


def sub(f,l,num,den):
    if not f:
        return f
    rows = {}
    for m,c in f.to_dict().items():
        rows.setdefault(m[l],{})[m[:l]+(0,)+m[l+1:]] = c
    degree = max(rows)
    return sum((ring.from_dict(row)*num**i*den**(degree-i) for i,row in rows.items()),zero)


def pivot(f,l,units):
    denominator = f.derivative(l)
    assert strip(denominator,units)==1 and not denominator.derivative(l)
    return l,ring.gen(l)*denominator-f,denominator


def common_sub(entries,solution,units):
    l,num,den = solution
    degree = max(f.degrees()[l] for f in entries.values() if f)
    values = {i:sub(f,l,num,den)*den**(degree-max(0,f.degrees()[l])) for i,f in entries.items()}
    common = reduce(lambda x,y:x.gcd(y),values.values())
    assert strip(common,units)==1
    return {i:f/common for i,f in values.items()}


def kernel_drop(w):
    units = ordinary+(k,j)
    f = strip(w[2],units)
    e_sol = pivot(f,6,units)
    residual = [strip(sub(x,*e_sol),units+(t,)) for x in w]
    q = k*j-k-j-1
    sigma = t*k*j+t*k+t*j-t+2*k*j-2
    assert residual[3]==monic(q*sigma)
    assert strip(sub(residual[0],8,k+1,k-1),units)==1
    ju,jd = -t*k+t+2,t*k+t+2*k
    assert (k+1)*ju+(k-1)*jd==2*(k*k+1)
    assert not residual[1]%q
    after = sub(residual[1]/q,8,ju,jd)
    assert strip(after,units)==monic(((t+1)*k-1)*(t*(k-1)-2))
    assert sub(ju,5,1-k,k)==sub(jd,5,1-k,k)==k*k+1
    assert not sub(ju,5,2*one,k-1) and sub(jd,5,2*one,k-1)==2*(k*k+1)
    assert strip(f.compose(U,V,H,D,s,zero,e,k,j),units)==monic(e*(k+1)-(j+1))
    special = [x.compose(U,V,H,D,s,t,e,zero,j) for x in w]
    assert strip(reduce(lambda a,b:a.gcd(b),special),ordinary+(j,))==monic((t+1)*e-j-1)


def plane(constraints,both):
    units = ordinary+(j,)+( (k,) if both else () )
    def close(f):
        return f.compose(U,V,H,D,s,zero,e,k,j) if both else f.compose(U,V,H,D,s,t,e,zero,j)
    e_sol = (6,j+1,k+1 if both else t+1)
    def change(f):
        return f.compose(U,V-H+D,H,D,s,t,e,k,j)
    def start(f):
        return change(sub(close(f),*e_sol))
    rs = {i:strip(start(f),units) for i,f in constraints.items()}
    sol1 = pivot(rs[10],2 if both else 3,units)
    sol2 = pivot(strip(sub(rs[19],*sol1),units),3 if both else 0,units)
    def evaluate(f):
        return strip(sub(sub(start(f),*sol1),*sol2),units)
    assert all(not evaluate(constraints[i]) for i in (8,10,13,14,16,19))
    def entries(values):
        values = common_sub({i:close(f) for i,f in values.items()},e_sol,units)
        values = common_sub({i:change(f) for i,f in values.items()},sol1,units)
        return common_sub(values,sol2,units)
    return evaluate,entries,units


def verify_commuting(constraints,pf):
    evaluate,_,units = plane(constraints,False)
    principal = evaluate(pf(six))
    assert principal and not principal%V
    units += (V,)
    sol = pivot(strip(evaluate(constraints[12]),units),4,units)
    p,f = (strip(sub(evaluate(pf(six+indices)),*sol),units) for indices in ((),(9,11)))
    assert p and f==p


def verify_both(constraints,pf,matrix):
    evaluate,entries,units = plane(constraints,True)
    native = [evaluate(constraints[i]) for i in (12,18)]
    native.extend(evaluate(pf(six+ip)) for ip in ((9,11),(10,11),()))
    axes = (zero,V,H,D,s,t,e,k,j)
    assert not native[-1].compose(zero,zero,H,D,s,t,e,k,j)
    assert strip(native[1].compose(*axes),units+(V,))==monic(k-j)
    assert strip(native[0].compose(zero,V,H,D,s,t,e,k,k),units+(V,))==1
    def ray(f):
        return f.compose(U,U*V,H,D,s,t,e,k,j)
    def row(f):
        f = strip(ray(f),units+(U,))
        base = f.compose(zero,V,H,D,zero,t,e,k,j)
        a,b = f.derivative(4),f.derivative(0)
        assert f==base+s*a+U*b
        return [base,a,b]
    rows = [row(f) for f in native]
    selected = [rows[i] for i in (0,2,3,4)]
    co = [(-1)**i*det3(*(r for l,r in enumerate(selected) if l!=i)) for i in range(4)]
    common = reduce(lambda a,b:a.gcd(b),co)
    rel = [f/common for f in co]
    assert monic(rel[-1])==k+j+2
    assert all(not sum((v*r[c] for v,r in zip(rel,selected)),zero) for c in range(3))
    def trace(f):
        return f.compose(U,V,H,D,s,t,e,k,-k-2)
    values = {i:trace(ray(f)) for i,f in entries(adapted_entries(matrix)).items()}
    real,imag = complex_pfaffian(values)
    conic = 4*V*V*(k+1)**2+(k+1)**2-2
    after = (U,k,k+2,k+1,k-1,k+3)
    assert strip(real**2+imag**2,after+(k*k+1,(k+2)**2+1,))==monic(conic**2)
    rows = [[trace(f) for f in r] for r in rows]
    assert all(not det3(*three)%conic for three in combinations(rows,3))
    assert strip(rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0],after)==1


def main():
    constraints,kernel,matrix = incidence()
    kernel_drop(kernel)
    pf = pfaffians(matrix)
    verify_commuting(constraints,pf)
    verify_both(constraints,pf,matrix)
    print('B2s finite transverse rank drop, one or both nonzero two-sided ratios: PASS')


if __name__=='__main__':
    main()
