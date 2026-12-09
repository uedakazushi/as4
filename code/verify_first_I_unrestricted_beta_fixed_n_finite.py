"""Bound every n-fibre of the fixed infinity divisor by seven geometric values."""
from itertools import product
from math import prod

from flint import fmpq_mat, fmpq_mpoly_ctx
import sympy

import verify_first_I_unrestricted_beta_fixed_qminus_empty as product_source

fixed = product_source.fixed
Q = fmpq_mpoly_ctx.get(("n","s","r","k"))
n,s,r,k = Q.gens()
zero,one = Q.constant(0),Q.constant(1)
gates = (n,n-1,n+1,n-3,s,s-1,s+1,r,s-r,r-1,n*r-r*r-r-1,
         k,k-1,k+1,k*k+2*k-1,k*k-2*k-1,k-2)
column_pairs = ((0,0),(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(3,3))


def strip(q):
    for gate in gates:
        while q and not q % gate:
            q //= gate
    return q


def content(row):
    g = zero
    for q in row:
        g = g.gcd(q)
        if g and g.is_constant():
            break
    return g


def normalize(row):
    g = content(row)
    divisor = g // strip(g) if g else one
    row = [q//divisor for q in row]
    lc = next((q.leading_coefficient() for q in row if q),1)
    return [q/lc for q in row]


def unit_reduce(matrix):
    pivots = 0
    while matrix:
        matrix = [normalize(row) for row in matrix if any(row)]
        matrix = list(map(list,zip(*(normalize(col) for col in zip(*matrix)))))
        choices = [(len(q),q.total_degree(),sum(map(len,row)),i,j)
                   for i,row in enumerate(matrix) for j,q in enumerate(row)
                   if q and strip(q).is_constant()]
        if not choices:
            break
        *_,i,j = min(choices)
        selected = matrix.pop(i)
        matrix = [[selected[j]*q-row[j]*selected[h] for h,q in enumerate(row) if h!=j]
                  for row in matrix]
        pivots += 1
    return pivots,matrix


def source_matrix():
    nn,ss,rr,_,kk = fixed.inf.B.gens()
    def convert(q):
        return Q.from_dict({t[:3]+t[4:]:c for t,c in q.compose(nn,ss,rr,-1-rr,kk).to_dict().items()})
    d = list(map(convert,fixed.fixed.DIRECTION))
    phase = (((0,one),(2,d[0])),((2,d[1]),),((1,one),(2,d[2])),((3,one),))
    out = []
    for row in fixed.inf.matrix():
        coeff = {}
        for value,monomial in zip(row,fixed.fixed.PHASE):
            for pair in product(*(phase[j] for j,a in enumerate(monomial) for _ in range(a))):
                idx,scalars = zip(*pair)
                idx = tuple(sorted(idx))
                coeff[idx] = coeff.get(idx,zero)+convert(value)*prod(scalars)
        assert not coeff.get((1,1)) and not coeff.get((2,2))
        out.append([coeff.get(idx,zero) for idx in column_pairs])
    a = -4*(k*k-1)*(s*s-1)*(s-r)
    b = 8*k*(r-1)*(s*s-1)*(s-r)
    d0 = r*(k*k-1)
    c = s*(k*k-1)*(1-r)+2*k*r*(s-r)
    e = -2*k*(r-1)*(s-r)
    scale,offset = 2*(s*s-1),2*s+r+1
    out.insert(0,[d0*scale**2,zero,a*scale,scale*(2*d0*offset+c),zero,zero,
                  a*offset+b,d0*offset**2+c*offset+e])
    pivots,matrix = unit_reduce(out)
    assert pivots==2 and len(matrix)==14 and all(len(row)==6 for row in matrix)
    return matrix


def leading_matrix(matrix):
    out = []
    for i,row in enumerate(matrix):
        bounds = [q.degrees()[0] for q in row]
        assert bounds==[a+(i>=6) for a in (1,2,2,1,2,2)]
        out.append([Q.from_dict({(0,)+t[1:]:c for t,c in q.to_dict().items() if t[0]==bound})
                    for bound,q in zip(bounds,row)])
    return out


def specialized_rank(matrix,value,den):
    rows = []
    for i,row in enumerate(matrix):
        bound = 2+(i>=6)
        rows.append([sum((c*value**a*den**(bound-a)*s**j*r**b*k**l
                          for (a,j,b,l),c in q.to_dict().items()),zero) for q in row])
    rank = 0
    while rows:
        rows = [row for row in rows if any(row)]
        if not rows:
            break
        _,i,j = min((len(q),i,j) for i,row in enumerate(rows) for j,q in enumerate(row) if q)
        pivot = rows.pop(i)
        rank += 1
        next_rows = []
        for row in rows:
            out = [pivot[j]*q-row[j]*pivot[h] for h,q in enumerate(row) if h!=j]
            g = content(out)
            if g:
                next_rows.append([q//g for q in out])
        rows = next_rows
    return rank


def exceptional_triples(forms):
    S,R,K,V,Z = sympy.symbols("s r k V z")
    hs = [sympy.sympify(str(q).replace("^","**")) for q in forms]
    quadratic = K*K+1
    cubic = 2*K**3-K*K+1
    quartic = K**4-2*K**3-2*K*K-2*K+1
    resultant = sympy.resultant(hs[0],hs[1],S)
    assert sympy.expand(16*resultant-K*R**9*(K-1)**6*(K+1)**9*quadratic*
                        (K*K+2*K-1)**2*cubic**2*quartic)==0
    eqs = [sympy.cancel(q.subs(S,V*R)/R**d) for q,d in zip(hs,(3,3,2))]
    gate = V*(V-1)*R*(R-1)*(V*R-1)*(V*R+1)
    for factor in (quadratic,cubic,quartic):
        basis = sympy.groebner([Z*gate-1,*eqs,factor],Z,R,V,K)
        if factor!=cubic:
            assert basis.contains(1+0*K)
        else:
            assert basis.contains(3659*R+804*V*K**2-2016*V*K+4757*V-4270*K**2+4918*K-3920)
            assert basis.contains(V**2+V*(K*K+2*K-1)+1)


def exceptional_minor(matrix):
    A = fmpq_mpoly_ctx.get(("v","k"))
    v,kk = A.gens()
    F,H = 2*kk**3-kk**2+1,v**2+v*(kk**2+2*kk-1)+1
    def red(a):
        return (a%H)%F
    raw_r = red((-804*v*kk**2+2016*v*kk-4757*v+4270*kk**2-4918*kk+3920)/3659)
    raw_s = red(raw_r*v)
    cache = {}
    def monomial(t):
        if t not in cache:
            i,j,b,l = t
            cache[t] = red(2**i*red(raw_s**j)*red(raw_r**b)*red(kk**l))
        return cache[t]
    det = {():A.constant(1)}
    for row in matrix[:6]:
        vals = [sum((c*monomial(t) for t,c in q.to_dict().items()),A.constant(0)) for q in row]
        next_det = {}
        for cols,h in det.items():
            for j,g in enumerate(vals):
                if j in cols:
                    continue
                indices = tuple(sorted((*cols,j)))
                sign = (-1)**sum(i>j for i in cols)
                next_det[indices] = next_det.get(indices,A.constant(0))+sign*red(h*g)
        det = next_det
    value, = det.values()
    images = [red(v**i*kk**j*value) for i in range(2) for j in range(3)]
    assert fmpq_mat([[q[(i,j)] for i in range(2) for j in range(3)] for q in images]).rank()==6


def main():
    matrix = source_matrix()
    leading = leading_matrix(matrix)
    pivots,last = unit_reduce(leading)
    assert pivots==5 and len(last)==3 and all(len(row)==1 for row in last)
    exceptional_triples([row[0] for row in last])
    pivots,cheap = unit_reduce(leading[:6])
    assert pivots==3 and len(cheap)==3
    assert strip(cheap[0][1])==(k*k+1)*(s+r*k)
    assert 2*strip(cheap[1][1])==(k*k+1)*(s*k+r)
    assert strip(cheap[0][0]%(k*k+1))==-4
    exceptional_minor(matrix)
    assert specialized_rank(matrix,r*r+r+1,r)==2
    assert specialized_rank(matrix,3,one)==5
    print("PASS fixed L has at most seven n values over every admissible (u,A,k); exceptional triples at most five.")


if __name__=="__main__":
    main()
