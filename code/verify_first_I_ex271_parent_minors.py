"""Deterministic three-prime certification of the three full normalized K-parent minors."""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import lcm, prod
import gzip
import json
import resource
import signal

from flint import fmpq, fmpz, nmod_mpoly_ctx
from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_gdim269_sr_projection import BASE, PINS, SETS, max_assignment

DATA='certificates/first_I_ex271_parent_minors.json.gz'
PIN='002b85072523c46f8efc2cc21e1fc29d200f45b039d6c83bc97e6d27804f32b6'
PRIMES=(2305843009213693951,2305843009213693487,2305843009213692967)


def read_input():
    raw=(ROOT/DATA).read_bytes()
    assert sha256(raw).hexdigest()==PIN
    F=json.loads(gzip.decompress(raw))
    assert list(map(len,F))==[3713,3714,11946]
    assert all(len({tuple(m[:4]) for m in family})==len(family) for family in F)
    assert all(2*j+h+e<=100 for family in F for i,j,h,e,a,b in family)
    assert sha256((ROOT/BASE).read_bytes()).hexdigest()==PINS[BASE]
    physical=archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']['actual_original_physical_closed_Q']
    rows=[]
    weights=[]
    for row in physical:
        scale=lcm(*(int(fmpq(v).q) for entry in row for m,v in entry['real']))
        values=[]
        for entry in row:
            assert not entry['imag'] and entry['den']==[[[0,0,0,0,0],'1']]
            terms=[]
            for m,v in entry['real']:
                q=fmpq(v)*scale
                assert q.q==1 and m[4] in (0,1)
                terms.append((tuple(m),int(q.p)))
            values.append(terms)
        weights.append([sum(abs(c)*3**m[4] for m,c in t) for t in values])
        rows.append(values)
    for ind,(family,ids) in enumerate(zip(F,SETS)):
        sums={0:1}
        for i in ids:
            nxt={}
            for mask,z in sums.items():
                for j,w in enumerate(weights[i]):
                    if not mask&(1<<j):
                        h=mask|1<<j
                        nxt[h]=nxt.get(h,0)+z*w
            sums=nxt
        # The coefficient mass of J is at most 40, as checked in each image.
        rhs=sum(abs(c)+3*abs(d) for *m,c,d in family)*2**((30 if ind<2 else 28)+8)*40**2
        assert sums[511].bit_length()==(171,172,178)[ind]
        assert sums[511]+rhs<prod(PRIMES)
    return rows,F


@lru_cache(maxsize=None)
def schedules():
    out=[]
    for h in range(9):
        layer=[]
        for subset in combinations(range(9),h+1):
            mask=sum(1<<j for j in subset)
            layer.append((mask,[(j,mask^(1<<j),(-1)**((mask>>(j+1)).bit_count())) for j in subset]))
        out.append(layer)
    return out


def determinant_at(matrix,ring):
    # Process the columns in order of scalar section size. Drop each
    # predecessor as soon as its final successor has been computed.
    order=sorted(range(9),key=lambda j:sum(len(row[j]) for row in matrix))
    sign=(-1)**sum(i>j for t,i in enumerate(order) for j in order[t+1:])
    old={0:ring.constant(1)}
    left=1
    for h,(col,layer) in enumerate(zip(order,schedules())):
        new={}
        right=0
        uses={mask:9-h for mask in old}
        for mask,parts in layer:
            value=ring.constant(0)
            for j,sm,parity in parts:
                term=old[sm]*matrix[j][col]
                value+=parity*term
                assert left+right+len(term)+len(value)<=100000
                uses[sm]-=1
                if not uses[sm]:
                    left-=len(old.pop(sm))
            new[mask]=value
            right+=len(value)
        assert left==0
        old,left=new,right
    return sign*old[511]


def check_image(rows,F,p,kroot):
    assert (kroot*kroot+2*kroot-1)%p==0
    R=nmod_mpoly_ctx.get(('n','s','r','ell'),p)
    n,s,r,ell=R.gens()
    J=ell**2+(r+1)*(n-3)*ell+r*n*n-(r*r+4*r+1)*n+3*(r*r+r+1)
    assert sum(abs(int(v)) if int(v)<p//2 else p-int(v) for v in J.to_dict().values())<=40
    gates=[R.constant(1),r*(s+1)*(s-1)**2,R.constant(1),r*(s+1)*(s-1)**2,R.constant(1),
           (s+1)*(s-1),r*(s+1)**2*(s-1)**3,(s+1)*(s-1),(s+1)**2*(s-1)**2]
    matrix=[]
    for row in rows:
        values=[]
        for entry,g in zip(row,gates):
            terms={}
            for m,c in entry:
                ix=m[:4]
                terms[ix]=(terms.get(ix,0)+c*(kroot if m[4] else 1))%p
            q,rem=divmod(R.from_dict(terms),g)
            assert not rem
            values.append(q)
        matrix.append(values)
    target=[R.from_dict({tuple(m[:4]):(m[4]+kroot*m[5])%p for m in family}) for family in F]
    max_degree=[]
    for i,ids in enumerate(SETS):
        bounds=[[q.degrees()[1] for q in matrix[j]] for j in ids]
        candidate=target[i].degrees()[1]+(7 if i<2 else 6)+(19 if i<2 else 17)
        max_degree.append(max(max_assignment(bounds),candidate))
    # Each specialized identity uses just the three remaining variables.
    for t in range(3,4+max(max_degree)):
        subs={'s':t}
        specialized=[[q.subs(subs) for q in row] for row in matrix]
        for i,ids in enumerate(SETS):
            if t>3+max_degree[i]:
                continue
            value=determinant_at([specialized[j] for j in ids],R)
            factor=pow(t,7 if i<2 else 6,p)*pow(t-1,19 if i<2 else 17,p)%p
            expected=target[i].subs(subs)*r**6*ell**2*J**2*factor
            assert value==expected


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    rows,F=read_input()
    for p in PRIMES:
        assert fmpz(p).is_prime() and p%8==7
        root=pow(2,(p+1)//4,p)
        assert root and root**2%p==2
        for kroot in (root-1,p-1-root):
            check_image(rows,F,p,kroot)
    print('PASS three normalized full parent minors, three split primes and both embeddings, 178-bit determinant bound')


if __name__=='__main__':
    main()
