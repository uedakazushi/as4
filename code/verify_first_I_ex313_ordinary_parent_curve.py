"""No two-dimensional (u²,a/A) image for transverse ordinary parents."""
from functools import cache
from itertools import combinations
from math import prod
from flint import fmpq_mpoly_ctx,fmpq_poly,nmod_mat,nmod_poly
import first_I_ex313_additive_parent_table as native

S,H,K,D=native.s,native.H,native.k,native.d
O,Z=native.SO,native.SZ
R=fmpq_mpoly_ctx.get(('s','H','k'));rk=R.gens()[2];rz=R.constant(0)
B=fmpq_mpoly_ctx.get(('s','H'));zero=B.constant(0);one=B.constant(1)
P=65537
SELECTIONS=(
 ((63,23,71),(27,41,37),(41,88,3),(62,45,8),(51,59,42),(21,42,80),(0,64,88)),
 ((34,60,45),(13,14,15),(82,8,7),(34,73,39),(66,10,82),(10,61,82),(74,63,68)))


def change(f,axis,num,den):
    groups={}
    for mon,w in f.to_dict().items():
        m=list(mon);i=m[axis];m[axis]=0;groups.setdefault(i,{})[tuple(m)]=w
    top=max(groups)
    return sum((native.S.from_dict(v)*num**i*den**(top-i) for i,v in groups.items()),Z)


def d_coeff(f,k):
    out=[0]*(f.degrees()[3]+1)
    for (a,b,c,d),v in f.to_dict().items():
        out[d]=(out[d]+int(v.numerator)*pow(int(v.denominator),-1,P)*pow(2,a,P)*pow(3,b,P)*pow(k,c,P))%P
    return out


def d_rank(polys,k,degree,factor=None):
    rows=[]
    for f in polys:
        n=f.degrees()[3];p=nmod_poly(d_coeff(f,k),P)
        if factor is not None:
            p,rem=divmod(p,factor);assert not rem;n-=factor.degree()
        if n<=degree:
            for i in range(degree-n+1):rows.append([int(p[j-i]) if i<=j<=i+n else 0 for j in range(degree+1)])
    return nmod_mat(rows,P).rank()


def tangent_boundary():
    _,v,_=native.line_data();V=[]
    for f in v:
        bag=[(m[2]-m[3]-m[6],m[3]+m[6],m[6],m[5],m[9],co) for m,co in f.to_dict().items()]
        minimum=min(row[0] for row in bag);a0=bag[0][1]
        assert all(a==a0 and not (u-minimum)%2 for u,a,*_ in bag)
        V.append(native.primitive(native.S.from_dict({((u-minimum)//2,h,k,d):q for u,_,h,k,d,q in bag}),native.SUNITS))
    strip=lambda f:native.primitive(f,native.SUNITS)
    assert strip(V[2].resultant(V[3],0))==strip((D+1)*(K*K-2*K-1)*(K*K-2*K+3)*(H*D-1))
    for axis,num,den,gate,expected in ((1,O,D,S*D-1,(3*D**2-2*D+3)*(D-1)**2),
                                       (3,-O,O,S*H-1,3*H**2-2*H+3)):
        pol=[strip(change(f,axis,num,den))/gate for f in V[2:]]
        assert strip(pol[0].resultant(pol[1],2))==strip(expected)
    assert (4081**2-2*4081-1)%P==(4113**2-2*4113+3)%P==0
    assert all(d_rank(V,kk,3)==4 for kk in (4081,4113))


@cache
def projected():
    rows=[]
    for f in native.minors():
        n=f.degrees()[3];co=[{} for _ in range(n+1)]
        for m,w in f.to_dict().items():co[m[3]][m[:3]]=w
        v=[R.from_dict(c) for c in co]
        for i in range(7-n):rows.append([rz]*i+v+[rz]*(6-i-n))
    assert len(rows)==98
    return [[[sum((rows[j][i] for j in sel),rz) for i in range(7)] for sel in group] for group in SELECTIONS]


def det_remainder(matrix,mod):
    degree=mod.degree(); modulus=sum((rk**i*mod[i] for i in range(len(mod))),rz)
    product_table=[]
    for i in range(2*degree-1):
        reduced=fmpq_poly([0]*i+[1])%mod;product_table.append([int(reduced[j]) for j in range(degree)])
    def encoded(f):
        groups=[{} for _ in range(degree)]
        for m,w in (f%modulus).to_dict().items():groups[m[2]][m[:2]]=w
        return [B.from_dict(v) for v in groups]
    def multiply(x,y):
        result=[zero]*(2*degree-1)
        for i,a in enumerate(x):
            if a:
                for j,b in enumerate(y):
                    if b:result[i+j]+=a*b
        for i in range(degree,2*degree-1):
            for j,c in enumerate(product_table[i]):
                if c:result[j]+=c*result[i]
        return result[:degree]
    states={0:[one]+[zero]*(degree-1)}
    for row in matrix:
        entries=[encoded(v) for v in row];nxt={}
        for mask,previous in states.items():
            for j,word in enumerate(entries):
                bit=1<<j
                if bit&mask or not any(word):continue
                target=nxt.setdefault(mask|bit,[zero]*degree)
                sign=(-1)**((mask>>(j+1)).bit_count())
                for i,co in enumerate(multiply(previous,word)):target[i]+=sign*co
        states=nxt
    return next(iter(states.values()),[zero]*degree)


def residue_det(matrix):
    def image(f):
        values=[0]*(max(0,f.degrees()[2])+1)
        for m,v in f.to_dict().items():
            values[m[2]]=(values[m[2]]+int(v.numerator)*pow(int(v.denominator),-1,P)*pow(2,m[0],P)*pow(3,m[1],P))%P
        return nmod_poly(values,P)
    mat=[[image(f) for f in row] for row in matrix];div=nmod_poly([1],P);sign=1
    for i in range(6):
        j=next(j for j in range(i,7) if mat[j][i]);
        if j!=i:mat[i],mat[j]=mat[j],mat[i];sign=-sign
        p=mat[i][i]
        for row in mat[i+1:]:
            val=row[i]
            for j in range(i+1,7):
                row[j],rem=divmod(row[j]*p-val*mat[i][j],div);assert not rem
        div=p
    return sign*mat[-1][-1]


def check():
    tangent_boundary()
    t=fmpq_poly([0,1]);obstructions=(t**4,(t-1)**6,(t-2)**4,t+1,t-3,(t*t-2*t-1)**2)
    g=nmod_poly([int(v) for v in prod(obstructions)],P);res=[]
    for mat,degree in zip(projected(),(95,92)):
        n=residue_det(mat);assert n.degree()==degree
        for m in obstructions:assert not any(det_remainder(mat,m))
        caps=[max(f.degrees()[2] for f in row) for row in mat];rev=[]
        for row,cap in zip(mat,caps):
            rev.append([R.from_dict({(a,b,cap-k):v for (a,b,k),v in f.to_dict().items()}) for f in row])
        assert not any(det_remainder(rev,t**(sum(caps)-degree)))
        q,rem=divmod(n,g);assert not rem;res.append(q)
    assert res[0].gcd(res[1]).degree()==0
    # On the only allowed quadratic k-section its two d-roots give forbidden kernel coordinates.
    q=K*K-2*K-1
    for pole,cols in ((S,(0,2)),(H,(0,1))):
        for f in native.minors():assert not change(f,3,O,pole)%q
        m=[]
        for row in native.table():
            top=max(v.degrees()[3] for v in row)
            m.append([change(v,3,O,pole)*pole**(top-v.degrees()[3])%q for v in row])
        i,j=cols
        assert all(not (a[i]*b[j]-a[j]*b[i])%q for a,b in combinations(m,2))
        assert nmod_mat([[d_coeff(v,4081)[0] for v in row] for row in m],P).rank()==2
    assert d_rank(native.minors(),4081,6,nmod_poly([1,-5,6],P))==7
    print('PASS ordinary transverse parents: (s,H) image dimension at most one, including tangent boundary, two coefficient eliminants of degrees 75,72, and exceptional quadratic sections')


if __name__=='__main__':check()
