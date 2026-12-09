#!/usr/bin/env python3
"""Bounded generic six-point geometry over the actual quartic algebra.

600s/2GiB total,coordinate degree100/40000bits,scalar norms1600/250000bits,
one million quartic products.At most128 modular embeddings select pivots.
No AS conclusion is made by this geometry discovery alone.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat,nmod_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from first_I_hi_quartic_coefficient_algebra import QuarticAlgebra,decode_basis
from first_I_hi_native_quotient import encode_field


class NonIntegralSample(Exception):pass


def run():
    signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();Tvar=sp.Symbol('T');B=GaussianMultivariateFunctionField(Tvar)
    parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz');F=QuarticAlgebra(B,decode_basis(B,parent['generic_native_Groebner_basis']));T=F(B(Tvar));ii=F(B(sp.I));pp,ps,pu=linear_frame(B)
    C0,W0,R0=tensor(B,pp);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(pp,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(pp,pu)])
    field_matrix=lambda A,D,E:[[F(a)+F(b-a)*F.s+F(c-a)*F.u for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(A,D,E)]
    WP=field_matrix(W0,Ws,Wu);RP=field_matrix(R0,Rs,Ru)
    # Use the opposite hand,to match the retained37-adic h=i seed.
    R=[[row[4*j+i]for i in range(4)for j in range(4)]for row in RP];W=[[F.zero for _ in range(16)]for _ in range(16)]
    for word in itertools.product(range(4),repeat=4):rev=word[::-1];W[4*word[0]+word[1]][4*word[2]+word[3]]=-WP[4*rev[0]+rev[1]][4*rev[2]+rev[3]]
    Q=NativeQuadraticFunctionField(F,T*(T-4));l=Q.generator;lift=lambda c:NativeQuadraticFraction(Q,F(c),F.zero);R=[[lift(c)for c in row]for row in R];one,zero=Q.one,Q.zero
    pool=[];qdata=parent['all_closed_conic_cover']['conics_monomial_coefficient_tables']
    def rational(c,p):
        c=fmpq(c)
        if int(c.denominator)%p==0:raise NonIntegralSample()
        return int(c.numerator)*pow(int(c.denominator),-1,p)%p
    def evalB(c,sample):
        p,t,im=sample['p'],sample['T'],sample['i']
        def ev(q):return sum(rational(a,p)*pow(t,int(m[0]),p)for m,a in q.to_dict().items())%p
        den=ev(c.den)
        if not den:raise NonIntegralSample()
        return(ev(c.real)+im*ev(c.imag))*pow(den,-1,p)%p
    def evalF(c,sample):
        p=sample['p'];return sum(evalB(a,sample)*pow(sample['s'],m[0],p)*pow(sample['u'],m[1],p)for a,m in zip(c.values,F.standard))%p
    def evalQ(c,sample):return(evalF(c.a,sample)+sample['l']*evalF(c.b,sample))%sample['p']
    for p in[1009,1021,1033,1069,1093]:
        imag=int(sp.sqrt_mod(-1,p,all_roots=True)[0])
        for t in[5,3,1]:
            ell=sp.sqrt_mod(t*(t-4),p,all_roots=True)
            if not ell:continue
            qs=[]
            for table in qdata:
                q=[]
                for rec in table:
                    c=sum((rational(a,p)+imag*rational(b,p))*pow(t,j,p)for j,(a,b)in enumerate(rec['coefficient']))%p;q.append((rec['monomial'],c))
                qs.append(q)
            points=[];bad=False
            for u in range(p):
                pol=[]
                for q in qs:
                    cs=[0,0,0]
                    for m,c in q:cs[m[0]]=(cs[m[0]]+c*pow(u,m[1],p))%p
                    pol.append(nmod_poly(cs,p))
                h=pol[0].gcd(pol[1])
                if not h:bad=True;break
                if h.degree()>0:
                    for f,e in h.factor()[1]:
                        if f.degree()==1:points.append((-int(f[0])*pow(int(f[1]),-1,p)%p,u))
                if len(points)>4:bad=True;break
            if bad:continue
            for s,u in points:
                for lr in ell:
                    sample={'p':p,'T':t,'i':imag,'s':s,'u':u,'l':int(lr)}
                    try:
                        for g in F.api.basis:
                            if sum(evalB(c,sample)*pow(s,m[0],p)*pow(u,m[1],p)for m,c in g.items())%p:raise NonIntegralSample()
                    except NonIntegralSample:continue
                    pool.append(sample)
                    if len(pool)>=128:break
    assert pool,'bounded modular embedding search has no point';pool=pool[:128]
    print('HI_QUARTIC_POINT_GEOMETRY_INPUT',len(pool),'multiplications',F.multiplications,'seconds',time.monotonic()-start,flush=True)
    H=None
    def sample(c,point):
        if H is None:return evalQ(c,point)
        return(evalQ(c.a,point)+point['h']*evalQ(c.b,point))%point['p']
    def total(values):
        out=H.zero if H is not None else zero
        for value in values:out+=value
        return out
    def exact_rref(rows,n):
        last=None
        for point in pool:
            try:data=[[sample(c,point)for c in row]for row in rows]
            except NonIntegralSample:continue
            p=point['p'];k=0;trace=[]
            for col in range(n):
                hit=next((j for j in range(k,len(data))if data[j][col]),None)
                if hit is None:continue
                trace.append((k,hit,col));data[k],data[hit]=data[hit],data[k];iv=pow(data[k][col],-1,p);data[k]=[c*iv%p for c in data[k]]
                for j in range(len(data)):
                    if j!=k and data[j][col]:a=data[j][col];data[j]=[(x-a*y)%p for x,y in zip(data[j],data[k])]
                k+=1
                if k==len(data):break
            A=[row[:]for row in rows]
            try:
                for k,hit,col in trace:
                    A[k],A[hit]=A[hit],A[k];iv=(H.one if H is not None else one)/A[k][col];A[k]=[c*iv for c in A[k]]
                    for j in range(len(A)):
                        if j!=k and A[j][col]:a=A[j][col];A[j]=[x-a*y for x,y in zip(A[j],A[k])]
            except ZeroDivisionError as error:last=repr(error);continue
            if any(c for row in A[len(trace):]for c in row):last='unlucky modular rank';continue
            return A,len(trace),[col for k,hit,col in trace]
        raise AssertionError('No successful integral pivot sample:'+str(last))
    def null(rows,n):
        A,r,piv=exact_rref(rows,n);out=[];zz=H.zero if H is not None else zero;oo=H.one if H is not None else one
        for j in range(n):
            if j in piv:continue
            row=[zz]*n;row[j]=oo
            for i,col in enumerate(piv):row[col]=-A[i][j]
            assert all(not total(a*b for a,b in zip(row,raw))for raw in rows);out.append(row)
        return out
    up=[zero,one,(-lift(T)+l)/2,zero];um=[zero,one,(-lift(T)-l)/2,zero]
    mu=[[total(R[k][4*a+b]*up[b]for b in range(4))for a in range(4)]for k in range(6)];ann=null(list(map(list,zip(*mu))),6);assert len(ann)==3
    constraints=[[total(v[k]*total(R[k][4*i+a]*um[i]for i in range(4))for k in range(6))for a in range(4)]for v in ann]
    assert len(null(constraints,4))==3 and all(not row[1]and not row[2]for row in constraints);equation=next(row for row in constraints if any(row))
    if equation[3]:a0,d0=one,-equation[0]/equation[3]
    else:assert equation[0];a0,d0=zero,one
    print('HI_GENERIC_NIL_COLON_PLANE_POSITIVE','multiplications',F.multiplications,'seconds',time.monotonic()-start,flush=True)
    def add(a,b):
        out=dict(a)
        for m,c in b.items():
            v=out.get(m,zero)+c
            if v:out[m]=v
            else:out.pop(m,None)
        return out
    def scale(a,c):return{m:x*c for m,x in a.items()if x*c}
    def mul(a,b):
        out={}
        for ma,ca in a.items():
            for mb,cb in b.items():
                m=tuple(x+y for x,y in zip(ma,mb));v=out.get(m,zero)+ca*cb
                if v:out[m]=v
                else:out.pop(m,None)
        return out
    point=[{(0,0):a0},{(1,0):one},{(0,1):one},{(0,0):d0}];M=[[{}for j in range(6)]for i in range(4)]
    for i,j in itertools.product(range(4),range(6)):
        for k in range(4):M[i][j]=add(M[i][j],scale(point[k],R[j][4*i+k]))
    wedge={():{(0,0):one}}
    for i in range(4):
        out={}
        for cols in itertools.combinations(range(6),i+1):
            q={}
            for k,j in enumerate(cols):
                if cols[:k]+cols[k+1:]in wedge:q=add(q,scale(mul(wedge[cols[:k]+cols[k+1:]],M[i][j]),Q(-1 if(i+k)%2 else 1)))
            if q:out[cols]=q
        wedge=out
        print('HI_GENERIC_POINT_EXTERIOR',i+1,len(wedge),'multiplications',F.multiplications,'seconds',time.monotonic()-start,flush=True)
    polys=list(wedge.values());mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));A,rank,piv=exact_rref([[q.get(m,zero)for m in mons]for q in polys],len(mons));rows=[{m:c for m,c in zip(mons,row)if c}for row in A[:rank]]
    line=next(q for q in rows if q and all(sum(m)<=1 for m in q));swap=not line.get((1,0))
    if swap:rows=[{(b,a):c for(a,b),c in q.items()}for q in rows];line={(b,a):c for(a,b),c in line.items()}
    ell0=-line.get((0,0),zero)/line[(1,0)];ell1=-line.get((0,1),zero)/line[(1,0)];quad=next(q for q in rows if q.get((0,2))and all(sum(m)<=2 for m in q)and not q.get((2,0))and not q.get((1,1)))
    bq=(quad.get((0,1),zero)+quad.get((1,0),zero)*ell1)/quad[(0,2)];cq=(quad.get((0,0),zero)+quad.get((1,0),zero)*ell0)/quad[(0,2)]
    print('HI_GENERIC_PLANE_TWO_POINT_QUADRATIC','rank',rank,'multiplications',F.multiplications,'seconds',time.monotonic()-start,flush=True)
    HQ=NativeQuadraticFunctionField(Q,bq*bq-4*cq);H=HQ;lh=lambda c:NativeQuadraticFraction(H,Q(c),Q.zero)
    poolH=[]
    for point in pool:
        try:value=evalQ(H.square,point)
        except NonIntegralSample:continue
        for root in sp.sqrt_mod(value,point['p'],all_roots=True):poolH.append(dict(point,h=int(root)))
    pool=poolH[:128];assert pool,'no bounded modular point of the last quadratic extension'
    qq=(-lh(bq)+H.generator)/2;xx,yy=(qq,lh(ell0)+lh(ell1)*qq)if swap else(lh(ell0)+lh(ell1)*qq,qq);psi0=[lh(a0),xx,yy,lh(d0)]
    assert all(not total(lh(c)*xx**m[0]*yy**m[1]for m,c in q.items())for q in polys)
    RH=[[lh(c)for c in row]for row in R]
    def nextpoint(v):
        M=[[total(RH[k][4*i+j]*v[j]for j in range(4))for k in range(6)]for i in range(4)];out=null(list(map(list,zip(*M))),4);assert len(out)==1;return out[0]
    cycle=[psi0]
    for j in range(3):cycle.append(nextpoint(cycle[-1]));print('HI_GENERIC_POINT_CYCLE_STEP',j+1,'seconds',time.monotonic()-start,flush=True)
    last=nextpoint(cycle[-1]);assert all(not(last[i]*psi0[j]-last[j]*psi0[i])for i,j in itertools.combinations(range(4),2))
    points=[[lh(c)for c in v]for v in[up,um]]+cycle;WH=[[lh(Q(c))for c in row]for row in W]
    print('HI_GENERIC_SIX_POINT_GEOMETRY_POSITIVE','multiplications',F.multiplications,'seconds',time.monotonic()-start,flush=True)
    return B,F,Q,H,points,WH,pool,evalB,evalF,evalQ


if __name__=='__main__':
    run()
