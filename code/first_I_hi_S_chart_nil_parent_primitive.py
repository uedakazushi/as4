#!/usr/bin/env python3
"""Primitive E2 quotient bases and positive two-plane kernels for actual hi.

600s/2GiB total,coordinate degree100/40000bits,scalar norms1600/250000bits,
one million quartic products.At most128 modular embeddings select pivots.
No AS conclusion follows from this small-matrix kernel discovery alone.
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
from first_I_hi_S_chart_native_order import compute as S_chart


class NonIntegralSample(Exception):pass


def run():
    signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();Tvar=sp.Symbol('T');B=GaussianMultivariateFunctionField(Tvar)
    parent=S_chart();signal.alarm(max(1,int(600-(time.monotonic()-start))));F=QuarticAlgebra(B,decode_basis(B,parent['generic_native_Groebner_basis']));T=F(B(Tvar));ii=F(B(sp.I));pp,ps,pu=linear_frame(B)
    C0,W0,R0=tensor(B,pp);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(pp,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(pp,pu)])
    field_matrix=lambda A,D,E:[[F(b-a)+F(c-a)*F.s+F(a)*F.u for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(A,D,E)]
    WP=field_matrix(W0,Ws,Wu);RP=field_matrix(R0,Rs,Ru)
    # Use the opposite hand,to match the retained37-adic h=i seed.
    R=[[row[4*j+i]for i in range(4)for j in range(4)]for row in RP];W=[[F.zero for _ in range(16)]for _ in range(16)]
    for word in itertools.product(range(4),repeat=4):rev=word[::-1];W[4*word[0]+word[1]][4*word[2]+word[3]]=-WP[4*rev[0]+rev[1]][4*rev[2]+rev[3]]
    Q=NativeQuadraticFunctionField(F,T*(T-4));l=Q.generator;lift=lambda c:NativeQuadraticFraction(Q,F(c),F.zero);R=[[lift(c)for c in row]for row in R];one,zero=Q.one,Q.zero
    pool=[];qdata=parent['original_conic_tables']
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
                    c=sum((rational(a,p)+imag*rational(b,p))*pow(t,j,p)for j,(a,b)in enumerate(rec['coefficient']))%p;q.append((tuple(rec['monomial'][1:]),c))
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
    reports=[];internal=[]
    def enc(c):return[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    for name,v in[('up',up),('um',um)]:
        mu=[[total(R[k][4*a+b]*v[b]for b in range(4))for a in range(4)]for k in range(6)];ann=null(list(map(list,zip(*mu))),6);assert len(ann)==3
        N=[[total(z[k]*total(R[k][4*i+a]*v[i]for i in range(4))for k in range(6))for a in range(4)]for z in ann];assert all(not total(a*b for a,b in zip(row,v))for row in N)
        chosen=None
        for i,j in itertools.combinations(range(3),2):
            d=N[i][2]*N[j][3]-N[i][3]*N[j][2]
            if d:chosen=i,j,d;break
        assert chosen;i,j,d=chosen;eta=[d,zero,-N[i][0]*N[j][3]+N[i][3]*N[j][0],-N[i][2]*N[j][0]+N[i][0]*N[j][2]]
        assert all(not total(a*b for a,b in zip(row,eta))for row in N),'The proposed canonical same-nil plane is not generic'
        print('HI_PRIMITIVE_NIL_PARENT_POSITIVE2KERNEL',name,'products',F.multiplications,'seconds',time.monotonic()-start,flush=True)
        reports.append({'nil':name,'primitive_original_annihilator_rows':[[enc(c)for c in row]for row in ann],'same_nil_preimage_matrix':[[enc(c)for c in row]for row in N],'actual2minor_rows':[i,j],'projective_second_kernel_vector':[enc(c)for c in eta],'both_full_original_kernel_products_zero':True});internal.append((ann,N,eta))
    signal.alarm(0);return {'status':'HI_S_CHART_CANONICAL_NIL_PARENT_TWO_PLANES_POSITIVE_KERNELS','reports':reports,'products':F.multiplications,'limits':['No complete plane or hyperplane Koszul orbit has yet been proved.']},(B,F,Q,up,um,R,W,internal,pool,evalB,evalF,evalQ)


if __name__=='__main__':
    report,data=run();out=ROOT/'work/first_I_hi_S_chart_nil_parent_primitive.json';assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n')
