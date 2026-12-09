#!/usr/bin/env python3
"""Finite characteristic h1/T1 geometry,without projective enumeration.

120s/prime,2GiB,at most two quadratic extensions and256 nonsquare trials.
The generic QQ(T) reverse-minor stop is not resumed:all arithmetic here is
in declared finite fields and the input is the original T1,k^2=6 tensor.
"""
import argparse,itertools,json,resource,signal,time
from first_I_tau_line_h1_quadratic_tensor import construct
from flint import nmod_poly
from first_I_reflected_regular_points import ROOT,archive
from finite_quadratic_field_tower import PrimeField,extend_for_sqrt
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration


def compute(prime,kappa):
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();assert prime in[29];tau=1;assert kappa*kappa%prime==6
    B,K,T,ii,s,u,z,C,W,R=construct();p=prime;imag=next(x for x in range(p)if(x*x+1)%p==0)
    def base(c):
        def reduced(q):
            data=q.to_dict();values=[]
            for j in range(max((int(m[0])for m in data),default=-1)+1):
                a=data.get((j,),0)
                from flint import fmpq
                a=fmpq(a);assert int(a.denominator)%p
                values.append(int(a.numerator)*pow(int(a.denominator),-1,p)%p)
            return nmod_poly(values,p)
        numerator=reduced(c.real)+imag*reduced(c.imag);denominator=reduced(c.den)
        common=numerator.gcd(denominator);numerator=numerator//common;denominator=denominator//common
        assert denominator(1),'the actual Gaussian branch still has a pole'
        return int(numerator(1))*pow(int(denominator(1)),-1,p)%p
    def ev(c):a,b=base(c.a),base(c.b);return(a+kappa*b)%p
    RR=[[ev(c)for c in row]for row in R];WW=[[ev(c)for c in row]for row in W]
    F=PrimeField(p);F,ell=extend_for_sqrt(F,F.scalar(-3));assert F.order<=p**2
    def total(values):
        result=0
        for c in values:result=F.add(result,c)
        return result
    def null(rows,n):
        A,r,piv=F.rref(rows);out=[]
        for j in range(n):
            if j in piv:continue
            row=[0]*n;row[j]=1
            for i,k in enumerate(piv):row[k]=F.neg(A[i][j])
            assert all(not total(F.mul(a,b)for a,b in zip(row,raw))for raw in rows)
            out.append(row)
        return out
    half=F.inv(F.scalar(2));up=[0,1,F.mul(F.add(F.scalar(-tau),ell),half),0];um=[0,1,F.mul(F.sub(F.scalar(-tau),ell),half),0]
    M=[[total(F.mul(RR[k][4*a+b],up[b])for b in range(4))for a in range(4)]for k in range(6)]
    ann=null(list(map(list,zip(*M))),6);assert len(ann)==3
    constraints=[[total(F.mul(v[k],total(F.mul(RR[k][4*i+a],um[i])for i in range(4)))for k in range(6))for a in range(4)]for v in ann]
    assert len(null(constraints,4))==3 and all(not row[1]and not row[2]for row in constraints)
    equation=next(row for row in constraints if any(row))
    if equation[3]:a0,d0=1,F.neg(F.mul(equation[0],F.inv(equation[3])))
    else:assert equation[0];a0,d0=0,1
    assert all(not F.add(F.mul(row[0],a0),F.mul(row[3],d0))for row in constraints)
    def add(a,b):
        out=dict(a)
        for m,c in b.items():
            v=F.add(out.get(m,0),c)
            if v:out[m]=v
            else:out.pop(m,None)
        return out
    def scale(a,c):return{m:F.mul(x,c)for m,x in a.items()if F.mul(x,c)}
    def mul(a,b):
        out={}
        for ma,ca in a.items():
            for mb,cb in b.items():
                m=tuple(x+y for x,y in zip(ma,mb));v=F.add(out.get(m,0),F.mul(ca,cb))
                if v:out[m]=v
                else:out.pop(m,None)
        return out
    point=[{(0,0):a0},{(1,0):1},{(0,1):1},{(0,0):d0}]
    M=[[{}for j in range(6)]for i in range(4)]
    for i,j in itertools.product(range(4),range(6)):
        for k in range(4):M[i][j]=add(M[i][j],scale(point[k],RR[j][4*i+k]))
    wedge={():{(0,0):1}}
    for i in range(4):
        out={}
        for cols in itertools.combinations(range(6),i+1):
            q={}
            for k,j in enumerate(cols):
                if cols[:k]+cols[k+1:]in wedge:q=add(q,scale(mul(wedge[cols[:k]+cols[k+1:]],M[i][j]),F.scalar(-1 if(i+k)%2 else 1)))
            if q:out[cols]=q
        wedge=out
    polys=list(wedge.values());mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));A,rank,piv=F.rref([[q.get(m,0)for m in mons]for q in polys])
    rows=[{m:c for m,c in zip(mons,row)if c}for row in A[:rank]]
    line=next(q for q in rows if q and all(sum(m)<=1 for m in q));eliminate=0 if line.get((1,0))else 1
    lead=line[(1,0)if eliminate==0 else(0,1)];constant=F.neg(F.mul(line.get((0,0),0),F.inv(lead)));linear=F.neg(F.mul(line.get((0,1)if eliminate==0 else(1,0),0),F.inv(lead)))
    def trim(q):
        while q and not q[-1]:q.pop()
        return q
    def pmul(a,b):
        out=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):out[i+j]=F.add(out[i+j],F.mul(x,y))
        return trim(out)
    def remainder(a,b):
        a=a[:];iv=F.inv(b[-1])
        while len(a)>=len(b):
            c=F.mul(a[-1],iv);shift=len(a)-len(b)
            for j,x in enumerate(b):a[j+shift]=F.sub(a[j+shift],F.mul(c,x))
            trim(a)
        return a
    def gcd(a,b):
        while b:a,b=b,remainder(a,b)
        iv=F.inv(a[-1]);return[F.mul(c,iv)for c in a]
    univariate=[]
    for q in polys:
        coeff=[0]*5
        for m,c in q.items():
            term=[1]
            for k,e in enumerate(m):
                for repeat in range(e):term=pmul(term,[constant,linear]if k==eliminate else[0,1])
            for j,v in enumerate(term):coeff[j]=F.add(coeff[j],F.mul(c,v))
        coeff=trim(coeff)
        if coeff:univariate.append(coeff)
    g=[]
    for q in univariate:g=q if not g else gcd(g,q)
    assert len(g)==3,'finite plane points must have a genuine quadratic equation'
    iv=F.inv(g[2]);bq,cq=F.mul(g[1],iv),F.mul(g[0],iv);disc=F.sub(F.mul(bq,bq),F.mul(F.scalar(4),cq));F,root=extend_for_sqrt(F,disc);assert len(F.tower)<=2
    qq=F.mul(F.add(F.neg(bq),root),F.inv(F.scalar(2)));xy=[F.add(constant,F.mul(linear,qq)),qq]if eliminate==0 else[qq,F.add(constant,F.mul(linear,qq))]
    def normalize(v):
        c=next(c for c in v if c);iv=F.inv(c);return[F.mul(x,iv)for x in v]
    psi0=normalize([a0]+xy+[d0])
    for q in polys:assert not total(F.mul(c,F.mul(F.power(xy[0],m[0]),F.power(xy[1],m[1])))for m,c in q.items())
    def nextpoint(v):
        M=[[total(F.mul(RR[k][4*i+j],v[j])for j in range(4))for k in range(6)]for i in range(4)];out=null(list(map(list,zip(*M))),4);assert len(out)==1
        return normalize(out[0])
    cycle=[psi0]
    for n in range(3):cycle.append(nextpoint(cycle[-1]))
    assert nextpoint(cycle[-1])==psi0
    points=[normalize(up),normalize(um)]+cycle;assert len({tuple(row)for row in points})==6
    ref=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json');spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};filtration=[]
    for j in sorted((j for j in spaces if j),key=lambda j:(len(spaces[j]),j)):
        canonical,r,piv=F.rref(spaces[j]);assert r==len(spaces[j]);parent,letter,colon=ref['filtration'][str(j)]
        dims={1:[0,1,3,3,1],2:[0,2,5,4,1],3:[0,3,6,4,1],4:[0,4,6,4,1]}[r]
        filtration.append({'ideal':j,'linear_subspace_basis':canonical[:r],'graded_ideal_dimensions':dims,'parent':parent,'new_generator':points[letter],'colon':colon})
    filtration={'ideals':filtration,'radical_ideal':36};basis,NF,mu,checks=apolar(F,WW);colons=check_filtration(F,basis,NF,mu,filtration);assert len(colons)==11
    signal.alarm(0);report={'status':'F2_REGULAR_COMPLEX_BRANCH_FINITE_KOSZUL_SEED_BY_LOCAL_CANCELLATION','prime':p,'i_residue':imag,'field_order':F.order,'quadratic_field_tower':F.tower,'actual_original_tensor':WW,'six_point_geometry':points,'full_filtration':filtration,'quadratic_apolar_checks':checks,'all11_full_colons':colons,'parameter_point':[tau,imag,kappa]}
    print(report['status'],'p',p,'order',F.order,'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--prime',type=int,required=True);parser.add_argument('--kappa',type=int,required=True);args=parser.parse_args();report=compute(args.prime,args.kappa);out=ROOT/'work'/('first_I_h1_F2_local_p'+str(args.prime)+'_k'+str(args.kappa)+'.json');assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n')
