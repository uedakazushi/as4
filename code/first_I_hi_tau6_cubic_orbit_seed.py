#!/usr/bin/env python3
"""Targeted colon-orbit certificate for the T6 cubic component at p73.

120s/2GiB,p73 only;at most64 visited hyperplanes.
At most394420 lines,32*(73^2+73+1) plane edges;no full hyperplane inventory.
The fixedF13 Gaussian-seed driver and its smaller bounds are unchanged.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration

def search(F,basis,mu,work):
    dims=[1,4,6,4,1];ideals={};edges={};zero=();clock=time.monotonic();counts={}
    def canonical(rows):
        if not rows:return()
        A,rank,_=F.rref([list(row)for row in rows]);return tuple(tuple(row)for row in A[:rank])
    def vecmul(degree,index,x):
        result=[0]*dims[degree+1]
        for a,c in enumerate(x):
            if c:
                for j,v in enumerate(mu[degree][index][a]):result[j]=F.add(result[j],F.mul(c,v))
        return result
    def ideal(U):
        if U not in ideals:
            result=[()for d in range(5)];result[1]=U
            for d in[2,3,4]:result[d]=canonical([vecmul(d-1,i,x)for x in U for i in range(dims[d-1])])
            ideals[U]=result
        return ideals[U]
    def reduce(v,S):
        v=list(v)
        for row in S:
            pivot=next(j for j,c in enumerate(row)if c);c=v[pivot]
            if c:v=[F.sub(a,F.mul(c,b))for a,b in zip(v,row)]
        return v
    def nullspace(rows,n):
        if not rows:return canonical([[int(i==j)for j in range(n)]for i in range(n)])
        A,rank,piv=F.rref(rows);free=[j for j in range(n)if j not in piv];out=[]
        for j in free:
            v=[0]*n;v[j]=1
            for i,p in enumerate(piv):v[p]=F.neg(A[i][j])
            out.append(v)
        return canonical(out)
    def colon(J,x):
        I=ideal(J);images=[reduce(vecmul(1,i,x),I[2])for i in range(4)];W=nullspace(list(map(list,zip(*images))),4);K=ideal(W)
        if not W:return None
        dimensions=[len(W)]
        for d in[2,3]:
            rows=[reduce(vecmul(d,i,x),I[d+1])for i in range(dims[d])];rank=F.rref(rows)[1];dimensions.append(dims[d]-rank)
        dimensions.append(1)
        if dimensions!=[len(K[d])for d in range(1,5)]:return None
        return W
    def projective(n):
        for first in range(n):
            for rest in itertools.product(range(F.order),repeat=n-first-1):yield(0,)*first+(1,)+rest
    def extensions(J):
        piv=[next(j for j,c in enumerate(row)if c)for row in J];free=[j for j in range(4)if j not in piv]
        for line in projective(len(free)):
            x=[0]*4
            for j,c in zip(free,line):x[j]=c
            yield canonical(list(J)+[x]),tuple(x)
    def prune(table):
        live=set(table)
        while True:
            bad={U for U,options in table.items()if U in live and not any(K in live for J,x,K in options)}
            if not bad:break
            live-=bad
        return{U:next(option for option in table[U]if option[2]in live)for U in live}
    line_edges={}
    for vector in projective(4):
        U=(vector,);W=colon(zero,vector)
        if W is not None and len(W)==1:line_edges[U]=[(zero,vector,W)]
    good=prune(line_edges);assert len(good)<=32,'32goodline gate';counts['all_valid_line_edges']=len(line_edges);counts['closed_good_lines']=len(good);edges.update(good);print('KOSZUL_FILTER_LINES',counts,'seconds',time.monotonic()-clock,flush=True)
    for target_dimension in[2]:
        table={}
        parents=[U for U in good if len(U)==target_dimension-1]
        for J in parents:
            for U,x in extensions(J):
                W=colon(J,x)
                if W is not None and len(W)==target_dimension:table.setdefault(U,[]).append((J,x,W))
        good=prune(table);assert len(good)<=128,'128goodhigherideal gate';edges.update(good);counts['good_dimension'+str(target_dimension)]=len(good);print('KOSZUL_FILTER_LAYER',target_dimension,'nodes',len(table),'closed',len(good),'seconds',time.monotonic()-clock,flush=True)
        (work/('layer'+str(target_dimension)+'.json')).write_text(json.dumps({'nodes':len(table),'closed':len(good),'counts':counts},indent=2)+'\n')
    planes=[J for J in good if len(J)==2];assert planes
    visiting=set();failed=set();seen=set();hyper={}
    def parents(U):return[J for J in planes if all(not any(reduce(v,U))for v in J)]
    def orbit(U):
        if U in visiting:return True
        if U in failed:return False
        seen.add(U);assert len(seen)<=64,'64targetedhyperplane gate'
        visiting.add(U)
        for J in parents(U):
            x=next(v for v in U if any(reduce(v,J)));K=colon(J,x)
            if K is None or len(K)!=3:continue
            hyper[U]=(J,x,K)
            if orbit(K):return True
        visiting.remove(U);failed.add(U);hyper.pop(U,None);return False
    root=None
    for J in planes:
        for k in range(4):
            x=tuple(int(j==k)for j in range(4));U=canonical(list(J)+[x])
            if len(U)==3 and orbit(U):root=U;break
        if root is not None:break
    assert root is not None,'No positive targeted colon orbit in declared64vertex budget'
    edges.update(hyper);counts['targeted_hyperplane_vertices']=len(seen);counts['positive_hyperplane_path_and_cycle']=len(hyper)
    print('TARGETED_HYPERPLANE_COLON_ORBIT',counts,flush=True)
    full=canonical([[int(i==j)for j in range(4)]for i in range(4)]);x=next(tuple(int(i==j)for j in range(4))for i in range(4)if any(reduce(tuple(int(i==j)for j in range(4)),root)))
    assert colon(root,x)==full;choice=(root,x,full)
    edges[full]=choice;pending=[full];selected={}
    while pending:
        U=pending.pop()
        if not U or U in selected:continue
        J,x,K=edges[U];assert colon(J,x)==K;selected[U]=(J,x,K);pending.extend([J,K])
    ordered=[zero]+sorted(selected,key=lambda U:(len(U),U));numbers={U:i for i,U in enumerate(ordered)};certificate=[]
    for U in ordered[1:]:
        J,x,K=selected[U];certificate.append({'ideal':numbers[U],'linear_subspace_basis':[list(row)for row in U],'graded_ideal_dimensions':[len(ideal(U)[d])for d in range(5)],'parent':numbers[J],'new_generator':list(x),'colon':numbers[K]})
    return {'status':'POSITIVE_FINITE_TAU6_CUBIC_KOSZUL_FILTRATION_DISCOVERY','counts':counts,'radical_ideal':numbers[full],'ideals':certificate,'seconds':time.monotonic()-clock}


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);p,ps,pu=linear_frame(B);C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,pu)]);attempts=[]
    for prime in[73]:
        im=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);F=PrimeField(prime)
        def scalar(c):return F.scalar(fmpq(c))
        def ev(c):
            def poly(q):return sum(scalar(a)*pow(6,int(m[0]),prime)for m,a in q.to_dict().items())%prime
            den=poly(c.den);assert den
            return(poly(c.real)+im*poly(c.imag))*pow(den,-1,prime)%prime
        def rational(a,b):return a*pow(b,-1,prime)%prime
        roots=[]
        for sv in range(prime):
            f=(sv**3+rational(415-311*im,406)*sv**2+rational(-392-313*im,406)*sv-rational(125+37*im,812))%prime
            if not f:roots.append(sv)
        print('TAU6_CUBIC_PRIME_ROOTS',prime,im,roots,flush=True)
        for sv in roots:
            uv=(-rational(637-476*im,1780)*sv**3+rational(431-58*im,1780)*sv**2+rational(414-5977*im,3560)*sv+rational(147-726*im,3560))%prime
            W=[[(ev(a)+(ev(b)-ev(a))*sv+(ev(c)-ev(a))*uv)%prime for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(W0,Ws,Wu)];pointstart=time.monotonic();signal.alarm(max(1,min(120,int(120-(time.monotonic()-start)))));work=ROOT/('work/first_I_hi_tau6_cubic_orbit_p'+str(prime)+'_s'+str(sv));work.mkdir(exist_ok=True)
            basis,NF,mu,checks=apolar(F,W);found=search(F,basis,mu,work);found.pop('seconds',None);attempts.append({'p':prime,'i':im,'s':sv,'u':uv,'status':found['status'],'counts':found['counts']})
            if found['status'].startswith('POSITIVE'):
                colons=check_filtration(F,basis,NF,mu,found);signal.alarm(0);r={'status':'TAU6_CUBIC_COMPONENT_POSITIVE_TARGETED_COLON_ORBIT_KOSZUL_SEED','prime':prime,'i':im,'s':sv,'u':uv,'actual_original_finite_tensor':W,'quadratic_apolar_checks':checks,'full_filtration':found,'all_full_colons':colons,'attempts':attempts};print(r['status'],prime,'seconds',time.monotonic()-start,flush=True);return r
            signal.alarm(max(1,int(120-(time.monotonic()-start))))
    signal.alarm(0);return {'status':'TAU6_CUBIC_COMPONENT_NO_POSITIVE_SEED_IN_DECLARED_PRIMES','attempts':attempts,'limits':'No NONAS conclusion follows.'}


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_tau6_cubic_orbit_prime_seed.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
