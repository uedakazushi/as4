#!/usr/bin/env python3
"""Finite F9 quadratic-dual/Koszul-filtration seed search.

Declared finite layers:820 lines,at most820*91 plane edges and7462*10
hyperplane edges. 120s/2GiB. Only a verified finite positive filtration
proves Koszul;no inference from a negative search or low-degree agreement.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_F9_seed import F9


def original_tensor(F,values):
    family=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');ctx=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1];C=[[0]*12 for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):
        out=0
        for k,text in enumerate(row):
            for m,c in fmpq_mpoly(text,ctx).to_dict().items():
                e=int(m[2])+b[k]+fw[i]+fw[j];assert e%2==0;out=F.add(out,F.mul(F.scalar(c)*pow(2,e//2,3)%3,values[k]))
        C[i][j]=out;C[j][i]=F.neg(out)
    frame=[[0]*16 for i in range(12)];specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,1),(13,1),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,2),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,2),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2)),(6,1),(9,1)]]
    for i,row in enumerate(specs):
        for j,c in row:frame[i][j]=F.scalar(c)
    gw=[0,1,0,1]
    for i,(a,bb)in enumerate(itertools.combinations(range(4),2),6):frame[i][4*a+bb]=F.mul(3,pow(2,(gw[a]+gw[bb]-fw[i])//2,3));frame[i][4*bb+a]=F.neg(frame[i][4*a+bb])
    return F.matmul(F.matmul(list(map(list,zip(*frame))),C),frame)


def apolar(F,W):
    basis={0:[()],1:[(i,)for i in range(4)]};NF={0:{():(1,)},1:{(i,):tuple(int(i==j)for j in range(4))for i in range(4)}}
    def tensor(word):return W[4*word[0]+word[1]][4*word[2]+word[3]]
    for d in[2,3,4]:
        words=list(itertools.product(range(4),repeat=d));tails=list(itertools.product(range(4),repeat=4-d));images=[[tensor(word+tail)for tail in tails]for word in words]
        _,rank,selected=F.rref(list(map(list,zip(*images))));basis[d]=[words[i]for i in selected];B=[images[i]for i in selected];_,rr,piv=F.rref(B);assert rr==rank
        S=[[row[j]for j in piv]for row in B];aug=[row+[int(i==j)for j in range(rank)]for i,row in enumerate(S)];R,r,_=F.rref(aug);assert r==rank;inverse=[row[rank:]for row in R]
        NF[d]={}
        for word,image in zip(words,images):
            v=[image[j]for j in piv];out=[]
            for j in range(rank):
                value=0
                for i in range(rank):value=F.add(value,F.mul(v[i],inverse[i][j]))
                out.append(value)
            NF[d][word]=tuple(out)
        assert all(NF[d][word]==tuple(int(i==j)for j in range(rank))for i,word in enumerate(basis[d]))
    assert[len(basis[d])for d in range(5)]==[1,4,6,4,1]
    relations=[]
    for word,nf in NF[2].items():
        relation={word:1}
        for b,c in zip(basis[2],nf):relation[b]=F.sub(relation.get(b,0),c)
        relation={w:c for w,c in relation.items()if c}
        if relation:relations.append(relation)
    assert len(relations)==10
    checks=[]
    for d in[3,4,5]:
        width=len(basis[d-1])*4;rows=[]
        for prefix in basis[d-2]:
            for r in relations:
                row=[0]*width
                for(a,b),c in r.items():
                    for h,v in enumerate(NF[d-1][prefix+(a,)]):row[4*h+b]=F.add(row[4*h+b],F.mul(c,v))
                rows.append(row)
        rank=F.rref(rows)[1];expected=0 if d==5 else len(basis[d]);assert width-rank==expected
        checks.append({'degree':d,'all_sources':len(rows),'border':width,'rank':rank,'quotient_dimension':expected})
    for d in[1,2,3]:
        M=[[NF[4][a+b][0]for b in basis[4-d]]for a in basis[d]];assert F.rref(M)[1]==len(basis[d])
    mu={d:[[NF[d+1][word+(a,)]for a in range(4)]for word in basis[d]]for d in range(4)}
    return basis,NF,mu,checks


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
            for rest in itertools.product(range(9),repeat=n-first-1):yield(0,)*first+(1,)+rest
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
    good=prune(line_edges);counts['all_valid_line_edges']=len(line_edges);counts['closed_good_lines']=len(good);edges.update(good);print('KOSZUL_FILTER_LINES',counts,'seconds',time.monotonic()-clock,flush=True)
    for target_dimension in[2,3]:
        table={}
        parents=[U for U in good if len(U)==target_dimension-1]
        for J in parents:
            for U,x in extensions(J):
                W=colon(J,x)
                if W is not None and len(W)==target_dimension:table.setdefault(U,[]).append((J,x,W))
        good=prune(table);edges.update(good);counts['good_dimension'+str(target_dimension)]=len(good);print('KOSZUL_FILTER_LAYER',target_dimension,'nodes',len(table),'closed',len(good),'seconds',time.monotonic()-clock,flush=True)
        (work/('layer'+str(target_dimension)+'.json')).write_text(json.dumps({'nodes':len(table),'closed':len(good),'counts':counts},indent=2)+'\n')
    full=canonical([[int(i==j)for j in range(4)]for i in range(4)]);choice=None
    for J in good:
        if len(J)!=3:continue
        U,x=next(extensions(J));assert U==full
        if colon(J,x)==full:choice=(J,x,full);break
    if choice is None:return {'status':'FINITE_KOSZUL_FILTRATION_SEARCH_NO_POSITIVE_CERTIFICATE','counts':counts}
    edges[full]=choice;pending=[full];selected={}
    while pending:
        U=pending.pop()
        if not U or U in selected:continue
        J,x,K=edges[U];assert colon(J,x)==K;selected[U]=(J,x,K);pending.extend([J,K])
    ordered=[zero]+sorted(selected,key=lambda U:(len(U),U));numbers={U:i for i,U in enumerate(ordered)};certificate=[]
    for U in ordered[1:]:
        J,x,K=selected[U];certificate.append({'ideal':numbers[U],'linear_subspace_basis':[list(row)for row in U],'graded_ideal_dimensions':[len(ideal(U)[d])for d in range(5)],'parent':numbers[J],'new_generator':list(x),'colon':numbers[K]})
    return {'status':'POSITIVE_FINITE_F9_KOSZUL_FILTRATION_DISCOVERY','counts':counts,'radical_ideal':numbers[full],'ideals':certificate,'seconds':time.monotonic()-clock}


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_F9_Koszul';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();seed=json.loads((ROOT/'work/first_I_simple_tau2_F9_seed/report.json').read_text());F=F9();R=seed['actual_relations']
    # Rebuild the unique apolar tensor from the original source seed rather
    # than infer it from the six-dimensional relation row space alone.
    # The seed builder is imported as data only through its saved top;here
    # recover W using the middle contraction pairing from the original run.
    W=original_tensor(F,seed['top']);(work/'original_tensor.json').write_text(json.dumps(W)+'\n');basis,NF,mu,checks=apolar(F,W);found=search(F,basis,mu,work)
    report={'status':found['status'],'quadratic_apolar_checks':checks,'degree_basis_words':{str(d):[list(w)for w in words]for d,words in basis.items()},'right_generator_multiplication':{str(d):[[list(v)for v in row]for row in rows]for d,rows in mu.items()},'filtration':found,'seconds':time.monotonic()-begin};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
