"""Finite positive Koszul-filtration search over a declared finite field.
No AS conclusion from a negative search.120s/field,2GiB enforced by caller.
"""
import itertools,json,time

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
