"""Exact positive affine linear flags in a number-field marker chart.

Kill the quadratic parts by verified scalar combinations of the actual
quadrics. Row-reduce only those positive affine relations,parameterize
their entire necessary solution space,and repeat. No Groebner oracle.
"""
import hashlib,json,time
from first_I_L2_small_closed_pencils import NumberFieldPolys


def digest(value):return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def rref(A,F,columns,weights=None):
    R=[row[:]for row in A];W=[row[:]for row in weights]if weights is not None else None;rank=0;piv=[]
    for j in range(columns):
        at=next((i for i in range(rank,len(R))if R[i][j]),None)
        if at is None:continue
        R[rank],R[at]=R[at],R[rank]
        if W is not None:W[rank],W[at]=W[at],W[rank]
        iv=F.inv(R[rank][j]);R[rank]=[F.mul(c,iv)for c in R[rank]]
        if W is not None:W[rank]=[F.mul(c,iv)for c in W[rank]]
        for i in range(len(R)):
            if i==rank or not R[i][j]:continue
            a=R[i][j];R[i]=[(c-F.mul(a,b))%F.G for c,b in zip(R[i],R[rank])]
            if W is not None:W[i]=[(c-F.mul(a,b))%F.G for c,b in zip(W[i],W[rank])]
        piv.append(j);rank+=1
        if rank==len(R):break
    return R,piv,W


def flags(F,frame,marker,geom,eight,source_pf,deadline):
    n=len(frame[0]);mp=next((j for j,c in enumerate(frame[marker])if c),None)
    if mp is None:return {'status':'EXACT_INTRINSIC_KERNEL_FORCES_REQUIRED_MARKER_ZERO'}
    nf=n-1;P=NumberFieldPolys(F,nf);iv=F.inv(frame[marker][mp]);other=[j for j in range(n)if j!=mp];images=[]
    for i in range(8):
        const=F.mul(frame[i][mp],iv);q=P.scalar(const)
        for h,j in enumerate(other):
            c=(frame[i][j]-F.mul(const,frame[marker][j]))%F.G
            if c:q[tuple(int(a==h)for a in range(nf))]=c
        images.append(q)
    names=('m0','m1')+tuple('s'+str(i)for i in range(6));stages=[]
    def finish(status,**kw):
        return dict(status=status,marker_index=marker,initial_kernel_dimension=n,stages=stages,final_free_variables=nf,final_affine_images=[P.encode(q)for q in images],**kw)
    while True:
        assert time.monotonic()<deadline,'number-field affine flag deadline'
        assert images[marker]==P.scalar(F.one)
        if marker==0:assert not images[1]
        Q=[P.text(s,names,images)for s in geom['adapted_quadrics']]
        assert all(sum(m)<=2 for q in Q for m in q)
        if nf==0:
            bad=next((i for i,q in enumerate(Q)if q),None)
            if bad is not None:return finish('ACTUAL_QUADRIC_NONZERO_AT_NECESSARY_POINT',quadric_index=bad,value=F.encode(Q[bad][()]))
            pp=P.text(geom['adapted_P'],names,images).get((),F.zero)
            if not pp:return finish('ACTUAL_P_ZERO_AT_NECESSARY_POINT')
            old8=[P.text(s,names,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(i)for i in range(8)),old8).get((),F.zero)for s in eight['images']]
            pf=source_pf(old9)
            if pf['nonzero_index']is not None:return finish('ACTUAL_ORIGINAL_PF_NONZERO_AT_NECESSARY_POINT',original_nine_point=[F.encode(c)for c in old9],actual_P_value=F.encode(pp),original_Pf_index=pf['nonzero_index'],original_Pf_value=F.encode(pf['value']))
            return finish('UNRESOLVED_ORIGINAL_Q_PF_CANDIDATE_POINT',original_nine_point=[F.encode(c)for c in old9],actual_P_value=F.encode(pp),all33_original_Pf_exact_zero=True)
        qm=sorted({m for q in Q for m in q if sum(m)==2});T=[[q.get(m,F.zero)for q in Q]for m in qm];RR,basis,_=rref(T,F,15);rank=len(basis)
        linear=[];weights=[]
        for i,q in enumerate(Q):
            w=[-RR[h][i]for h in range(rank)];v=[F.zero]*15;v[i]=F.one;L=q
            for h,j in enumerate(basis):
                v[j]=(v[j]+w[h])%F.G;L=P.add(L,P.scale(Q[j],w[h]))
            assert all(sum(m)<=1 for m in L),'actual quadratic-part cancellation failed'
            linear.append(L);weights.append(v)
        zero=(0,)*nf;unitmons=[tuple(int(i==j)for i in range(nf))for j in range(nf)]
        M=[[q.get(m,F.zero)for m in unitmons]+[q.get(zero,F.zero)]for q in linear];R,piv,W=rref(M,F,nf,weights)
        bad=next((i for i in range(len(piv),len(R))if R[i][-1]),None);chosen=list(range(len(piv)))+([bad]if bad is not None else[]);relations=[]
        for i in chosen:
            actual={}
            for c,q in zip(W[i],Q):actual=P.add(actual,P.scale(q,c))
            expected=P.scalar(R[i][-1])
            for j,m in enumerate(unitmons):
                if R[i][j]:expected=P.add(expected,{m:R[i][j]})
            assert actual==expected,'full positive affine relation identity'
            relations.append({'coefficients':[F.encode(c)for c in R[i]],'actual_Q_weights':[F.encode(c)for c in W[i]]})
        stage={'free_variables_before':nf,'quadratic_part_rank':rank,'quadratic_source_basis':basis,'affine_pivot_columns':piv,'verified_positive_affine_relations':relations,
            'actual_restricted_quadrics_sha256':digest([P.encode(q)for q in Q])};stages.append(stage)
        if bad is not None:return finish('EXACT_POSITIVE_AFFINE_CONSTANT_CONTRADICTION')
        if not piv:return finish('UNRESOLVED_POSITIVE_AFFINE_FLAG_STALL',restricted_quadrics=[P.encode(q)for q in Q])
        free=[j for j in range(nf)if j not in piv];new=NumberFieldPolys(F,len(free));maps=[{}for j in range(nf)]
        for h,j in enumerate(free):maps[j]={tuple(int(a==h)for a in range(len(free))):F.one}
        for i,j in enumerate(piv):
            q=new.scalar(-R[i][-1])
            for h,k in enumerate(free):
                c=-R[i][k]
                if c:q[tuple(int(a==h)for a in range(len(free)))]=c
            maps[j]=q
        for i in range(len(piv)):
            check=new.scalar(R[i][-1])
            for j,c in enumerate(R[i][:-1]):check=new.add(check,new.scale(maps[j],c))
            assert not check,'necessary affine parameterization'
        updated=[]
        for image in images:
            q=new.scalar(image.get(zero,F.zero))
            for j,m in enumerate(unitmons):q=new.add(q,new.scale(maps[j],image.get(m,F.zero)))
            updated.append(q)
        stage['necessary_parameter_map']=[new.encode(q)for q in maps]
        images=updated;nf=len(free);P=new
