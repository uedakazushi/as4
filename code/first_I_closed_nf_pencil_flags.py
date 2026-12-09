"""Fresh exact all-P1 number-field kernel flags and original unit replay.
Handles merged roots and extra rational roots;never assumes3 separate kernels.
"""
from flint import fmpq,fmpq_poly,fmpq_mpoly
from first_I_tau24_small_closed_pencils import trim,gcd,divrem,rref_kernel
from first_I_number_field_affine_marker_flags import flags
from first_I_number_field_source_pf import evaluator
from first_I_L2_small_closed_pencils import NumberFieldPolys


def verify(F,C,data,unit_by_root,deadline):
    def dec(c):return fmpq_poly(list(map(fmpq,c)))%F.G
    def univ(text):
        q=fmpq_mpoly(text,F.qc);D=max(0,int(q.degrees()[1]));iv=F.inv(F.power(F.B,D));return trim([F.mul(c,iv)for c in F.homogeneous(text,D)])
    E=[[univ(s)for s in row]for row in C.geom['matrix_E6x8']];roots=[]
    def addroot(N,D,label):
        assert N or D;N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
        old=next((q for q in roots if q['N']==N and q['D']==D),None)
        if old:old['origins'].append(label)
        else:roots.append({'N':N,'D':D,'origins':[label]})
    for i,text in enumerate(['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']):
        q=univ(text);assert q and len(q)<=2;addroot(-q[0],q[1]if len(q)>1 else F.zero,'known_'+str(i))
    gg=[]
    for rec in C.tab['records']:gg=gcd(gg,univ(rec['raw_integer_quotient']),F)
    assert gg,'another pencil is required when all maximal minors vanish';remaining=gg[:]
    for root in roots:
        if not root['D']:continue
        while len(remaining)>1:
            q,r=divrem(remaining,[-root['N'],F.one],F)
            if r:break
            remaining=q
    assert len(remaining)<=2,'a separate quadratic extra-ratio extension remains'
    if len(remaining)==2:addroot(-remaining[0],remaining[1],'extra_maximal_minor_gcd')
    addroot(F.one,F.zero,'infinity');pf=evaluator(F,data);out=[];replayed=[]
    allowed={'EXACT_INTRINSIC_KERNEL_FORCES_REQUIRED_MARKER_ZERO','EXACT_POSITIVE_AFFINE_CONSTANT_CONTRADICTION','ACTUAL_QUADRIC_NONZERO_AT_NECESSARY_POINT','ACTUAL_P_ZERO_AT_NECESSARY_POINT','ACTUAL_ORIGINAL_PF_NONZERO_AT_NECESSARY_POINT'}
    for ri,root in enumerate(roots):
        N,D=root['N'],root['D'];Er=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in line]for line in E];frame,piv,free=rref_kernel(Er,F);proof=flags(F,frame,1 if D else 0,C.geom,C.eight,pf,deadline);record={'N':F.encode(N),'D':F.encode(D),'origins':root['origins'],'kernel_pivots':piv,'kernel_free_columns':free,'actual_kernel':[[F.encode(c)for c in line]for line in frame],'fresh_positive_affine_flag':proof}
        if proof['status']=='UNRESOLVED_POSITIVE_AFFINE_FLAG_STALL':
            assert ri in unit_by_root,'missing independently checked actual original unit proposal';lift=unit_by_root[ri];assert lift['status']=='EXACT_AFFINE_UNIT_IDENTITY'
            nf=proof['final_free_variables'];P=NumberFieldPolys(F,nf+1);images=[{tuple(m)+(0,):dec(c)for m,c in q}for q in proof['final_affine_images']];names=('m0','m1')+tuple('s'+str(j)for j in range(6));Q=[P.text(s,names,images)for s in C.geom['adapted_quadrics']];PP=P.text(C.geom['adapted_P'],names,images);z=tuple([0]*nf+[1]);I=[q for q in Q if q]+[P.add(P.mul(PP,{z:F.one}),P.scalar(-F.one))]
            old8=[P.text(s,names,images)for s in C.geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(j)for j in range(8)),old8)for s in C.eight['images']]
            for text in C.model['border_Phi']:
                q=P.text(text,tuple('w'+str(j)for j in range(9)),old9)
                if q:I.append(q)
            assert lift['inputs']==[P.encode(q)for q in I],'all fresh original Q/P/Pf source coefficients'
            W=[{tuple(m):dec(c)for m,c in q}for q in lift['weights']];assert len(W)==len(I)and sum(map(len,W))<=100000
            assert max((sum(m)for w in W for m in w),default=0)<=8,'fixed native degree8 retained at replay';total={}
            for q,w in zip(I,W):total=P.add(total,P.mul(q,w))
            assert total==P.scalar(F.one),'all actual original positive unit coefficients'
            assert I and I[0]and P.add(total,I[0])!=P.scalar(F.one),'actual changed unit weight must be rejected'
            record['actual_original_unit']={'all_input_coefficients_fresh':True,'all_identity_coefficients_exact':True,'source_count':len(I),'weight_terms':sum(map(len,W)),'actual_weight_plus_one_rejected':True};replayed.append(ri)
        else:assert proof['status']in allowed,('unresolved actual NF kernel',ri,proof['status'])
        out.append(record)
    assert set(replayed)==set(unit_by_root),'unused or mismatched original unit proposal'
    return {'all_projective_roots':out,'exact_original_maximal_minor_quotient_gcd':[F.encode(c)for c in gg],'extra_ratio_factor_after_known_roots':[F.encode(c)for c in remaining],'all_unit_replayed_root_indices':replayed}
