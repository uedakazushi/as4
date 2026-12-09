"""Fresh exact coverage,kernels,positive affine flags,and the collision unit."""
import hashlib,json
from flint import fmpq,fmpq_poly,fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_pencil_boundary_field import Field
from first_I_tau24_small_closed_pencils import trim,gcd,divrem,rref_kernel
from first_I_number_field_affine_marker_flags import flags
from first_I_number_field_source_pf import evaluator
from first_I_L2_small_closed_pencils import NumberFieldPolys


def digest(value):return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def replay_case(record,saved,geom,eight,model,data,fallback,deadline):
    index=saved['field_index'];F=Field(dict(record,tau_numerator=[1,2,-6,2,1],tau_denominator=[0,1,0,1]));cert=archive('certificates/first_I_D4_closed_exclusion.json.gz')['certificate'];pencil=cert['positive_pencil'];minor=cert['pencil_minors']
    def dec(c):return fmpq_poly(list(map(fmpq,c)))%F.G
    def univ(text):
        p=fmpq_mpoly(text,F.qc);assert p.degrees()[1]<=0;return trim(F.homogeneous(text,0))
    for q in pencil['source_quadric_scalings']:assert dec(q['polynomial_content'])
    E=[[univ(s)for s in row]for row in pencil['new_matrix_E6x8']];roots=[]
    def addroot(N,D,label):
        assert N or D
        N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
        old=next((q for q in roots if q['N']==N and q['D']==D),None)
        if old:old['origins'].append(label)
        else:roots.append({'N':N,'D':D,'origins':[label]})
    for i,s in enumerate(minor['known_primitive_ratio_factors']):
        f=univ(s);assert f and len(f)<=2;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(i))
    gg=[]
    for q in minor['records']:gg=gcd(gg,univ(q['quotient']),F)
    assert gg and[F.encode(c)for c in gg]==saved['quotient_gcd'];extra=gg[:]
    for root in roots:
        if not root['D']:continue
        while len(extra)>1:
            q,r=divrem(extra,[-root['N'],F.one],F)
            if r:break
            extra=q
    assert len(extra)<=2 and[F.encode(c)for c in extra]==saved['extra_factor']
    if len(extra)==2:addroot(-extra[0],extra[1],'extra_maximal_minor_gcd')
    addroot(F.one,F.zero,'infinity');assert len(roots)==len(saved['roots']);pf=evaluator(F,data);reports=[]
    allowed={'EXACT_INTRINSIC_KERNEL_FORCES_REQUIRED_MARKER_ZERO','EXACT_POSITIVE_AFFINE_CONSTANT_CONTRADICTION','ACTUAL_QUADRIC_NONZERO_AT_NECESSARY_POINT','ACTUAL_P_ZERO_AT_NECESSARY_POINT','ACTUAL_ORIGINAL_PF_NONZERO_AT_NECESSARY_POINT'}
    for ri,(root,rr)in enumerate(zip(roots,saved['roots'])):
        N,D=root['N'],root['D'];assert F.encode(N)==rr['N']and F.encode(D)==rr['D']and root['origins']==rr['origins']
        ER=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in row]for row in E];frame,piv,free=rref_kernel(ER,F)
        assert piv==rr['pencil_pivot_columns']and free==rr['free_columns']and[[F.encode(c)for c in row]for row in frame]==rr['kernel']
        marker=1 if D else 0;proof=flags(F,frame,marker,geom,eight,pf,deadline);assert proof==rr['affine_flag_proof'],'fresh exact positive affine flag mismatch'
        status=proof['status'];fallback_used=False
        if status=='EXACT_POSITIVE_AFFINE_CONSTANT_CONTRADICTION':
            # Explicitly certify that the necessary nonzero constant row
            # has no remaining variable coefficient.
            assert any(all(not dec(c)for c in rel['coefficients'][:-1])and dec(rel['coefficients'][-1])for rel in proof['stages'][-1]['verified_positive_affine_relations'])
        if status=='UNRESOLVED_POSITIVE_AFFINE_FLAG_STALL':
            assert index==fallback['field_index']==1 and ri==fallback['root_index']==0 and proof['final_free_variables']==2
            P=NumberFieldPolys(F,3);images=[{tuple(m)+(0,):dec(c)for m,c in q}for q in proof['final_affine_images']];assert[P.encode(q)for q in images]==fallback['affine_images'];names=('m0','m1')+tuple('s'+str(i)for i in range(6))
            Q=[P.text(s,names,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names,images);I=[q for q in Q if q]+[P.add(P.mul(PP,{(0,0,1):F.one}),P.scalar(-F.one))]
            if fallback['original_border_Pf_indices']:
                assert fallback['original_border_Pf_indices']==list(range(15));old8=[P.text(s,names,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(i)for i in range(8)),old8)for s in eight['images']]
                for j in fallback['original_border_Pf_indices']:
                    q=P.text(model['border_Phi'][j],tuple('w'+str(i)for i in range(9)),old9)
                    if q:I.append(q)
            lift=fallback['lift'];assert lift['status']=='EXACT_AFFINE_UNIT_IDENTITY'and[P.encode(q)for q in I]==lift['inputs'];W=[{tuple(m):dec(c)for m,c in q}for q in lift['weights']];assert len(W)==len(I);total={}
            for q,w in zip(I,W):total=P.add(total,P.mul(q,w))
            assert total==P.scalar(F.one),'all coefficients of actual D4 collision unit identity';fallback_used=True
        else:assert status in allowed,('unresolved D4 critical kernel',index,ri,status)
        reports.append({'origins':root['origins'],'kernel_dimension':len(free),'outcome':status,'verified_affine_flag_sha256':digest(proof),'positive_affine_relation_count':sum(len(s['verified_positive_affine_relations'])for s in proof.get('stages',[])),'actual_collision_unit_identity':fallback_used})
    return {'field_index':index,'degree':record['degree'],'all_finite_ratios_and_infinity_covered':True,'root_exclusions':reports}
