#!/usr/bin/env python3
"""Fresh universal point/line gives intrinsic cubic augmented upper9/9/16."""
import argparse,hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_intrinsic_cubic_kernel import witness
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_intrinsic_cubic_bound.json.gz'
def compute():
    start=time.monotonic();source='research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz';G=archive(source);P=fmpq_mpoly_ctx.get(('k','tau'));k,t=P.gens();Z=P.constant(0);O=P.constant(1);Y=[Z,Z,4*O,Z,2*k,k,k,Z];W=[Z,Z,Z,k,Z,Z,Z,k+1];X=[b-k*a for a,b in zip(Y,W)];assert X==[Z,Z,-4*k,k,-2*k*k,-k*k,-k*k,k+1]
    ctx=fmpq_mpoly_ctx.get(('v0','v1','k','tau'));v0,v1,kk,tt=ctx.gens();im=[ctx.from_dict({(1,0)+e:c for e,c in a.to_dict().items()})+ctx.from_dict({(0,1)+e:c for e,c in b.to_dict().items()})for a,b in zip(Y,W)];ad=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'))
    for s in G['adapted_quadrics']+[G['adapted_P']]:assert not fmpq_mpoly(s,ad).compose(*(im+[kk,tt])),'original Q or P does not vanish on universal line'
    assert Y[0]==Y[1]==W[0]==W[1]==0 and Y[2]*W[3]-Y[3]*W[2]==4*k and X[3]==k
    uc=fmpq_mpoly_ctx.get(('k','tau','u'));uk,ut,u=uc.gens();EY=[];EZ=[]
    for row in G['matrix_E6x8']:
        EY.append(sum((fmpq_mpoly(s,uc)*uc.from_dict({e+(0,):c for e,c in a.to_dict().items()})for s,a in zip(row,Y)),uc.constant(0)))
        EZ.append(sum((fmpq_mpoly(s,uc)*uc.from_dict({e+(0,):c for e,c in b.to_dict().items()})for s,b in zip(row,W)),uc.constant(0)))
    f3=uk*((uk+1)*ut-8*uk-4)*u+8*uk-2;quot=[]
    for a,b in zip(EY,EZ):
        assert b==uk*a;q,r=divmod(a,f3);assert not r;quot.append(str(q))
    controls=[]
    for pt in[(4,3),(299,981),(741,473)]:
        r=witness(Point(*pt),G);assert r['status']=='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES';controls.append({'point':list(pt),'prime':1009,'ranks':[c['cubic_source_rank']for c in r['records']]})
    old=archive('certificates/first_I_three_root_projective_uniform_ranks.json.gz');assert old['all_closed_kernel_dimensions']==[3,3,4]
    pins=[source,'certificates/first_I_three_root_projective_uniform_ranks.json.gz']
    report={'status':'ALL_CLOSED_INTRINSIC_KERNEL_CUBIC_P_AND_MARKER_AUGMENTED_RANK_UPPER_9_9_16','universal_line_generators':[list(map(str,Y)),list(map(str,W))],'universal_point':list(map(str,X)),'all15_original_Q_and_original_P_vanish_on_line':True,'line_independence_minor':'4*k','point_nonzero_component':'k','E_times_Y_is_f3_times':quot,'E_times_W_equals_k_times_EY':True,'all_closed_kernel_dimensions':[3,3,4],'point_or_line_dimensions':[1,1,2],'cubic_dimensions':[10,10,20],'restriction_image_dimensions':[1,1,4],'source_and_P_m1cube_augmented_rank_upper':[9,9,16],'finite_controls_only':controls,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'proof_logic':['The explicit line spanned by Y,W consists entirely of common zeros of all15 original adapted quadrics and P,and has both markers zero. Its indicated2minor4k is an S21 unit.','X=W-kY is nonzero with component k. The exact identities EW=kEY and f3 divides EY put X in every pencil kernel and the entire line in the third-root kernel,including after homogeneous specialization.','On the declared open,the intrinsic kernel dimensions are3,3,4. In any local linear coordinate frame,the cubic coefficient vectors of Q_i times variables,P,and m1^3 all vanish on the given point,point,line respectively.','Restriction of homogeneous cubics on a3-space to a point has image dimension1;restriction on a4-space to a2-subspace has image dimension4. Thus the augmented coefficient rank is at most10-1,10-1,20-4,pointwise at every closed parameter.','Whenever the original quadratic cubic-products reach the respective bound9,9,16,the P and marker-cube columns belong to their span. In particular every common quadric zero in that kernel has P=0. A nonzero rational kernel-frame minor and source cubic minor in an irreducible coefficient field suffice to check this at all its embeddings.'],'limits':['The finite rank controls are examples only;the all-closed upper bound is the point/line restriction argument.','Uniform lower ranks on all reflected curves and AS4 completeness remain open. Known AS count4735 unchanged.']}
    assert time.monotonic()-start<120;(ROOT/'work/first_I_intrinsic_cubic_bound_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'intrinsic cubic point-line bound replay mismatch'
