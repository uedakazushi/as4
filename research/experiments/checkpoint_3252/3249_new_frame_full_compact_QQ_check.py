from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0)
with gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete_projection_witness.json.gz','rt')as st:pw=json.load(st)
new=json.loads(Path('work/3231_exact_source83_coordinates.json').read_text());sel=pw['initial_selected_source_indices'];source_texts=[pw['expected_projected_sources'][str(i)]['polynomial']for i in sel];source_texts[40]=new['new_projected_record']['polynomial']
def coeff(text):
 dd={}
 for m,c in fmpq_mpoly(text,ctx).to_dict().items():dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(d)for m,d in dd.items()}
SS=[coeff(p)for p in source_texts];records=[];Hs=[]
for j in range(5):
 r=json.loads(Path('work/3236_frame_40_target_'+str(j)+'.json').read_text());D=fmpq_mpoly(r['common_denominator_D'],pc);H=fmpq_mpoly(r['nonunit_multiplier_H'],pc);N=[fmpq_mpoly(p,pc)for p in r['cleared_weights']];T=coeff(pw['expected_projected_targets'][str(j)]['polynomial']);answer={m:-D*p for m,p in T.items()}
 for w,row in zip(N,SS):
  if not w:continue
  for m,p in row.items():answer[m]=answer.get(m,pz)+w*p
 assert all(not p for p in answer.values());Hs.append(H);records.append({'target':j,'full_compact_coefficients_checked':len(answer),'D_degree':int(D.total_degree()),'H_degree':int(H.total_degree())});print('NEW_FRAME_FULL_NATIVE_QQ_IDENTITY_PASS',records[-1],time.monotonic()-start,flush=True)
oldH=fmpq_mpoly(json.loads(Path('work/3200_target_0_flat_identity.json').read_text())['nonunit_multiplier_H'],pc);assert all(h==Hs[0]for h in Hs)and oldH.gcd(Hs[0]).total_degree()==0
report={'status':'ALL_FIVE_SOURCE83_FRAME_FULL_NATIVE_QQ_IDENTITIES_PASS','replacement_local_index':40,'source_pool_index':83,'old_H_degree':int(oldH.total_degree()),'new_H_degree':int(Hs[0].total_degree()),'old_new_H_gcd_constant':True,'unclassified_parameter_subset_contained_in_finite_plane_intersection':True,'all_R_closed_original_AS_classified':False,'records':records,'seconds':time.monotonic()-start};Path('work/3249_new_frame_full_compact_QQ_check.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
