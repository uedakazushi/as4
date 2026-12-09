#!/usr/bin/env python3
"""Complete all-closed +i linear parent atlas:rank6 off three,rank5 on them."""
import argparse,hashlib,json,time
from first_I_diagonal_plus_i_parent_linear_n2_rank5_kernel import run as n2kernel
from first_I_diagonal_plus_i_parent_quadratic_seven_tensor_source import run as quadratic
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

PRIOR='certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz'
CERT='certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz'


def compute():
 st=time.monotonic();old=archive(PRIOR)
 for p,h in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 ll=old['fresh_linear_jump_rank5_generic_kernel7'];n2=n2kernel('linear');qq=quadratic()
 assert {p for p,e in ll['actual5minor_numerator_factors']}=={'n - 2','u - 1','u + 1'};assert {p for p,e in ll['actual5minor_denominator_factors']}=={'u'};assert {p for p,e in ll['all_source_denominator_factors']}<={'u','u^2 + 1'}
 assert {p for p,e in n2['actual5minor_numerator_factors']}=={'u^2 + 1','u - 1','u + 1'};assert {p for p,e in n2['actual5minor_denominator_factors']}=={'u'}
 assert {p for p,e in qq['actual_augdet_numerator_factors']}=={'h + 1','u - 1','u + 1'};assert {p for p,e in qq['actual_augdet_denominator_factors']}=={'u'};assert {p for p,e in qq['actual_source_denominator_factors']}<={'h','u','u - 1','u + 1'};assert qq['all84_original_kernel_coefficients_exact_zero']and qq['all49_actual_projection_coefficients_exact_identity']
 pins=[PRIOR,'research/proofs/FIRST_I_DIAGONAL_PLUS_I_GLOBAL_PARENT_RANK_JUMP_ATLAS.tex','code/first_I_diagonal_plus_i_parent_linear_n2_rank5_kernel.py','code/first_I_diagonal_plus_i_parent_quadratic_seven_tensor_source.py'];out={'status':'ALL_CLOSED_ORIGINAL_PLUS_I_PROJECTIVE_PARENT_LINEAR_KERNEL_ATLAS_COMPLETE_RANK6_OFF_ETALE3_RANK5_ON_ETALE3',
 'base':old['base'],'exact_three_positions':old['exact_three_parent_positions'],
 'inherited_full_six_phase_projective_complement':PRIOR,
 'inherited_global_regular_linear_position_kernel7':ll,
 'fresh_n2_actual_rank5_kernel7_and_structural_unit_minor':n2,
 'fresh_global_regular_quadratic_position_seven_tensor_source':qq,
 'linear_allclosed_logic':'The inherited7-column source has only u andu2+1 denominators and a free identity projection,so it is regular and independent at every closed(n,u). Its actual5minor is a nonzero constant times(n-2)(u-1)^5(u+1)^7/u11,which gives rank5 offn2. At n2the new5minor has only structural-unit factors. The inherited allclosed rank<=5 completes rank5 everywhere and the original7columns span the full kernel,includingn2.',
 'quadratic_allclosed_logic':'Use n=1+h+1/h,A=h/u,C=-(h+1)/u. The seven projections are the inherited six physical tensor coefficients and the zeroth component of(I-B6R6)theta. The fresh augmented12matrix determinant has only(h+1),(u-1),(u+1),u factors,all units on the declared base. Thus the selected5parent rows and7projections give a global inverse. All84parent products and49projection identities are exact. Together with the inherited allclosed rank<=5,this gives fullkernel7/rank5 at every closed h,u,including the old h+u2 and mixed-source poles.',
 'complete_linear_atlas':'For every closed original projective parent at+i,the original linear matrix rank is6 off exactly the etale3positions,and5 at all3positions. Full source dimension is respectively6or7. The fixed six-phase complement charts,the global seven-phase rational-position chart,and the global seven-phase quadratic-position double-cover chart give the entire original linear parent source at every closed point.',
 'limits':['This completes the ORIGINAL LINEAR parent atlas at+i,not the original Q/Pf/AS classification.','All original quadratic and8Pfaffian conditions on these full sources must still be imposed. Otherintrinsicratios outside150open,n0/n1,originalPzero,otherforms andfullAS4remainOPEN.'],
 'fresh_native_products':n2['native_products']+qq['native_products'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS original+i allclosedprojective linearparentatlas;rank6/5 andfullsix/sevenkernels','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'allclosed+i seven-phase atlas certificate mismatch'
