#!/usr/bin/env python3
"""Allclosed Bpoint -i parent forces the other nil pairing0, hence not AS.

Actual6minor, polynomial four-phase projection, three original quadrics,
and actual other nil pairing are freshly multiplied. No Hilbert sufficiency.
Existing native100/scalar1600/integer24000 and runtime/memory/product caps.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_full_original_J_descent import construct
from first_I_diagonal_full_original_C_coefficient_frame import run as frame
from first_I_diagonal_minus_i_parent_boundary_source import run as boundary
from first_I_diagonal_minus_i_Bpoint_six_phase_source import run as six
from first_I_diagonal_minus_i_Bpoint_Pf_linear_reduction import run as linear
from first_I_diagonal_minus_i_Bpoint_four_phase_source import run as four
from first_I_diagonal_minus_i_Bpoint_four_phase_quadrics import run as quadrics
from first_I_diagonal_minus_i_Bpoint_candidate_pairing import run as pairing
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_Bpoint_all_closed_original_target_AS_exclusion.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));d=construct();f=frame();b=boundary('Bpoint');s6=six('Bpoint');l=linear();r=four();q=quadrics('Bpoint');a=pairing();signal.alarm(120);K=Field(*sp.symbols('n s'));n,s=[K(a)for a in K.parameters];z,o=K.zero,K.one;T=s*s-4
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 M=[[dec(c)for c in row]for row in b['parent_matrix']];rows=[0,1,2,6,7,9];cols=[5,1,11,8,3,0];det=z
 for pp in itertools.permutations(range(6)):
  co=K((-1)**sum(pp[i]>pp[j]for i in range(6)for j in range(i+1,6)))
  for i,j in enumerate(pp):
   co*=M[rows[i]][cols[j]]
   if not co:break
  det+=co
 assert det==-(s-2)**7*(s+2)**8/(16*s);B=[[dec(c)for c in row]for row in s6['parent_kernel_basis']];assert all(B[j][h]==int(j==s6['parent_kernel_free_columns'][h])for j in s6['parent_kernel_free_columns']for h in range(6));assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i in range(12)for h in range(6));assert all(c['den']==[[[0,0],'1']]for row in s6['parent_kernel_basis']for c in row);assert l['all_Pf_divisible_by_P_indices']==[1,13];assert r['all16_left_inverse_and36_projection_coefficients_exact'];pol=lambda a:{tuple(m):dec(c)for m,c in a};Q={tuple(lab):pol(poly)for lab,poly in zip(q['Q_labels_original_J_even_odd'],q['Q'])};P=pol(r['actual_main_P']);assert P=={(1,0,2,0):-o/2,(3,0,0,0):-2*T**3};assert Q[(1,'even')]=={(1,0,1,0):2*T};Q6e={m:c for m,c in Q[(6,'even')].items()if m[2]==0};Q6o={m:c for m,c in Q[(6,'odd')].items()if m[2]==0};assert Q6e=={(2,0,0,0):4*n*s*T/5,(1,0,0,1):2*s*T/5,(1,1,0,0):2*T/5};assert Q6o=={(2,0,0,0):-4*n*T/5,(1,0,0,1):2*T/5,(1,1,0,0):2*s/5};det2=-T+s*s;assert det2==4;ys=[o,n*s*T,z,-n*(s*s-2)];assert list(map(dec,a['candidate_four_phase']))==ys;assert a['all16_other_nil_pairing_components_exact_zero'];F=[[dec(c)for c in row]for row in d['actual_descended_frame']];vm=list(map(dec,a['actual_other_nil_vector']));assert all(not sum((vm[x]*vm[y]*F[4*x+y][j]for x,y in itertools.product(range(4),repeat=2)),z)for j in range(12));old='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz';prior=archive(old)
 for p,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
 assert prior['status']=='ENTIRE_DIAGONAL_ORIGINAL_MAINPUNIT_TARGET_AS_BOTH_NIL_PAIRINGS_RANK2_NO_NORMAL_NIL_COMPLETE';atlas='certificates/first_I_diagonal_minus_i_parent_global_projective_etale_four_position_atlas.json.gz';pins=['code/first_I_diagonal_minus_i_Bpoint_six_phase_source.py','code/first_I_diagonal_minus_i_Bpoint_Pf_linear_reduction.py','code/first_I_diagonal_minus_i_Bpoint_four_phase_source.py','code/first_I_diagonal_minus_i_Bpoint_four_phase_quadrics.py','code/first_I_diagonal_minus_i_Bpoint_candidate_pairing.py','code/first_I_diagonal_full_original_J_descent.py','code/first_I_diagonal_full_original_C_coefficient_frame.py','code/first_I_diagonal_minus_i_parent_boundary_source.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py',old,'research/proofs/FIRST_I_DIAGONAL_ALL_CLOSED_NORMAL_NIL_AS_EXCLUSION.tex',atlas,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_PARENT_GLOBAL_FOUR_POSITION_ATLAS.tex'];out={'status':'ALL_CLOSED_ORIGINAL_MINUS_I_BPOINT_PARENT_FORCES_OTHER_NIL_PAIRING_ZERO_AND_IS_NOT_TARGET_AS','base':'n!=-1,0,1,3;t(t2-4)unit;Nakayama+i,v=(0,t-2,0,1),e=(0,1,0,0),kappa=-i.','fresh_full_J_descent':d,'fresh_actual_C_frame':f,'fresh_original_Bpoint_parent_source':b,'fresh_six_phase_parent_kernel':s6,'actual_parent_rank6_minor':{'rows':rows,'columns':cols,'exact_minor':encode(det),'equals_minus_tminus2_power7_tplus2_power8_over16t':True,'unit_on_entire_stated_base':True},'fresh_two_Pf_over_P_positive_linear_factors':l,'fresh_uniform_polynomial_four_phase_kernel':r,'fresh_original_selected_eight_Q_J_projection_source':q,'three_used_original_quadric_labels':[[1,'even'],[6,'even'],[6,'odd']],'three_quadric_forcing_logic':'P=-y0*y2^2/2-2(t2-4)^3*y0^3. Punit forcesy0!=0.Q1even=2(t2-4)y0*y2forcesy2=0.ThetwoQ6projectionsgive2nt*y0+t*y3+y1=0and2n(t2-4)y0-(t2-4)y3-t*y1=0.The2x2detis4,sotheuniqueprojectivefourphasepointis[1,nt(t2-4),0,-n(t2-2)].','exact_forced_projective_four_phase':[encode(c)for c in ys],'fresh_actual_both_nil_pairing_at_forced_candidate':a,'all_other_nil_square12_components_and_pairing16_components_exact_zero':True,'closed_logic':'Actualrank6minorhasonlyt,t±2unitfactors;thepolynomialsixphasekernelhasfreeidentity,soitcoversallclosedoriginalparentphases.Thefourphaseprojectionispositivewithonly(t2-4)inverse,not(t2-3)/(t2-5)inverse.Pf/PandthethreeQidentitiesholdinactualoriginalcoefficients.Thenonzerophasecandidatehasothernilpairing0,contradictingtheadoptedwholeoriginalnormalnilASexclusionatallclosedparameters.','global_atlas_consequence':'Onthesamebase,thefourpositionatlasfororiginalminus-iparenttargetAS reduces toits explicitglobaletale3;theconstantBpoint is excluded.','limits':['Thethree remaining parentpositions andotherkappa,n0/n1,fulloriginalsourceexhaustion,otherforms andcompleteAS4remainOPEN.','No AS sufficiency from lowdegree dimensions or finite samples.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'verification_native_max_degree':K.max_degrees,'verification_native_products':K.multiplications};signal.alarm(0);assert time.monotonic()-st<600;print('PASS allclosed original -i Bpoint parent AS exclusion by other nil pairing0','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'Bpoint allclosed original AS exclusion certificate mismatch'
