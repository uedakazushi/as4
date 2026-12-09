#!/usr/bin/env python3
"""Exact general-parent necessary locus is one rank4 ghost on an indexed open.

Actual original polynomial15Q/P are regenerated, all ghost/row/column
identities are exact. The final9minor is indexed, not expanded; the
ordinary adjugate identity supplies the closed-open implication.
"""
import argparse,gc,hashlib,json,math,resource,signal,subprocess,sys,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_generic_parent_regular_tensor_source import run as source
from first_I_diagonal_generic_parent_four_tensor_kernel import run as kernel
from first_I_diagonal_generic_parent_primitive_rank_gate import run as rankGate
from first_I_diagonal_generic_parent_ratio_independent_ghost import run as ghost
from first_I_diagonal_generic_parent_ghost_rank_four import run as ghostRank
from first_I_diagonal_generic_parent_ghost_shift_Q2_frame import run as frame
from first_I_diagonal_generic_parent_rank_open_proper_seeds import run as seeds
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz'
PRIOR='certificates/first_I_diagonal_minus_i_parent_ratio_entire_closed_original_target_AS_exclusion.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));prior=archive(PRIOR)
 for p,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
 ss=source();kk=kernel();rg=rankGate();gg=ghost();gr=ghostRank();signal.alarm(0)
 # Isolate the large regenerable polynomial JSON from the verifier's heap.
 subprocess.run([sys.executable,str(ROOT/'code/first_I_diagonal_generic_parent_four_phase_polynomial_QP.py')],cwd=ROOT,check=True,timeout=max(1,600-(time.monotonic()-st)));assert time.monotonic()-st<600
 subprocess.run([sys.executable,str(ROOT/'code/first_I_diagonal_generic_parent_primitive_polynomial_QP.py')],cwd=ROOT,check=True,timeout=max(1,600-(time.monotonic()-st)));assert time.monotonic()-st<600
 ff=frame();sd=seeds();signal.alarm(120);text=(ROOT/'work/first_I_diagonal_generic_parent_primitive_polynomial_QP.json').read_text();de=json.JSONDecoder()
 def field(name):
  pos=text.index('"'+name+'":')+len(name)+3
  while text[pos].isspace():pos+=1
  return de.raw_decode(text,pos)[0]
 P=field('actual_main_P');assert len(P)==4 and all(m[0]>=2 and sum(m)==3 for m,c in P);content=field('actual_original_Q_contents');pc=field('actual_original_P_content');D=field('actual_common_phase_CSS_clearing_polynomial');mult=field('actual_original_Q_multiplier_u_powers');del text;gc.collect()
 rows=sd['actual9Q_minor_row_indices'];assert len(rows)==len(set(rows))==9 and ff['quadratic_monomials'][0]==[2,0,0,0];entrymax=[0]*5;terms=0;constden=1;allco=[]
 for i in rows:
  for c in ff['primitive_coefficient_matrix'][i]:
   assert not c['imag']and c['den']==[[[0]*5,'1']];terms=max(terms,len(c['real']))
   for m,v in c['real']:
    q=fmpq(v);constden=math.lcm(constden,int(q.denominator));assert constden.bit_length()<=40000;allco.append(q)
    for j,a in enumerate(m):entrymax[j]=max(entrymax[j],int(a))
 maxintbits=max(abs(int(q*constden)).bit_length()for q in allco);degreebound=[9*a for a in entrymax];heightbound=math.factorial(9).bit_length()+9*(maxintbits+max(1,terms).bit_length())+1;assert max(degreebound)<=1600 and heightbound<=250000
 assert [a['selected9Q_minor_det_mod_p']for a in sd['proper_rational_seeds']]==[104,560,339,964];assert all(a['all_recorded_reconstruction_rank_and_content_gates_nonzero_mod_p']for a in sd['proper_rational_seeds']);assert gr['all144_actual_C_factorization_coefficients_exact'];total=ss['native_products']+kk['native_products']+rg['native_products']+gg['native_products']+gr['native_products']+ff['integer_products'];assert total<1000000
 pins=[PRIOR,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_PARENT_ALL_CLOSED_AS_EXCLUSION.tex','code/first_I_diagonal_generic_parent_regular_tensor_source.py','code/first_I_diagonal_generic_parent_four_tensor_kernel.py','code/first_I_diagonal_generic_parent_four_phase_polynomial_QP.py','code/first_I_diagonal_generic_parent_primitive_polynomial_QP.py','code/first_I_diagonal_generic_parent_primitive_rank_gate.py','code/first_I_diagonal_generic_parent_ratio_independent_ghost.py','code/first_I_diagonal_generic_parent_ghost_rank_four.py','code/first_I_diagonal_generic_parent_ghost_shift_Q2_frame.py','code/first_I_diagonal_generic_parent_rank_open_proper_seeds.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'];out={'status':'ORIGINAL_GENERAL_PARENT_NECESSARY_PROJECTIVE_LOCUS_IS_UNIQUE_RATIO_INDEPENDENT_RANK4_GHOST_ON_EXPLICIT_INDEXED_OPEN_HENCE_NO_PUNIT_TARGET_AS','base':'n!=-1,0,1,3;u(u2-1)(u2+1)unit;t=u+1/u;sourceNakayama+i;kappa=i*k;k2!=1;parent e=(A,0,C,1),nilv+=(0,1,-1/u,0).','fresh_actual_regular_tensor_source':ss,'fresh_four_tensor_parent_kernel_and_projection':kk,'fresh_actual_rank8_factored_minor_gate':rg,'fresh_ratio_independent_common_parent_ghost':gg,'fresh_ghost_actual_C_rank4_factorization':gr,'fresh_original_polynomial_P_divided_by_actual_parameter_content':P,'actual_original_P_parameter_content':pc,'actual_original_polynomial_Q_contents':content,'actual_common_original_phase_CSS_clearing_polynomial':D,'actual_original_Q_extra_unit_u_powers':mult,'fresh_exact_ghost_shift_and_row_column_Q2_frame':ff,'indexed_actual9minor_definition':{'row_indices':rows,'column_indices':list(range(9)),'matrix_entries':'fresh_exact_ghost_shift_and_row_column_Q2_frame.primitive_coefficient_matrix','determinant':'Delta9=det(M[row_indices,0..8]);kept as actual indexed determinant,not expanded.','constant_integer_coefficient_clearing':str(constden),'formal_determinant_parameter_degree_upper_bound':degreebound,'formal_integer_determinant_coefficient_bits_upper_bound':heightbound,'no_expanded_determinant_term_count_claim':True},'fresh_proper_nonzero_minor_and_all_gate_witnesses':sd,'explicit_open_gate_definition':['The structural base units in base.','Every numerator and denominator of every initial primitive row scale,recorded cross-pivot,recorded update scale,and final pivot in fresh_actual_rank8_factored_minor_gate is nonzero.','Every actual fourtensor source coefficient denominator in fresh_four_tensor_parent_kernel_and_projection is nonzero.','The actual common original phase/CSS clearing polynomial D is nonzero.','F=A3+A*C*u+u is nonzero,so phi2=F*z2,phi3=A2*z2+z3 is invertible.','Each actual_original_polynomial_Q_content,each actual row content andeach actual column content in the exact ghost-shift Q2 frame is nonzero.','The actual indexed9minor Delta9 is nonzero.'],'positive_adjugate_identity':'Let H_i=actual_original_Q_content_i*actual_ghost_row_content_i,C_m=actual_column_content_m,andq_i=originalpolynomialQ_i(Tz)/H_i. Then q_selected=M9*diag(C_m)*monomials9. The exact universal identity adj(M9)*M9=Delta9*I9 gives Delta9*C0*z0^2=sum_i adj(M9)[0,i]*originalpolynomialQ_selected_i(Tz)/H_selected_i. This is the mathematical adjugate identity on the recorded actual matrix;no expanded cofactors/large ideal computation are asserted.','all_closed_rank_open_logic':'All gates preserve the actual original parent kernel coverage. The invertible source/phase and unit Q-row/column transformations turn every original15Q into the9quadratic monomials except z2^2. On Delta9unit their projective necessary scheme is exactly the reduced point[0:0:1:0],hencephi=[0:0:F:A2]andtheactualratio-independentghost. Its C rank<=4 by the exact144-entry factorization,so all original8Pf vanish andP=0. The actualP also hasphi0^2 factor. Thus the full original necessary projective locus equals that reduced ghost point on the displayed incidence open,and the Punit targetAS part is empty.','new_L_M_parent_opens':'Proper rational seeds n91/9,u3 onL0 andn13/3,-7/3,u3 onMplus/Mminus have actualDelta9 reductions560,339,964 and every declared gate nonzero. These are nonempty incidence opens on those special base curves;no entireL/Mclassification is asserted.','limits':['Complement of the displayed reconstruction/content/phase/rank gates and the parent e_d0 projective boundary remainsOPEN.','The general kappa!=+-i ratio is not globally excluded;only this explicit nonempty original-incidence open is classified.','n0/n1,fullsourceexhaustion,originalPzero outside this incidence open,otherformsandcompleteAS4remainOPEN.'],'tracked_source_and_rank_identity_products':total,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};signal.alarm(0);assert time.monotonic()-st<600;print('PASS original general-parent indexed rank open unique rank4 ghost and Punit AS exclusion','seconds',time.monotonic()-st,'trackedproducts',total,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'general-parent indexed-open ghost certificate mismatch'
