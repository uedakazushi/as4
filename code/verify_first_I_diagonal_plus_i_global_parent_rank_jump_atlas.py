#!/usr/bin/env python3
"""All-closed projective +i parent rank-jump locus and full six-phase complement.

The three jump positions have rank<=5 everywhere and generic explicit
kernel7;their remaining closed kernel poles and AS conditions stay open.
"""
import argparse,hashlib,json,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_plus_i_parent_six_tensor_kernel import run as physical
from first_I_diagonal_plus_i_parent_complete_defect_gauss import run as module
from first_I_diagonal_plus_i_parent_Azero_full_row_module import run as Azero
from first_I_diagonal_plus_i_parent_three_position_kernels import run as jump
from first_I_diagonal_plus_i_parent_projective_boundary_kernel import run as boundary
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

PRIOR='certificates/first_I_diagonal_parent_only_resultant_open_all_other_intrinsic_ratios_original_AS_exclusion_bounded_circuits.json.gz'
JPRIOR='certificates/first_I_diagonal_minus_i_original_AS_support_on_two_explicit_parameter_curves.json.gz'
CERT='certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz'


def compute():
 st=time.monotonic();prior=archive(PRIOR);jp=archive(JPRIOR)
 for data in[prior,jp]:
  for p,h in data['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 pp=physical();mm=module();aa=Azero();ll=jump('linear');qq=jump('quadratic');bb=boundary('Bpoint');K=Field(*sp.symbols('n u'));n,u=map(K,K.parameters)
 for row in pp['actual_C_phase_from_six_tensor_coefficients']+pp['actual_selected_tensor_projection_rows_exact']:
  for c in row:
   assert all(m[2]==m[3]==0 for m,v in c['den']);d=K.context.from_dict({tuple(m[:2]):fmpq(v)for m,v in c['den']});assert {str(f/f.leading_coefficient())for f,e in d.factor()[1]}<={'n','n + 1','n - 1','n - 3','u','u - 1','u + 1','u^2 + 1'}
 def dec(c):
  def pol(a):return sum((K(v)*n**int(m[0])*u**int(m[1])for m,v in a),K.zero)
  assert not c['imag'];return pol(c['real'])/pol(c['den'])
 assert list(map(dec,mm['A_polynomial_in_C']))==[n/u,n,u];assert list(map(dec,mm['C_characteristic_low_to_high']))==[(n*n-1)/u**3,n*(n+1)/u**2,2*n/u,K.one]
 assert {p for p,e in mm['actual_final_weight_denominator_factors']}=={'n','u','u - 1','u + 1','u^6 - u^4 + 1'};assert {p for p,e in aa['actual_final_weight_denominator_factors']}<={'u','u - 1','u + 1'}
 G=u**6-u**4+1;Gr=u**6-u*u+1;assert G-Gr==u*u*(1-u*u)
 # Etale quadratic discriminant and value at the rational parent root.
 disc=u*u*(n+1)*(n-3);c0=(1-n)/u;collision=u*u*c0*c0+(n+1)*u*c0+n+1;assert collision==3-n
 j=jp['actual_J_and_positive_reciprocal_QQ_Bezout'];assert j['actual_original_generator_J_permutation']==[3,2,1,0]and j['all96_actual_symmetric_tensor_coefficients_exact']
 assert bb['actual_kernel']['rank']==6 and len(bb['actual_kernel']['free_columns'])==6;assert {p for p,e in bb['actual_minor_numerator_factors']}<={'u - 1','u + 1'};assert {p for p,e in bb['actual_minor_denominator_factors']}<={'u','u^2 + 1'};assert {p for p,e in bb['all_source_denominator_factors']}=={'u'}
 total=pp['native_products']+mm['source_native_products']+mm['scalar_products']+aa['source_native_products']+aa['scalar_products']+ll['native_products']+qq['native_products']+bb['native_products']+K.multiplications;assert total<1000000
 pins=[PRIOR,JPRIOR,'code/first_I_diagonal_plus_i_parent_six_tensor_kernel.py','code/first_I_diagonal_plus_i_parent_complete_defect_gauss.py','code/first_I_diagonal_plus_i_parent_Azero_full_row_module.py','code/first_I_diagonal_plus_i_parent_three_position_kernels.py','code/first_I_diagonal_plus_i_parent_projective_boundary_kernel.py','research/proofs/FIRST_I_DIAGONAL_MINUS_I_TWO_CURVE_AS_SUPPORT.tex']
 out={'status':'ALL_CLOSED_ORIGINAL_PLUS_I_PROJECTIVE_PARENT_RANK_JUMP_LOCUS_IS_ETALE_THREE_AND_COMPLEMENT_HAS_FULL_SIX_PHASE_SOURCE',
 'base':'n!=-1,0,1,3;u(u2-1)(u2+1)unit;t=u+1/u;sourceNakayama+i;intrinsicparentratio+i;projectiveparent[A:C:D] with e=(A,0,C,D).',
 'fresh_regular_actual_six_tensor_source':pp,'fresh_positive_three_component_defect_and_full_projector_module':mm,'fresh_Azero_allclosed_full_projector_module':aa,
 'exact_three_parent_positions':'D1 chart: (A,C)=(1/u,(1-n)/u),or (h/u,-(h+1)/u) with h2-(n-1)h+1=0. The two quadratic roots are distinct;the rational point is disjoint. This is an etale length3 subscheme over the stated base.',
 'exact_C_support_cubic':'(n-1+u*C)*(u2*C2+(n+1)*u*C+n+1)','exact_A_polynomial_in_C':[encode(c)for c in[n/u,n,u]],'quadratic_discriminant':encode(disc),'linear_quadratic_collision':encode(collision),
 'full_closed_kernel_logic':'ForG=u6-u4+1unit,the positive48-row identities give A*N=MA*N,C*N=MC*N,A=uC2+nC+n/u on nonzeroN,and the C support cubic. Off the three positions N=0. The12additional positive targets I-BR then vanish,so every originalkernelvector equals B*R*theta. ThusrankM=6 and B is the full kernel. AtG0,Aunit,use actualJ withuprime=1/u,Aprime=1/A,Cprime=u*C/A. G-u6G(1/u)=u2(1-u2)unit covers the pole. The three positions are J-invariant,withhprime=1/h. AtA0,the independent576-coefficient positive identity I-BR=L*M has only base-unit denominators,so the same full-six conclusion holds.',
 'projective_boundary_logic':'AtD0,Aunit,theactualJimage is inDprime1,Aprime0,so rank6/fullsource follows from the A0chart. The only remaining point[A:C:D]=[0:1:0]has its fresh actual rank6/kernel6 with a6minor whose numerator and denominator are structural units only. Thus no additional parent rank-drop point is hidden at infinity.',
 'fresh_linear_jump_rank5_generic_kernel7':ll,'fresh_quadratic_jump_rank5_generic_kernel7':qq,'fresh_projective_Bpoint_allclosed_rank6_kernel6':bb,
 'closed_jump_upper_bound':'On each of the three positions the exact generic rank5 computation makes all original6minors identicallyzero;the original matrix is regular on the stated parameter cover,so rank<=5 at EVERY closed point,including poles of the chosen kernel7 frame. Together with the full-six complement this determines the exact all-closed rank-drop SUPPORT. Exactrank5 andfullkernel7 at every closed jump point are not asserted where its recorded5minor/source denominators vanish.',
 'limits':['The three jump positions still require all-closed kernel7 completion and originalQ/Pf/AS analysis.','No sourceASsufficiency or exclusion of all+i candidates is asserted. Other intrinsicratios outside150parentopen,n0/n1,originalPzero,otherformsandfullAS4remainOPEN.'],
 'aggregate_exact_source_scalar_products':total,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS original+i globalprojective parent rankjump eta3;fullsixsourcecomplement','seconds',time.monotonic()-st,'products',total,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'global+i parent rankjump atlas certificate mismatch'
