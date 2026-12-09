#!/usr/bin/env python3
"""Global cyclic source and n0/n1 boundary gluing; full n1 +i atlas.

Fresh constant54minor, final unit12phase change, n1 defect module,
and all three n1 seven kernels. Preserve all earlier fixed evidence.
"""
import argparse,hashlib,json,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_global_cyclic_twelve_source_unit_cover import run as source
from first_I_diagonal_global_actual_C_reframe_unit_audit import run as reframe
from first_I_diagonal_plus_i_parent_n1_complete_defect_gauss import run as defect
from first_I_diagonal_n1_plus_i_three_seven_kernel_units import run as seven
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

PRIOR='certificates/first_I_diagonal_plus_i_original_AS_parent_support_etale_three_and_unit_seven_source_nil_pairing.json.gz'
BOUNDARY='certificates/first_I_diagonal_Bpoint_all_closed_all_ratio_AS_exclusion_and_distinct_intrinsic_nil_parent_planes.json.gz'
ATLAS='certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz'
NORMAL='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
CERT='certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz'

def compute():
 st=time.monotonic();old,boundary,atlas,normal=map(archive,[PRIOR,BOUNDARY,ATLAS,NORMAL])
 for data in[old,boundary,atlas,normal]:
  for p,h in data['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 g=source();t=reframe();m=defect();s=seven();assert g['all54_pivots_parameter_independent']and g['all3072_full_original_cyclic_source_coefficients_exact_zero']and g['all144_constant_F_left_inverse_entries_exact_identity'];d=g['actual_rank54_minor_determinant'];assert d['real']==[[[0,0],'-1024']]and d['imag']==[[[0,0],'-1024']]and d['den']==[[[0,0],'1']]
 units={'u','u - 1','u + 1','u^2 + 1'};assert{f for f,e in t['actual_final_source_denominator_factors']+t['actual_determinant_norm_numerator_factors']+t['actual_determinant_norm_denominator_factors']}<=units
 K=ScalarField(sp.Symbol('u'));u=K(K.parameters[0]);z=K.zero
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(a):fmpq(v)for a,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 assert list(map(dec,m['A_polynomial_in_C']))==[1/u,K.one,u];assert list(map(dec,m['C_characteristic_low_to_high']))==[z,2/u**2,2/u,K.one];assert m['all2520_actual_original_coefficient_identities_exact_zero'];assert{f for f,e in m['actual_final_weight_denominator_factors']}<=units|{'u^6 - u^4 + 1'};assert{f for f,e in atlas['fresh_Azero_allclosed_full_projector_module']['actual_final_weight_denominator_factors']}<=units
 assert len(s['fresh_three_unit_source_witnesses'])==3
 for rec in s['fresh_three_unit_source_witnesses']:assert rec['all84_actual_parent_kernel_entries_exact_zero']and rec['all49_projection_entries_exact_identity'];assert{f for f,e in rec['actual_witness_norm_numerator_factors']+rec['actual_witness_norm_denominator_factors']+rec['actual_all_source_denominator_factors']}<=units
 assert old['fresh_full_six_source_nil_plus_pairing_zero']['all96_six_pairing_coefficients_exact_zero']
 for rec in[boundary['fresh_actual_all_ratio_Bpoint_six_kernel'],boundary['fresh_all_closed_original_parent_row_cover'],boundary['fresh_positive_polynomial_ratio_beta_product']]:
  key='actual_source_and_beta_denominator_factors'if'actual_source_and_beta_denominator_factors'in rec else'actual_final_weight_denominator_factors';assert{f for f,e in rec[key]}<=units
 products=g['native_products']+t['scalar_products']+m['source_native_products']+m['scalar_products']+s['scalar_products']+K.multiplications;assert products<1000000
 pins=[PRIOR,BOUNDARY,ATLAS,NORMAL,'certificates/first_I_diagonal_intrinsic_parent_ratio_geometric_atlas.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','code/first_I_diagonal_global_cyclic_twelve_source_unit_cover.py','code/first_I_diagonal_global_actual_C_reframe_unit_audit.py','code/first_I_diagonal_plus_i_parent_n1_complete_defect_gauss.py','code/first_I_diagonal_n1_plus_i_three_seven_kernel_units.py']
 out={'status':'GLOBAL_ORIGINAL_CYCLIC_TWELVE_SOURCE_COMPLETE_N0_N1_BOUNDARY_GLUED_AND_N1_PLUS_I_FULL_PARENT_AS_ATLAS_COMPLETE','fresh_global_original_cyclic_twelve_source_constant_minor':g,'fresh_final_actual_C_to_original_global_phase_unit_change':t,'fresh_n1_positive_three_component_parent_defect_module':m,'fresh_n1_three_full_seven_kernels_and_unit_minors':s,'global_source_scope':'For EVERY characteristiczero n,t,the original firstI diagonal U6+i*antisymmetric6 cyclic Cspace hasdimension12. A constant54minor equals-1024*(1+i),the source has a constant12free-entry identity,and F has a constant leftinverse. This is a linear source theorem,not an AS sufficiency claim.','actual_phase_change_determinant':'-512*(u2-1)^7/(u6*(u2+1)),independent ofn. All final sourceframe/Cbasis/T poles onlyu,u+-1,u2+1. Thus the actualC twelve-source truly covers alloriginal tensors also atn0/n1,despite an old intermediate eigenframe.','extended_all_n_boundary_AS_scope':'For every n!=-1,3 and u(u2-1)(u2+1)unit,the originalmainPunitAS has no Bpoint parent at ANY intrinsicratio. All retained positive parent-cover and beta-product weights have only structuralu poles,and the newly proved sourceunitcover removes the old n0/n1 coverage gap. The allclosed nilpairing rank2 theorem already includes n0/n1. Thus the two intrinsicnilparentplanes are distinct and neither is the nilplane;the two nils do notcommute. In fact vzv,zvz are nonzero and vz,zv are linearlyindependent.','fresh_n1_linear_parent_atlas':'Atn1,the exact positive defect module has A=u*C2+C+1/u and C*(u2*C2+2*u*C+2)=0. Its only nonstructuralpoleG=u6-u4+1 is covered by actualJ,uprime1/u and Aprime1/A,usingG-u6G(1/u)=u2*(1-u2)unit;A0 has the retained independent unit row identity. Hence the full projective original+i parent kernel is6dimensional off the three positions,and7dimensional on them. Fresh unit5minor/aug12det and all84/49sourceproducts certify each seven kernel for allclosedu.','extended_plus_i_original_AS_parent_support':'Combining the old n!=0,1 result with fresh n1 proof,for every n!=-1,0,3 the original+i ratio targetAS parent lies among (1/u,(1-n)/u)or(h/u,-(h+1)/u),h2-(n-1)h+1=0. In particular atn1 these are (1/u,0),(i/u,-(i+1)/u),(-i/u,-(1-i)/u). The six source has zero nilpluspairing and is non-AS by the original rank2 theorem. The seven quotientpairing remains structuralunit,so an originalAS is outside its inheritedsix hyperplane.','nil_product_corollary_logic':'If vzv=0 then z lies in K_v,so K_v=span(v,z),the excluded Bpoint;similarly forzvz. If vz,zv were linearlydependent,one of its nonzero scalar coefficients and v2=z2=0 would force vzv=zvz=0. Thus both cubic words are nonzero and the two quadratic products independent.','other_scalar_sign':'Formal Gaussian coefficient conjugation gives the opposite Nakayama sign and matching -i parent ratio.','limits':['The n0 full plus-i projective rank-jump atlas is not extended by the n1 calculation. Fresh low parent-degree n0 module attempts have negative finite augmentation tests;no claim that n0 parent support is the same three. The retained n0 originalAS classification is unchanged.','OriginalThreeL/seven-sourceQ/Pf and constructed-family recognition,otherintrinsicratios including remainingn1ratios,unconstructedPzero,otherformsandcompleteAS4remainOPEN.'],'aggregate_fresh_native_and_scalar_products':products,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS globalcyclicsourceunitcover,n0/n1BpointASgluing,andallclosedn1+i parentatlas','seconds',time.monotonic()-st,'products',products,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'global source and n1 parent gluing certificate mismatch'
