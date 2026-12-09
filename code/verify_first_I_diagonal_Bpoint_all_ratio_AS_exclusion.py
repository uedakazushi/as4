#!/usr/bin/env python3
"""All closed original Bpoint parent ratios are excluded for target AS.

Fresh full kernel, polynomial row cover, original15Q and positive
polynomial-ratio beta-product identity; no generic weight poles used.
"""
import argparse,hashlib,json,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_Bpoint_general_ratio_kernel import run as kernel
from first_I_diagonal_Bpoint_all_closed_kernel_cover import run as cover
from first_I_diagonal_Bpoint_general_ratio_beta_product import run as originalQ
from first_I_diagonal_Bpoint_polynomial_ratio_beta_product import run as positive
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

PRIOR='certificates/first_I_diagonal_Bpoint_three_ratios_all_closed_AS_exclusion_and_two_nil_noncommutativity.json.gz'
CERT='certificates/first_I_diagonal_Bpoint_all_closed_all_ratio_AS_exclusion_and_distinct_intrinsic_nil_parent_planes.json.gz'

def compute():
 st=time.monotonic();old=archive(PRIOR)
 for p,h in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 b=kernel();c=cover();q=originalQ();r=positive();assert sum(a['native_products']for a in[b,c,q,r])<1000000
 assert b['actual_kernel']['all_original_kernel_entries_exact_zero']and b['actual_kernel']['all_free_projection_entries_exact_identity']
 for a in[b,c,r]:
  key='actual_source_and_beta_denominator_factors'if a is b else'actual_final_weight_denominator_factors';assert {f for f,e in a[key]}<={'u','u^2 + 1','u - 1','u + 1'}
 assert c['all576_original_parent_and_ratio_coefficient_identities_exact']and r['all126_ratio_and_phase_coefficient_identities_exact']
 K=Field(*sp.symbols('n u k'));n,u,k=map(K,K.parameters);z=K.zero
 def dec(a):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,p(a['real']),p(a['imag']),p(a['den'])))
 beta=[[dec(a)for a in row]for row in b['actual_two_nil_pairing_rows_on_kernel']];a=-(u*u-1)**3/((1+K('I'))*u**3*(u*u+1));expected=[[z,z,z,a*k*(k-1),-a*k*(k-1),z],[z,z,z,a*u*u*k*(k+1),-a*u*u*k*(k+1),z]];assert beta==expected
 pins=[PRIOR,'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research/proofs/FIRST_I_DIAGONAL_INTRINSIC_PARENT_RATIO_ATLAS.tex','code/first_I_diagonal_Bpoint_general_ratio_kernel.py','code/first_I_diagonal_Bpoint_all_closed_kernel_cover.py','code/first_I_diagonal_Bpoint_general_ratio_beta_product.py','code/first_I_diagonal_Bpoint_polynomial_ratio_beta_product.py']
 out={'status':'ALL_CLOSED_ALL_INTRINSIC_RATIOS_ORIGINAL_BPOINT_TARGET_AS_EXCLUDED_AND_TWO_NIL_PARENT_PLANES_DISTINCT','base':old['base'],'fresh_actual_all_ratio_Bpoint_six_kernel':b,'fresh_all_closed_original_parent_row_cover':c,'fresh_actual_original_fifteen_Q_and_generic_diagnostic':q,'fresh_positive_polynomial_ratio_beta_product':r,'explicit_beta_formula_verified_all12_coefficients':True,'explicit_beta_formula':'a=-(u2-1)^3/((1+i)*u3*(u2+1));betaPlus=a*k*(k-1)*(psi3-psi4);betaMinus=a*u2*k*(k+1)*(psi3-psi4).','all_closed_full_source_logic':'B has an exact constant free-row identity projection R,MB=0,and I-BR=L(k)M with only structural-unit denominators. Hence every closed parent kernel equals imB and has dimension6,for every finite k and every closed basepoint. No selected generic rank minor is inverted.','all_closed_original_Q_logic':'On the entire six source betaPlus*betaMinus=sum_i(lambda_i0+k*lambda_i1)Q_i. All126 k/phase coefficients are exactly remultiplied. Final weight poles onlyu,u2+1. The earlier generic9row solution has two additional k/u poles and is only diagnostic;they are absent from the positive polynomial identity. Thus original15Q=0 implies betaPlus*betaMinus=0 for every closed k.','all_closed_AS_logic':'The parent equation is (1-kappa)*v*z=(1+kappa)*z*v. For every finite kappa its two coefficients do not vanish simultaneously. Together with v2=z2=0 it implies vzv=zvz=0,including kappa=+1,-1 where one quadratic product is zero. Both nils therefore lie in the radical of both nil pairings. Retained originalAS rank2 says both radicals equal span(v,z). In the regularframe(v,z,d,a),both beta pairings must be nonzero,contradicting the originalQ identity. Thus no originaltargetAS has the Bpoint parent at ANY intrinsic ratio.','distinct_intrinsic_nil_parent_planes':'If K_v=K_z,then the shared plane contains v and z,so equals span(v,z) and is exactly the excluded Bpoint parent. Conversely either K_v=span(v,z) or K_z=span(v,z) gives a Bpoint instance after selecting that nil. Thus the two intrinsic parent planes are distinct and neither is the nil plane on the entire stated originalAS domain.','other_scalar_sign':'Formal Gaussian coefficient conjugation gives the opposite scalar Nakayama sign;the all-ratio set is preserved.No realpoint or twist-equivalence assumption.','limits':['The original15Q scheme can contain non-AS points;no unnecessary full necessary-scheme emptiness is asserted.','Other parent positions,plus-i originalThreeL/sourceQ/Pfrecognition,generalratio parentclosedcomplement,n0/n1gluing,unconstructedPzero,otherformsandcompleteAS4remainOPEN.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS allclosed allratio originalBpoint AS exclusion and distinctnilparentplanes','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'Bpoint all-ratio AS exclusion certificate mismatch'
