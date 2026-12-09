#!/usr/bin/env python3
"""Eliminate both projective coordinate boundaries for nonexceptional ratios."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_entire_regular_parent_AS_exclusion import compute as compute227,CERT as BASE227
from first_I_diagonal_global_cyclic_twelve_source_unit_cover import run as cyclic_source
from first_I_diagonal_projective_parent_J_boundary import transport,universal_P_and_projective_parent
SOURCE='certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz'
CERT='certificates/first_I_diagonal_nonexceptional_intrinsic_ratios_entire_projective_parent_A_D_units_actual_J_original_cyclic_source_and_universal_P.json.gz'
HELPERS=['first_I_diagonal_projective_parent_J_boundary','first_I_diagonal_global_cyclic_twelve_source_unit_cover','verify_first_I_diagonal_A_zero_entire_regular_parent_AS_exclusion']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=compute227();assert old==archive(BASE227),'fresh227 WHOLE differs from frozen gold';prior=archive(SOURCE)
 for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 source=cyclic_source();assert json.loads(json.dumps(clean(source)))==prior['fresh_global_original_cyclic_twelve_source_constant_minor'],'fresh full original cyclic source section mismatch'
 assert source['all54_pivots_parameter_independent']and source['all3072_full_original_cyclic_source_coefficients_exact_zero'];J=transport(source);P=universal_P_and_projective_parent(J)
 assert J['main_P_preserved_by_symmetric_block_congruence']and P['parent_map']['D_zero_A_nonzero_maps_to_A_zero_D_nonzero'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE227,SOURCE]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_NONEXCEPTIONAL_RATIO_PROJECTIVE_PARENTS_HAVE_A_D_AS_UNITS_ALL_CLOSED_COMPLETE','scope':'Original first-I diagonal main-P-unit AS, n!=-1,0,3, regular u(u²-1)(u²+1)!=0, intrinsic ratio kappa=i*k with k²!=1, both nil lines and both scalar Nakayama signs. Parent e=(A,0,C,D) modulo the chosen nil, homogeneous projective coordinates. No additional generic parent minors assumed.',
 'fresh227_whole_parent_AS_exclusion_sha256':hashlib.sha256(json.dumps(old,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh_original_global_cyclic_twelve_source':json.loads(json.dumps(clean(source))),'fresh_actual_J_frame_and_all_original_phase_covariance':J,'fresh_universal_main_P_and_homogeneous_projective_parent_map':P,
 'entire_projective_parent_A_zero_original_AS_empty':True,'entire_projective_parent_D_zero_original_AS_empty':True,'all_original_AS_intrinsic_parents_have_A_D_nonzero':True,'remaining_projective_parent_chart':'D=1, A invertible; e=(A,0,C,1), no other parent denominator/gate made a unit',
 'logical_bridge':"ActualJ(a,b,c,d)=(d,c,b,a) preserves diagonal(n,t). Full192F-covariance entries, actual12phase map/all792 C-source entries andboth involution identities fresh verified; symmetric6blockdet=1 anduniversal15variable6Pfaffiancongruence givesP'=P. GL4 preservesASandscalarNakayama/rightcyclicconditions. u'=1/u andJnil=-targetnil afterphysicalclear; Je-C*v'=(D,0,uC,A), so projectiveparent(A,C,D)->(D,uC,A), ratio unchanged by nilscale/e-modnil. D0,A!=0 maps exactlytoA0,D!=0 excluded227. A=D0 is retainedallratioBpointempty. A0,D!=0 already227. ThereforeADnonzero forEVERYoriginalASinthisscope, allclosed/bothnil/bothNak. This excludesaformerlyuncoveredprojectiveboundary,notfullgenericparentcomplement.",
 'verification_scope':'Fresh227 WHOLE includingfresh226/original193/194 matchesgold. Freshoriginalcyclicsource constant54minor/all3072identities matches retainedSOURCEsection, notthewholeSOURCEverifier. AllnewJactualframe/phase maps anduniversalmainP/parenttransportnative. AdoptedallratioBpointtheorem/sourcecoverage andpins retained. No finitepoint ranks, genericminorunit assumption orWIP proofinput.',
 'remaining':'Nonexceptionalratio residualparent A,D units, generalA,C allcloseddegenerationloci stillOPEN. Positive-i constructedK4classification/opposite-i exclusion/n0/n1 previousresults retained. Othernormalizations/forms/globalcoverage/ASsufficiency/fullisomorphisms remainOPEN.',
 'resource_controls':'Meaningfulstage120s/whole600s/2GiB/1mproducts/eachactualvariable100/40000bit/100kterms/2mconstantcells. Actualu reciprocal map fullycleared, no kappavariablechange; generic15coefficient6Pfaffianidentity explicitlymultiplied.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ALL_CLOSED_NONEXCEPTIONAL_PROJECTIVE_PARENT_A_D_AS_UNITS',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'projective parent AD-unit fixed certificate mismatch'
