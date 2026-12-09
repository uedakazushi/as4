#!/usr/bin/env python3
"""Constructed diagonal AS iff Punit away from an explicit finite residue.

Global projective P-ratios remove E/F coefficient chart boundaries.
This is constructed-family sufficiency, not original candidate exhaustion
or complete AS4. Actual100/40000bits,scalar1600/250000bits,120s/600s/2GiB.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_diagonal_remaining_rational_nil_intrinsic_raw_planes import run as planes
from first_I_diagonal_remaining_rational_nil_intrinsic_rank_probe import run as kernels
from first_I_diagonal_remaining_rational_nil_mixed_norm_probe import run as norm
from first_I_diagonal_remaining_rational_nil_parent_rank_factored_norm_probe import run as secondary
from first_I_diagonal_remaining_rational_nil_actual_P_norm import run as pnorm
from first_I_diagonal_remaining_rational_nil_global_norm_ratios import run as ratios
from first_I_diagonal_remaining_rational_nil_reflection_finite_reduction import run as reflection
from first_I_diagonal_remaining_rational_nil_mixed_involution import run as involution
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_constructed_AS_finite_residue.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();previous='certificates/first_I_diagonal_remaining_all_pairings_in_actual_mixed_chart.json.gz';old=archive(previous)
    for p,sha in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    first=archive(old['previous_finite_reduction']['certificate'])
    for p,sha in first['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    stage();pr=planes();stage();ki=kernels();stage();nn=norm('ann');stage();pp=pnorm();stage();ss=secondary((0,2));stage();rr=ratios();stage();ii=involution();stage();re=reflection();assert re['P1xP1_intersection_bound']==17664 and re['D_and_reflection_bidegrees']==[92,96]
    assert ii['main_P_homogeneous_degree']==3 and ii['pair_and_secondary_minor_homogeneous_degree']==6 and ii['u_inverse_fixes_actual_table_C_R_W']
    assert ki['all_direct_intrinsic_primary_and_original_secondary_kernel_products_exact']and ki['all_three_ann_kernel_products_exact'];assert len(ki['three_actual_raw_plane_proportionalities_checked'])==3
    pins=['code/first_I_diagonal_remaining_rational_nil_intrinsic_raw_planes.py','code/first_I_diagonal_remaining_rational_nil_intrinsic_rank_probe.py','code/first_I_diagonal_remaining_rational_nil_parent_rank_factored_norm_probe.py','code/first_I_diagonal_remaining_rational_nil_actual_P_norm.py','code/first_I_diagonal_remaining_rational_nil_global_norm_ratios.py','code/first_I_diagonal_remaining_rational_nil_reflection_finite_reduction.py','code/first_I_diagonal_remaining_rational_nil_mixed_involution.py','research_inputs/first_I_diagonal_remaining_rational_nil_normalized_plane_candidate.json.gz',previous,'certificates/first_I_diagonal_remaining_finite_pairing_obstruction.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_all_constructed_Pzero_target_exclusion.json.gz','certificates/first_I_diagonal_L_zero_all_constructed_individual_Punit_AS.json.gz','certificates/first_I_diagonal_M_zero_all_constructed_individual_Punit_AS_and_uniform_Aut.json.gz','certificates/first_I_diagonal_H_zero_all_constructed_individual_Punit_AS.json.gz','research/proofs/FIRST_I_DIAGONAL_CLOSED_EMBEDDING_P_DIVISOR_AND_COVERAGE_OPEN.tex','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex','research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex','research/proofs/FIRST_I_DIAGONAL_REMAINING_ALL_PAIRINGS.tex']
    out={'status':'CONSTRUCTED_DIAGONAL_TARGET_AS_IFF_INDIVIDUAL_PUNIT_OUTSIDE_EXPLICIT_FINITE17664_COEFFICIENT_SET','base_domain':'n!=-1,3,t(T-4)!=0;no domain/noetherian/PBW assumption','exact_remaining_marker_global_sufficient_open':'n=h+1+h^-1,t=u+u^-1,h(h2-1)u(u4-1)LMH A46(h,u) u48 A46(h,u^-1)!=0; E0/F0 included','fresh_original_intrinsic_raw_planes':pr,'fresh_original_kernel_cycle_and_scalar_ratios':ki,'actual_lambda_quartic_Gaussian_norm':nn,'actual_main_P_quartic_norm':pp,'actual_secondary_rank2_factored_norm':ss,'exact_global_projective_norm_ratio_ledgers':rr,'actual_coefficient_involutions_and_homogeneous_degrees':ii,'exact_h_reflection_finite_reduction':re,'original_projective_cover_logic':'The original full finiteflat4 conic intersection is used throughout. P is a nowherezero cubic section over LMHunit and trivializes O3. D/P and homogeneous pair determinants/P2 are global regular functions. On Dunit the normalized nil annihilator is a global Cramer ratio of cubic minors, so secondary minor/P2 is also global. Their exact affine norms have no E/F support, and therefore give allclosed units on the original cover, including its old affine boundaries. No inference of a defined projective point map from primitive relation-row independence is used.','all_degree_AS_logic':'The nil3 norm and its Gaussian conjugate give both left/right ranks; u inversion supplies both nils. Three actual homogeneous cofactor charts and their positive312 cover give canonical quotient rank2, raw plane independence, secondary rank2 and two perfect pairings. The all-degree scalar Frobenius and two-perfect-pencil Koszul-family lemmas then give Koszul AS4. Raw cofactor planes are defined at a0zero; a0normalization is only an exact function-field verification device.','finite_residue_logic':'If one h lift has good D=A46*Au, the retained actual J makes all8 remaining marked points AS. Both h lifts bad forces D=hreflectD=0. Exact coprimality and bidegrees92/96 bound the geometric h/u intersection by17664, and its image in n/t is the explicit finite possible residue. L/M/H curves, h1 individualPunit sufficiency and global constructedPzero exclusion complete the iff statement off that finite image.','retained_group_results':'The full original graded-isomorphism criterion and uniformAutGm/no nonidentityunipotents apply to all newly proved constructed targetAS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The finite17664 image is a possible unresolved set,not a count of non-AS points or a list of isomorphism classes. Known G0/n0 and other completed loci remain covered even there.','This is constructed diagonal sufficiency; original allclosed candidate exhaustion, other forms and completeAS4 remainOPEN.']}
    assert time.monotonic()-start<600;signal.alarm(0);print('PASS constructed diagonal AS iff individualPunit outside explicit finite17664 set','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'constructed diagonal finite AS residue certificate mismatch'
