#!/usr/bin/env python3
"""Fixed all-closed true trace exclusion and global monic cubic necessary cover."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_trace_inverse_parent_monic_z_four_v2 import CERT as BASE262
from first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import INPUT,genuine_w_chart_and_five_sources,closed_special_trace_sources,closed_special_trace_unit,global_monic_cubic_cover

CERT='certificates/first_I_diagonal_qplus_closed_H_true_J_trace_e_minus_8_minus_2k_closed_AS_empty_global_parent_unit_monic_w_three_bounded.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three','first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']

def canonical(v):
 return hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));fixed=archive(INPUT);previous=archive(BASE262)
 assert canonical(previous)==fixed['adopted262_source_canonical_sha256']
 chart=genuine_w_chart_and_five_sources(previous);assert time.monotonic()-st<600
 closed=closed_special_trace_sources(chart);assert time.monotonic()-st<600
 unit=closed_special_trace_unit(closed,fixed);assert time.monotonic()-st<600
 cover=global_monic_cubic_cover(chart,closed,unit);assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE262,INPUT]+['code/'+n+'.py'for n in HELPERS]
 out={'status':'GENERAL_QPLUS_ENTIRE_CLOSED_H_ZERO_ACTUAL_TRUE_J_TRACE_E_EQUALS_8_PLUS_2K_ALL_CLOSED_AS_EMPTY_GLOBAL_PARENT_UNIT_MONIC_W_THREE_BOUNDED_COMPLETE',
 'scope':'Adopted262 original First I diagonal main Punit general qplus AS domain, actual kappa=i*k and f=k^2+2*k-1 with every conjugate, n!=-1,0,1,3, regular original u/D1/Aunit/phase h1/closed parent H0. New genuine theta, code u, is distinct from original u with u^2=s. Excludes the entire actual u=(3-k)/7, equivalently true J trace e=8+2k, closed AS part. Gives the actual global parent units 7u+k-3 and e-8-2k and a monic w3 ambient necessary cover, with closed fixed actual u/y/p/k necessary fibre length<=3 and fixed original r/s/p/k n candidates<=3. Not whole H0 ASempty/global parent finiteness/ASsufficiency/isomorphisms/fullAS4.',
 'adopted262_source_canonical_sha256':canonical(previous),
 'ancestor_validation_mode':'Adopted262 original positive genuine theta/y/z/p source chart, all original r roots, 21 ASunit gates and actual phase p+4+2k unit reused by canonical hash. Not fresh full ancestor replay. Every following genuine w source/unit graph, original w weight, closed parent specialization, numeric K inverse, literal QQ identity, cubic leading and n/trace graphs is freshly checked.',
 'fresh_genuine_w_two_way_original_graph_all_five_sources_and_units':chart,
 'fresh_closed_actual_true_trace_special_sources_and_full_k_positive_backmaps':closed,
 'fresh_literal_five_QQ_actual_closed_AS_unit_whole_identity':unit,
 'fresh_global_actual_parent_unit_monic_cubic_ambient_cover_and_n_true_trace_graphs':cover,
 'closed_actual_u_equals_3_minus_k_over_7_original_AS_empty':True,
 'closed_actual_true_J_trace_e_equals_8_plus_2k_original_AS_empty':True,
 'actual_7u_plus_k_minus_3_unit_on_entire_current_H0_AS_domain':True,
 'actual_true_J_trace_e_minus_8_minus_2k_unit_on_entire_current_H0_AS_domain':True,
 'all_closed_fixed_actual_u_y_p_k_necessary_w_fibre_length_at_most_three':True,
 'all_closed_fixed_actual_original_r_s_p_k_n_candidates_at_most_three':True,
 'mathematical_bridge':'Every adopted262 source has eu>=ez termwise, so w=u*z gives five polynomials with the exact positive original backmap Fw(u,y,u*z,p,k)=Fz. Every new ASunit numerator is u^h times its old unit under this graph, with u already a unit. The independent original graph w=4sr(nr-r2-r-1)/((s+r)^2(r-1)^2) has conservative original physical weight6. The second source has w-degree3 and leading (2^28/7)*(4-9k)*(7u+k-3)*p*(p+4+2k) modulo actual f. Its numeric scalar has checked nonzero Norm2^56/7; no parent-dependent Norm is inverted. At u=(3-k)/7, all five sources and 22 unit numerators are freshly substituted with full raw k products and explicit (u-(3-k)/7),f correction graphs, giving94/70/134/134/122terms. Five literal QQ weights yield the actual unit product w*(1-y)*(1-y^2+w)*(w+(3-k)/7-(y-1)^2), with full actual-k2 products and f correction, excluding every closed AS point on this boundary. Hence 7u+k-3 is an actual parent unit globally on the current AS domain. Since u=4/(e+2), u*(e-8-2k)=-(10+2k)*(7u+k-3)/7 modulo f, and the numeric scalar has nonzero Norm8/7; this gives the stated genuine J-trace unit. The already proved p and p+4+2k units then make the literal, w-independent cubic leading coefficient invertible everywhere. Normalize it literally for a monic cubic ambient necessary cover before w-dependent unit gates. No three-branch Norm is inverted. Each closed necessary fibre is a quotient/localization of a degree-three algebra, so has length<=3. n is affine in w with actual unit slope4(1-u)/(u*(y^2-1+u)), proving the fixed original r/s/p/k candidate bound. The p-unfixed old n/phase six bound is unchanged.',
 'resource_controls':'Each meaningful stage120s, whole600s,2GiB,1m native products, actual variable degrees100,40000bits, full meaningful phase inputs/references/caches/weights/output100kterms,2M actual constant coefficientcells unchanged. Original2ds+dr+dell<=100/dr+dell<=100 retained through genuine original graphs; final theta/y/w/p weights4/3/6/5. Every eu-ez profile checked before construction; no k alias/chunking/cap changes. Discovery full k-two-basis GF cap15 rank954 with actual1281206cells, QQ954-square Dixon923130cells,636weightterms1690bits, full native3.470s PASS; the 120.020s direct QQ CAS timeout remains unadopted. Fixed replay has no GF/solver/CAS/CRT/RR. Changed literal weight is rejected. Only parent-independent numeric Q(k) constants use checked nonzero Norm inverses.',
 'remaining':'The true trace boundary is ASempty, the parent factors are actual global units, and the degree-four ambient necessary cover improves to degree-three in genuine w. Entire H0 ASempty, entire P23=0, global parent finiteness, p-unfixed n/phase bound improvement, general qplus/all other ratios/forms/coverage/existence/ASsufficiency/isomorphisms/fullAS4 remain OPEN. Retain all364 prior required validation commands and five historical broad resource failures; a new individual replay PASS does not imply365 current fullPASS.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_GENERAL_QPLUS_CLOSED_H_TRUE_TRACE_E_SPECIAL_ALL_CLOSED_AS_EMPTY_GLOBAL_PARENT_UNIT_MONIC_W_THREE',time.monotonic()-st,flush=True)
 return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'true trace special unit and cubic cover certificate mismatch'
