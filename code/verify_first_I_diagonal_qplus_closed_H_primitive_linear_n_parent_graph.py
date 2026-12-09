#!/usr/bin/env python3
"""Fixed primitive linear necessity, rational original-n open, exact closed exception."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import CERT as BASE263
from first_I_diagonal_qplus_closed_H_primitive_linear_n_parent_graph import positive_linear_source,primitive_unit_content_and_parent_coefficients,exact_open_rational_n_graph_and_closed_exception

CERT='certificates/first_I_diagonal_qplus_closed_H_primitive_w_linear_necessary_global_parent_V_open_rational_original_n_graph_exact_A_V_closed_exception_bounded.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_primitive_linear_n_parent_graph','first_I_diagonal_qplus_closed_H_primitive_linear_n_parent_graph','first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']

def canonical(v):
 return hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=archive(BASE263)
 assert previous['status']=='GENERAL_QPLUS_ENTIRE_CLOSED_H_ZERO_ACTUAL_TRUE_J_TRACE_E_EQUALS_8_PLUS_2K_ALL_CLOSED_AS_EMPTY_GLOBAL_PARENT_UNIT_MONIC_W_THREE_BOUNDED_COMPLETE'
 linear=positive_linear_source(previous);assert time.monotonic()-st<600
 primitive=primitive_unit_content_and_parent_coefficients(previous,linear);assert time.monotonic()-st<600
 graph=exact_open_rational_n_graph_and_closed_exception(previous,primitive);assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE263]+['code/'+n+'.py'for n in HELPERS]
 out={'status':'GENERAL_QPLUS_ENTIRE_CLOSED_H_ZERO_PRIMITIVE_W_LINEAR_NECESSITY_PARENT_V_OPEN_RATIONAL_ORIGINAL_N_GRAPH_EXACT_A_V_CLOSED_EXCEPTION_BOUNDED_COMPLETE',
 'scope':'Adopted263 original First I diagonal main Punit general qplus AS domain, actual kappa=i*k and f=k^2+2k-1 with every conjugate, n!=-1,0,1,3, regular original u/D1/Aunit/phase h1/closed parent H0. Genuine theta, code u, is distinct from original u with u^2=s. Gives a primitive global w-linear necessary equation V*w+(y-1)*A=0 with explicit parent polynomials A,V; on the explicitly declared parent open V!=0 the original w and n are rational and each closed necessary fibre is empty or one reduced point. On the entire complement A=V=0 retain all adopted263 equations and cubic cover. No claim V is a global unit, closed exception empty/finite/curve, uniform global quadratic cover, whole H0 ASempty/global parent finiteness/ASsufficiency/isomorphisms/fullAS4.',
 'adopted263_source_canonical_sha256':canonical(previous),
 'ancestor_validation_mode':'Adopted263 original genuine theta/y/w/p chart, all original r roots and actual global B=7theta+k-3, p+4+2k units reused by canonical hash. Not fresh full ancestor replay. All following positive cubic cancellations, full linear cross-products, whole-equation actual-unit division, full k3 correction, and actual n open/closed graphs are fresh native checks.',
 'fresh_full_positive_original_five_source_two_quadratics_and_linear_consequence':linear,
 'fresh_whole_linear_actual_unit_content_and_parent_A_V_polynomials':primitive,
 'fresh_exact_V_open_rational_original_n_graph_and_entire_A_V_closed_exception':graph,
 'global_primitive_w_linear_necessity_on_entire_current_AS_domain':True,
 'all_closed_parent_V_nonzero_necessary_w_n_fibre_length_at_most_one_and_reduced':True,
 'all_actual_AS_parent_V_zero_if_and_only_if_A_zero':True,
 'entire_closed_A_V_exception_retains_all_ancestors_and_monic_cubic':True,
 'mathematical_bridge':'Use the adopted263 actual cubic F1. Its leading L and the w3 leading of F0,F2 all divide by the actual phase unit p exactly. Full products (L/p)*Fi-(LCw3(Fi)/p)*F1, actual f correction and nonzero QQ normalization give two necessary quadratics. Their two full leading cross-products give a global w-linear necessary equation. Remove only the already proved actual global units (7theta+k-3),(y+1),(p+4+2k) and a nonzero QQ scalar from the whole linear equation, with complete native synthetic field division, every full k2 product and final k3 product/f correction. The primitive result is V*w+(y-1)*A=0, with explicit parent-only A,V. Since w and y-1 are actual units at every AS point, V=0 iff A=0 there. Thus the whole domain splits into the declared parent open V!=0, with literal w=-c0/V and the displayed rational original n, and the entire closed complement A=V=0. The unknown V is inverted only on its declared open; on the closed part keep every original source and adopted263 monic w3 cover. On each closed open-parent fibre the linear equation gives a quotient/localization of the field itself, so empty or one reduced point; the original affine n slope is an actual unit. Necessary unit factors are cancelled before multiplication, so the graph check never forms the unnecessary over-cap cross-product V*c0. No parent/conjugate/root-branch Norm is inverted.',
 'resource_controls':'Each meaningful stage120s, whole600s,2GiB,1m native products, actual variable degrees100,40000bits, full meaningful phase inputs/references/caches/weights/output100kterms,2M actual constant coefficientcells unchanged. Original2ds+dr+dell<=100/dr+dell<=100 retained through adopted genuine original graphs; theta/y/w/p weights4/3/6/5. Full actual k and all original r roots retained; no k alias, chunking or cap changes. No GF/solver/CAS/CRT/RR in this fixed replay. Synthetic unit divisors have QQ leading scalars7 and1. On V!=0 only, the literal unit V is cancelled before fraction multiplication; all real native polynomial products are checked at full original physical degree<=100. Failed global leading-unit methods, prototype unit-factor mismatch and avoidable over-cap naive graph cross-product are preserved as unadopted history.',
 'remaining':'This is a structural open/closed necessary atlas. The original n is rational on the explicit V-open and the entire remaining closed parent set has the two displayed necessary equations A=V=0. No global V-unit or all-parent fibre degree-two statement is proved. Entire closed exception/global parent finiteness/whole H0 ASempty, p-unfixed n/phase six bound improvement, general qplus/all ratios/forms/coverage/existence/ASsufficiency/isomorphisms/fullAS4 remain OPEN. Retain365 prior required validation commands and five historical broad resource failures; a new individual PASS does not mean366 current fullPASS.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_GENERAL_QPLUS_CLOSED_H_PRIMITIVE_LINEAR_N_PARENT_OPEN_RATIONAL_GRAPH_EXACT_CLOSED_EXCEPTION',time.monotonic()-st,flush=True)
 return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'primitive global linear open/closed original n graph certificate mismatch'
