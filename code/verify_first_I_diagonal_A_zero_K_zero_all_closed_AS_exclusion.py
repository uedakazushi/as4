#!/usr/bin/env python3
"""Original AS exclusion for the entire A=0,K=0 parent divisor, all closed values."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_proper_K_zero_all_closed_source import source,unit_frame,Gb_frame,open_phase,closed_G4_source
from first_I_diagonal_A_zero_proper_K_zero_all_closed_positive_unit import generic,closed,INPUT
BASE='certificates/first_I_diagonal_A_zero_K_closed_original_AS_parent_support_and_C_zero_exclusion_all_closed.json.gz'
PROPER='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
CU='certificates/first_I_diagonal_C_equals_u_K_zero_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_K_zero_original_AS_exclusion_all_closed_positive_unit.json.gz'
HELPERS=['first_I_diagonal_A_zero_proper_K_zero_all_closed_source','first_I_diagonal_A_zero_proper_K_zero_all_closed_positive_unit','first_I_diagonal_h_u_split_quadric_frame','first_I_bounded_sparse_functionfield_weights']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE);proper=archive(PROPER);fixed=archive(INPUT)
 for path in(BASE,PROPER,N1,CU):
  for name,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 seed=base['fresh_actual_Q15_coefficient_homomorphism_on_K_and_parent_scalar'];four=proper['fresh_actual_original15Q_four_source']
 assert seed['actual_K_image_zero_and_parent_scalar_image_zero'] and seed['all150_original_Q_coefficient_images_constructed_in_explicit_homomorphism']
 assert four['actual_phase_names']==['S','F','G','b'] and four['all150_original_Q_coefficients_exact']
 s=source(seed,four['actual_beta_coordinate_unit_times_last_phase']);f=unit_frame(s);g=Gb_frame(f,s);op=open_phase(g,s);gen=generic(op,fixed);g4source=closed_G4_source(g,s)
 cases={tag:closed(tag,g4source if tag=='G4'else op,fixed)for tag in('linear','G4','F20')}
 assert all(r['all_closed_positive_unit_coefficients_exact']for r in cases.values())
 assert gen['all_char_zero_positive_unit_coefficients_exact']and gen['all_denominator_factors_covered']
 assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE,PROPER,N1,CU,INPUT]+['code/'+name+'.py'for name in HELPERS]
 out={'status':'ALL_CLOSED_A_ZERO_K_ZERO_ORIGINAL_AS_EXCLUSION_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,K=u2*k-k2-k-1=0:NOoriginalASallclosed,ALLC. Bothuroots and negativeNak by Gaussianconjugation. Not globalAS4 completion.',
 'fresh_c_equals_C_over_u_original_Q_source':s,'fresh_four_unit_quadric_frame':f,'fresh_positive_Gb_unit_quadric_frame':g,'fresh_G4_open_single_phase_necessities':op,'fresh_generic_positive_unit_identity':gen,'fresh_G4_closed_two_phase_necessities':g4source,'fresh_all_closed_positive_unit_identities':cases,
 'logical_bridge':'175 excludes n1. 178 excludes C0 and gives S0=n*u*k+C*R=0/Runit for properC(u-C)unit;180 excludes C=u onK0. In propercase c=C/u, T=k2+k+1,t=k2+1,R=3k2+3k+1,u2=T/k,n=-cR/k. Only c,c-1,k,k+-1,T,t,R,cR+-k,cR+3k are working units; C=u-only q+-/leadingcubic gates NOT assumed. Retained177 all-k properfourkernel covers every originalcandidate, beta unit times b. Fresh both-root coefficient map and physicalunit/betamaps; physical(S,F,G,b)=(S,F,G,u*bhat), each Q row divided only by u parity and a working unit. Nonzero beta=>bhat!=0, homogeneous normalize bhat=1. Fresh four unitpivots FG,F2,SF,SG and positive Gb Bezout (9k+3)(k2+2k-1)-(3k+7)(3k2-1)=4, without either factor inverse. Full positive coefficients to all15Q. On G4=k4+2k3+2k2+2k-1 unit, last residual Fb coefficient=-8G4(c-1)k4 gives F(S), monicGb gives G(S); all16pullbacks and unit normalizations leave13scalar necessities. Generic fixed weights give Dc2=sumWi*Ii where Dc=c(c-1)(cR+k)(cR-k)(cR+3k) is unit. Every coefficient denominator factors into baseunits and three squarefree pairwise coprime irreducible factors3k+1,G4,F20; all25roots retained. Linear/F20 fields use G4unit justified by gcd. G4closed retains F,S, eliminates only G by monicGb, never inverts G4. Full char0 source/product minpoly division multiplybacks in each field verify Dc^m=sumWi*Ii, m=1/2/2. Since Dc is unit all three closed cases contradict necessities. Therefore no properAS anywhere onK0; endpoints178/180 and n1175 prove wholeA0K0 allclosed.',
 'retained_verification_scope':'175/177/178/180 literal original-source and closed exclusion certificates/all pinned hashes retained; old full executions not freshly repeated. Fresh all150 proper-Q coefficient maps, phase parity and beta/physical units, 150+160 positive frame coefficient equations, all16open/closed pullbacks, full generic rational-function and all three number-field positive identities, no root selected.',
 'resource_controls':'120s per meaningful stage,600s whole,2GiB. Each arithmetic instance <=1m nativeproducts/100 eachparameterdegree/40000bits/100kterms; no discovery CAS required. F20 fixed literalweights32.55MB, actual replay coefficients under10000bits and stagesunder120s. No expected gold overwritten; only new archive name. Numerical samples not used as proof.',
 'remaining':'A0K0 originalAS exclusion complete in stated mainPunit physical chart. Thus any remaining A0AS has Kunit. ProperC(u-C)unit,Kunit and C=u,Vunit,Delta0curve remain OPEN, as do other closed parent supports/forms and globalAS4 classification.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_A_ZERO_K_ZERO_ORIGINAL_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'A0K0 allclosed AS exclusion certificate mismatch'
