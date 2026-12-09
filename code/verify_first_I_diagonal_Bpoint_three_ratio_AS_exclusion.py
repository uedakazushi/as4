#!/usr/bin/env python3
"""All-closed AS exclusion at the Bpoint for ratios0,+i,-i.

Includes global noncommutativity of the two original nil generators on
the stated mainPunit AS domain. No general other-ratio exclusion claim.
"""
import argparse,hashlib,json,time
from first_I_diagonal_Bpoint_special_ratio_nil_pairing_identities import run as identities
from first_I_diagonal_plus_i_Bpoint_full_nil_pairing_zero import run as fullzero
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

NORMAL='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
PRIOR='certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz'
CERT='certificates/first_I_diagonal_Bpoint_three_ratios_all_closed_AS_exclusion_and_two_nil_noncommutativity.json.gz'


def compute():
 st=time.monotonic();old=archive(PRIOR);nn=archive(NORMAL)
 for data in[old,nn]:
  for p,h in data['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 rr=identities();zz=fullzero();assert rr['native_products']+zz['native_products']<1000000;assert [r['k']for r in rr['special_ratio_identities']]==[0,1,-1]
 for r in rr['special_ratio_identities']:assert r['all_original_coefficient_identities_exact']and {f for f,e in r['actual_final_weight_denominator_factors']}<={'u','u^2 + 1'}
 assert zz['all96_original_nil_pairing_coefficients_exact_zero'];assert all(not(c['real']or c['imag'])for row in zz['actual_nil_plus_pairing_linear_coefficient_matrices']for co in row for c in co)
 pins=[PRIOR,NORMAL,'research/proofs/FIRST_I_DIAGONAL_ALL_CLOSED_NORMAL_NIL_AS_EXCLUSION.tex','research/proofs/FIRST_I_DIAGONAL_INTRINSIC_PARENT_RATIO_ATLAS.tex','code/first_I_diagonal_Bpoint_special_ratio_nil_pairing_identities.py','code/first_I_diagonal_plus_i_Bpoint_full_nil_pairing_zero.py']
 out={'status':'ALL_CLOSED_ORIGINAL_BPOINT_RATIOS0_PLUSI_MINUSI_TARGET_AS_EXCLUDED_AND_TWO_NILS_DO_NOT_COMMUTE',
 'base':'n!=-1,0,1,3;u(u2-1)(u2+1)unit;t=u+1/u;sourceNakayama+i;originalmainPunit targetAS;no threeL or constructed-family assumption.',
 'fresh_actual_nil_pairing_and_parent_row_identities':rr,'fresh_plus_i_entire_Bpoint_source_nil_pairing_zero':zz,
 'parent_point':'[A:C:D]=[0:1:0],e=c;v+=b-c/u,v-=b-u*c.',
 'quantum_plane_identity':'v-=v++(1/u-u)*c. At kappa0,+i,-i,the parent relation is v+*v-=q*v-*v+ with q=(1+kappa)/(1-kappa),respectively1,i,-i,allnonzero. Both nil squares vanish. Thus each opposite nil lies in the radical of the other nil pairing.',
 'all_closed_AS_logic':'The retained normalnil theorem says each nil pairing has rank2 on every originalmainPunit targetAS. Its radical is therefore the plane spanned by the two independent nils. In the regularbasis(v+,v-,d,a),both beta+=w(v+,d,v+,a)andbeta-=w(v-,d,v-,a)must be nonzero. The exact parent row identities force bothbetazero at kappa0,betapluszero at+i,andbetaminuszero at-i. All weight denominators are structuralunitsu,u2+1. Hence each of these three Bpoint strata has no targetAS at ANY closed basepoint. The+i whole6source pairing is also identicallyzero,independently of Q/Pf conditions.',
 'two_nil_noncommutativity':'If the two nils commute in an originaltargetAS,then each lies in the radical plane of the other. Their nonzero symmetric product follows from the originalPunit S_v kernel theorem,so the intrinsic parent is theBpoint withratio0. The completed exclusion contradicts this. Thus[v+,v-]!=0 at every originaltargetAS on the stated base.',
 'other_scalar_sign':'FormalGaussiancoefficientconjugation proves the same statement for sourceNakayama-i,since the excluded ratio set0,+i,-i is preserved. No realclosedpoint assumption or twist-equivalence claim is made.',
 'limits':['Other Bpoint ratios are OPEN;the failed all-ratio linear annihilator guess is not asserted.','The plus-i Bpoint exclusion is an AS exclusion;possible Punit necessary points onT2 are not relabeled absent.','OriginalthreeL necessity,fullsourceQ/Pfrecognition,n0/n1gluing,unconstructedPzero,otherformsandcompleteAS4remainOPEN.'],
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS original allclosedBpoint ratios0,+i,-i AS exclusion and two-nil noncommutativity','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'Bpoint three-ratio originalAS exclusion certificate mismatch'
