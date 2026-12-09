#!/usr/bin/env python3
"""New literal proof, reusing the adopted253 necessary-scalar theorem by hash.
This checker does not re-run the previously adopted whole ancestor computation.
All previous validation commands remain required in the research task.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_uniform_parent_n import CERT as BASE253
from first_I_diagonal_qplus_closed_H_r_cyclotomic_six_unit import INPUT,five_original_parent_n_minus_two_cubed_unit
CERT='certificates/first_I_diagonal_qplus_closed_H_r_squared_minus_r_plus_one_five_literal_QQ_n_minus_two_cubed_unit_all_closed_original_AS_empty_global_unit.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_r_cyclotomic_six_unit','first_I_diagonal_qplus_closed_H_r_cyclotomic_six_unit','first_I_diagonal_A_zero_V_zero_global_two_annihilators']
def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=archive(BASE253);fixed=archive(INPUT);digest=hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest();assert digest==fixed['adopted253_whole_necessary_source_theorem_sha256'];assert previous['uniform_monic_parent_n_six_necessary_relation_valid_entire_current_closed_H_zero_AS_domain'];unit=five_original_parent_n_minus_two_cubed_unit(previous,fixed);assert unit['all_closed_H_zero_r_squared_minus_r_plus_one_original_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE253,INPUT]+['code/'+name+'.py'for name in HELPERS]
    out={'status':'GENERAL_QPLUS_ENTIRE_CLOSED_H_ZERO_ACTUAL_R_SQUARED_MINUS_R_PLUS_ONE_FIVE_LITERAL_QQ_N_MINUS_TWO_CUBED_UNIT_ALL_CLOSED_ORIGINAL_AS_EMPTY_GLOBAL_UNIT_BOUNDED_COMPLETE',
    'scope':'OriginalFirstIdiagonalmainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1,closedPARENTH0. Actualr=uA, both roots of r²-r+1 retained. Prior248 mR_num=nr-r²-r-1 is an ASunit on all current H0 domain. On g=r²-r+1=0, mR_num=r(n-2), hence n-2 is an ASunit there; not asserted globally. All closed g0 AS points excluded, then add g as an ASunit on all current H0. NotHnonzero/finiteparent/globalH0empty/ASsufficiency/fullAS4.',
    'adopted253_whole_necessary_source_theorem_sha256':digest,
    'ancestor_validation_mode':'ADOPTED_FROZEN_THEOREM_REUSED_CANONICAL_HASH_CHECKED_NOT_RECOMPUTED_BY_THIS_NEW_CHECKER; all prior validation commands retained; the new literal positive identity and closed known-unit graph are freshly verified.',
    'fresh_five_original_parent_scalar_literal_QQ_n_minus_two_cubed_unit_all_full_original_products':unit,
    'all_closed_H_zero_actual_r_squared_minus_r_plus_one_original_AS_empty':True,
    'r_squared_minus_r_plus_one_AS_unit_on_entire_current_original_closed_H_zero_AS_domain':True,
    'mathematical_bridge':'The already adopted253 theorem supplies five necessary original parent scalar polynomials. No assumption of AS sufficiency is made. Literal five QQ weights satisfy sum W_i P_i=(n-2)³+fQ_f+gQ_g in the original whole polynomial ring; all raw k² products and original r degrees, exact quotient corrections and product-back are freshly verified. Prior248 known ASunit mR_num=nr-r²-r-1 equals r(n-2)-g, checked as a polynomial identity, so on g=0 the target (n-2)³ is nonzero. All necessary P_i=0 give a contradiction. Both actualr roots and all actualk conjugates are retained. Unknown parent/conjugate norms are not inverted. Only after all closed g0 points are excluded is g added as a global H0 ASunit.',
    'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariables100/40000bit/full100kphase-reference-input-outputterms/2Mconstantcells unchanged; original2ds+dr+dell<=100 anddr+dell<=100 enforced. Discovery1048QQsquare1099352cells9.294s2973bits; whole original native7products36180rawrefs+5104inputs+wholeoutputs/corrections<100k11.576s, max(n,s,r,ell,k)=12,28,20,0,2. FixednoGF/CRT/RR/CAS/solver. This checker deliberately reuses a hash-matched adopted theorem, it does not claim to have freshly replayed ancestor253.',
    'remaining':'New unit r²-r+1, equivalently a-1 with actualJtrace a=r+1/r, excludes a precise closed subset. Together with the other separately proved r²+r+1 unit it removes a=±1 from current H0 AS parents. Remaining parent curve classification/finiteparent/H0empty/recognition/ASexistence/sufficiency/isomorphisms/generalqplus/otherforms/fullAS4 OPEN; retain all previously required validation commands and five old broad resource failures.',
    'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GENERAL_QPLUS_ENTIRE_CLOSED_H_ZERO_ACTUAL_R_CYCLOTOMIC_SIX_AS_EMPTY_GLOBAL_UNIT',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'global H0 actual r cyclotomic-six AS-unit fixed certificate mismatch'
