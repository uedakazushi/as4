#!/usr/bin/env python3
"""Fixed global H0 actual r cyclotomic-three AS-unit exclusion."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_uniform_parent_n import compute as compute253,CERT as BASE253
from first_I_diagonal_qplus_closed_H_r_cyclotomic_three_unit import INPUT,five_original_parent_n_cubed_unit
CERT='certificates/first_I_diagonal_qplus_closed_H_r_squared_plus_r_plus_one_five_literal_QQ_n_cubed_unit_all_closed_original_AS_empty_global_unit.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_r_cyclotomic_three_unit','first_I_diagonal_qplus_closed_H_r_cyclotomic_three_unit','verify_first_I_diagonal_qplus_closed_H_uniform_parent_n','first_I_diagonal_qplus_closed_H_uniform_parent_n','first_I_diagonal_A_zero_V_zero_global_two_annihilators']
def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute253();assert previous==archive(BASE253),'fresh253 WHOLE differs from adopted uniform parent n-six cover';fixed=archive(INPUT);unit=five_original_parent_n_cubed_unit(previous,fixed);assert unit['all_closed_H_zero_r_squared_plus_r_plus_one_original_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE253,INPUT]+['code/'+name+'.py'for name in HELPERS]
    out={'status':'GENERAL_QPLUS_ENTIRE_CLOSED_H_ZERO_ACTUAL_R_SQUARED_PLUS_R_PLUS_ONE_FIVE_LITERAL_QQ_N_CUBED_UNIT_ALL_CLOSED_ORIGINAL_AS_EMPTY_GLOBAL_UNIT_BOUNDED_COMPLETE',
    'scope':'OriginalFirstIdiagonalmainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1,closedPARENTH0. Actualr=uA, both roots of r²+r+1 retained, original actualk unchanged. All closed current H0 AS points with r²+r+1=0 excluded; only after exclusion add r²+r+1 as an AS unit on entire current H0 AS domain. NotHnonzero/globalH0ASempty/finiteparent/ASsufficiency/fullAS4.',
    'fresh253_whole_uniform_monic_parent_n_six_all_closed_base_fibres_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh_five_original_parent_scalar_literal_QQ_n_cubed_unit_all_full_original_k_and_r_products':unit,
    'all_closed_H_zero_actual_r_squared_plus_r_plus_one_original_AS_empty':True,
    'r_squared_plus_r_plus_one_AS_unit_on_entire_current_original_closed_H_zero_AS_domain':True,
    'mathematical_bridge':'Fresh253 verifies five original necessary parent scalars P_i, including positive parent rows and all chosen 3minors with ASunit first kernel coordinate, without any rank genericity. Literal five QQ polynomial weights W_i satisfy the WHOLE identity sum W_i P_i=n³+(k²+2k-1)Q_f+(r²+r+1)Q_g over QQ[n,s,r,ell,k]. All raw k² products and full original r degrees are checked before reduction; exact Q_f,Q_g stored. On the closed actual r²+r+1 locus, all P_i vanish at every original AS point, hence n³=0, contradicting the original n nonzero gate. Both actualr roots and every originalk conjugate are retained in this one identity. The known ASunit n, no unknown parent/conjugate norm, supplies the contradiction. The result excludes a precise previously unclassified closed parent subset and adds the new global H0 ASunit r²+r+1. It does not conclude finite or empty remaining H0 parent support.',
    'resource_controls':'Eachmeaningfulstage120s/whole600s/2GiB/1mproducts/actualvariables100/40000bit/100ktermsINCLUDING ALLphase/reference/sourceweights/input/output/2Mconstantcells unchanged. Originalphysicaleveryactualmonomial2ds+dr+dell<=100 anddr+dell<=100 enforced. Discovery used a 1056-square QQ subsystem1116192cells9.299s, 2992bit; full original native positive witness11.629s,7products,max(n,s,r,ell,k)=12,28,20,0,2,35964raw product refs+5097inputs+wholeoutput/corrections all below100k. Discovery-only direct QQ Groebner120.113s timeout retained as failure. Fixed replay noGF/CRT/RR/CAS/solver, no symbolic aliases or cap splitting.',
    'remaining':'New known H0 unit r²+r+1 may simplify genuine actual-J trace finite-parent witnesses (a+1, a=r+1/r). Still no finiteparent proof, fullH0ASempty/recognition/existence/ASsufficiency/isomorphisms/generalqplus/otherintrinsicratios/otherforms/fullAS4. Retain355previousrequiredcommands and documented five old broad resource failures; this individual proof replay does not claim356 currentfullPASS.',
    'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GENERAL_QPLUS_ENTIRE_CLOSED_H_ZERO_ACTUAL_R_CYCLOTOMIC_THREE_AS_EMPTY_GLOBAL_UNIT',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'global H0 actual r cyclotomic-three AS-unit fixed certificate mismatch'
