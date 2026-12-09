#!/usr/bin/env python3
"""Fixed all-closed actual r^2+1 AS exclusion and global H0 parent unit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_formal_parent_minor import compute as compute249,CERT as BASE249
from first_I_diagonal_qplus_closed_H_r_squared_plus_one_unit import INPUT,extra_original_six,closed_positive_five_rows,six_parent_minors,six_QQ_unit
CERT='certificates/first_I_diagonal_qplus_closed_H_r_squared_plus_one_five_parent_rows_six_QQ_n_minus_one_squared_unit_all_original_AS_empty_global_r_squared_plus_one_unit.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_r_squared_plus_one_unit','first_I_diagonal_qplus_closed_H_r_squared_plus_one_unit','first_I_diagonal_qplus_closed_H_r_squared_plus_one_arithmetic','verify_first_I_diagonal_qplus_closed_H_formal_parent_minor','first_I_diagonal_qplus_closed_H_formal_parent_minor_source','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']
def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute249();assert previous==archive(BASE249),'fresh249 WHOLE differs from adopted formal parent support'
    fixed=archive(INPUT);extra=extra_original_six(previous);five=closed_positive_five_rows(previous,extra,fixed);scalars=six_parent_minors(five);unit=six_QQ_unit(scalars,fixed);assert unit['all_closed_H_zero_r_squared_plus_one_original_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0)
    pins=[BASE249,INPUT]+['code/'+name+'.py'for name in HELPERS]
    out={'status':'GENERAL_QPLUS_CLOSED_H_ACTUAL_R_SQUARED_PLUS_ONE_ALL_ORIGINAL_AS_EMPTY_FIVE_POSITIVE_PARENT_ROWS_SIX_LITERAL_QQ_N_MINUS_ONE_SQUARED_UNIT_GLOBAL_PARENT_R_SQUARED_PLUS_ONE_AS_UNIT_COMPLETE',
    'scope':'OriginalFirstIdiagonalmainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1,closedPARENTH0. Originalr=uA, both roots of r²+1=0 retained. Whole closed r²+1 ASempty, hence r²+1 ASunit on ALL current H0 original AS domain. NotoutsideH0/notwholeH0ASempty/notASsufficiency/fullAS4.',
    'fresh249_whole_formal_proper_parent_support_rank_two_unique_phase_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh_extra_original6_actual_J_positive_even_odd_source':extra,
    'fresh_original_closed_parent_five_rows_all18_positive_phase_backmaps':five,
    'fresh_six_native_ordinary_parent_minors_all_closed_AS_necessities':scalars,
    'fresh_six_literal_QQ_full_k2_r2_n_minus_one_squared_parent_unit_identity':unit,
    'all_closed_H_zero_actual_r_squared_plus_one_original_AS_empty':True,
    'r_squared_plus_one_AS_unit_on_entire_closed_H_zero_original_AS_domain':True,
    'mathematical_bridge':'Adopted249 gives three necessary parent rows acting on physical vector (U1 B,U2 B²,U6 TB) whose first component is ASunit. Fresh original6 even/odd rows plus existing selected originals give two MORE positive rows, all18 phase coefficients checked after early true closed r²+1 parent substitution rho=r,y=-1,m=n-1,x=r(s-1)/(s+1). Row/column changes use only known parent ASunits. The primitive five-by-three matrix therefore has the same common kernel vector after known unit column rescalings, with unit first component. Standard adjugate lemma forces ALL selected ordinary3minors zero at EVERY original AS point, including rank<=1 locus. Each minor is a verified known parent ASunit times its primitive Fi. Literal six weights give sum wi Fi=(n-1)^2 modulo the ACTUAL original f and g=r²+1. Since n-1 is an original ASunit this is impossible. No inverse of any unknown minor or unknown k/r-dependent parent polynomial; no coefficientwise necessity in k or n.',
    'resource_controls':'Each meaningful stage120s/whole600s/2GiB/1m native products/actualvariables100/40000bit/100kterms INCLUDING ALL phase/reference rows AND source/weights/targets/2M constant coefficientcells. Original n/s/r/ell/k physical each actual monomial2ds+dr+dell<=100 and dr+dell<=100 unchanged. Original k always satisfies same f, actual r is original uA closed root, not storage aliases. All six FULL k²/r² scalar products and exact minpoly corrections checked. Numeric Q(k,r) inverses only for n/s-independent constants with verified nonzero rational norm across all four embeddings. Unknown k/r-dependent ASunit conjugate norms never assumed units. Fixed no solver/GF/CRT/RR/CAS. Discovery 804QQ constant coefficient Dixon system647220cells solved1.646s/2985bit, selected-system solution ONLY a candidate; separate native whole polynomial identity PASS. Earlier120s QQ ideals and40000bit parent-n Euclidean failures retained NOTPASS; final smaller six-scalar unit witness passes ORIGINAL controls without cap changes.',
    'remaining':'AllH0 original AS exclusion/recognition, proper closed formal parent determinant locus outside r²+1=0, generalqplus, otherintrinsicratios, fullcoverage, ASexistence/sufficiency/recognition/isomorphisms/otherforms/fullAS4 OPEN. Retain351 prior requiredvalidationcommands andaddthisone; oldfive documented broadresourcefailures remain, not352currentfullPASS.',
    'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GENERAL_QPLUS_CLOSED_H_R_SQUARED_PLUS_ONE_ALL_ORIGINAL_AS_EMPTY_SIX_QQ_UNIT_GLOBAL_PARENT_R_SQUARED_PLUS_ONE_UNIT',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'closed actual r squared plus one exclusion fixed certificate mismatch'
