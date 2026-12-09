"""Complete originalPunit closed fiber n0,t1 by exact positive border replay.

600s/2GiB;all1365 originalQQ rows,all conditional source rows,full P-border
and actual six-dimensional cyclic model.AS and S3 orbit theorem is a pinned
allclosed input,not inferred from finite ranks or the representation alone.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_diagonal_n0_t1_exact_original_linears import run as linears
from first_I_diagonal_n0_t1_exact_border_algebra import run as border
from first_I_diagonal_n0_t1_Punit_representation import run as representation
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_n0_t1_original_AS_classification.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));L=linears();R=border();C=representation(R)
    for r in[L,R,C]:r.pop('seconds',None)
    assert[rec['width']-len(rec['pivot_columns'])for rec in R['graded_proofs']]==[30,49,42,42]and C['dimension']==6;assert L['actual_changed_original_target_coefficient_rejected'];assert C['monogenic_variable_index']==1;AS=archive('certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz');assert AS['status']=='ALL_CONSTRUCTED_nZERO_INDIVIDUAL_PUNIT_POINTS_KOSZUL_AS4_BY_ACTUAL_CUBIC_GENERATOR_SYMMETRY';assert AS['h1_J_fixed_lines_all_Pzero_positive_substitutions'];C['no_AS_sufficiency_claim']='The representation alone is not an AS proof;the embedded six constructed points exhaust its length,and all are AS by the separate allclosed n0 theorem120.'
    pins=['code/first_I_diagonal_n0_t1_exact_original_linears.py','code/first_I_diagonal_n0_t1_exact_border_algebra.py','code/first_I_diagonal_n0_t1_Punit_representation.py','code/first_I_diagonal_L0_exact_original_linears.py','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']
    out={'status':'COMPLETE_ORIGINAL_n0_t1_MAIN_PUNIT_AS4_CLASSIFICATION_SIX_POINTS_ONE_CLASS_PER_SIGN','original_positive_PL_membership':L,'exact_graded_border_and_P_module':R,'actual_six_dimensional_Punit_algebra':C,'base':{'n':0,'t':1,'T':1,'L':0},'proof':'OriginalpositivePLmemberships impose3L afterP inversion.Positive P*u_i*u_j=gamma*P*linear with6lineargenerators implies everyPunitpoint hasgamma=u8!=0,and the affinePunitquotient hasdimension<=6.The cyclic commutingactual-source6model withP invertible gives equality;its primitiveT1charpolyissquarefree.Six constructedPunitpoints are embedded and allAS bytheorem120,so alloriginalPunitcandidates are exactlythosepoints.No finitezeroupperbound is used.','source_complement_proof':'Conditionaldegree4rank is EXACTLY453 overQQ,so every471minor vanishes.The oldindexedcoverageopen fails here by exactrationalupperbound.','all_closed_results':{'original_Punit_points':6,'all_Koszul_AS4':True,'Hilbert':'(1-z)^-4','ordinary_graded_classes_per_Nakayama_sign':1,'all_Aut':'Gm','all_unipotents':'identity','identity_centralizer':'Gm','both_scalar_Nakayama_signs':True},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Only the original mainPunit closedfiber n0,t1 is exhausted;the constructed n0axis AS theorem is broader but its originalsourceexhaustion is still separate.','No full original12variable rank upper1117 is inferred from finite pivots.','Pzero recognition,fulln0originalsourcecover,L0wholecurve,otherforms and globalAS4remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS original n0,t1 sixPunitAS4,oneclass/sign,AutGm','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'n0t1 originalclassification replay mismatch'
