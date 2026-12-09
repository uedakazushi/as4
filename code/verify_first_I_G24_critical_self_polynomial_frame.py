#!/usr/bin/env python3
"""G24 self392 closure by the accepted polynomial cubic frame,new field.
Whole600/native120;all existing native dimension/degree/bit gates retained.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_positive_specific_frame_field import replay_field
from first_I_E_regular_field import Context
from first_I_G24_cubic_chart import construct
from first_I_G24_positive_polynomial_frame_gate import gate
from first_I_three_roots_unit_frames import inputs
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_G24_critical_self_polynomial_frame.json.gz'


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_G24_critical_self_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second G24 critical self-cell')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    alarm();progress={'status':'G24_CRITICAL_SELF_WIP'}
    try:
        elim=build(1,1);alarm();H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];gs=[fmpz_poly(q['field_polynomial'])for q in elim['factors']if q['degree']>1];assert len(gs)==1 and gs[0].degree()==392;g=gs[0]
        assert all(fmpz_poly(q['field_polynomial'])in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]for q in elim['factors']if q['degree']==1)
        C=Context(scratch);_,gates,_=inputs(scratch);extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text());C.units=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]+gates
        atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=atlas['finite_residual_factored_polynomial'];refs={r['polynomial']:r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']};C.units+=fs[14:27]+[refs[q]for q in fs[14:27]]
        C.G24_polynomial_frame=construct(scratch/'polynomial_chart');print('G24_SELF392_POLYNOMIAL_FRAME_READY','seconds',time.monotonic()-start,flush=True)
        field=replay_field(H,R,g,scratch/'field392',C,start+600,gate);assert field['status']=='ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS',field
        fresh=C.finish();pins=['code/first_I_G24_positive_polynomial_frame_gate.py','code/first_I_G24_cubic_chart.py','code/first_I_E_positive_specific_frame_field.py','code/first_I_E_regular_field.py','code/first_I_sylvester_cofactors.cpp','code/first_I_E_pair_intersection.py','certificates/first_I_G24_regular_cubic_frame.json','certificates/first_I_global_AS_coefficient_support.json.gz','research/proofs/FIRST_I_G24_REGULAR_CUBIC_FRAME.tex']
        result={'status':'ALL392_G24_CRITICAL_SELF_PAIRS_NON_AS_BY_POLYNOMIAL_CUBIC433_FRAME','elimination':elim,'actual_field':field,'fresh_exact_all3630_polynomial_cubic_chart':C.G24_polynomial_frame[-1],'fresh_original_source_and_coordinates_G6':fresh,'explicit_actual_source_and_pencil_units':C.units,'all_in_critical_support_with_W_rhoW_units':True,'distinct_pairs':392,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Only G24 self-cell392 closed;other critical cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','Uniform cubic upper117 is an accepted written dependency;all-plane Q4 upper433 remains unproved.']}
        signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as ex:signal.alarm(0);progress.update(status='BOUNDED_G24_CRITICAL_SELF_STOP',error=str(ex),seconds=time.monotonic()-start);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'G24 critical self polynomial-frame replay mismatch'
