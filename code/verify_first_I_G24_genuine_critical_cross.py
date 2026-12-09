#!/usr/bin/env python3
"""Five G24/genuine-critical cells plus reflection,polynomial positive frame.
Whole600/native120 and all old polynomial input/output gates retained.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_positive_specific_frame_field import replay_field
from first_I_G24_projective_polynomial_field_context import context,gate
from first_I_E_weight_self_regular import small_fibre
from first_I_positive_left_small_field import replay as replay_small
from verify_first_I_ordinary_critical_row import small_s21
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_G24_genuine_critical_cross.json.gz'


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_G24_genuine_critical_cross_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second G24 genuine cross stage')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    alarm();progress={'status':'G24_GENUINE_CROSS_WIP','records':[]}
    try:
        C=context(scratch)
        for j in [0,2,11,12,13]:
            elim=build(1,j);alarm();H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];rec={'pair':[1,j],'elimination':elim,'fields':[],'small_fibres':[]};progress['records'].append(rec)
            for f in elim['factors']:
                g=fmpz_poly(f['field_polynomial'])
                if g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]:continue
                if g.degree()<=2:
                    q=small_fibre(H,R,g);rec['small_fibres'].append(q)
                    if q['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE':continue
                    F,zero=small_s21(q,C.S21)
                    if zero:q.update(status='EXACT_FIBRE_OUTSIDE_S21',zero_S21_atoms=zero);continue
                field=replay_small(H,R,q,C,start+600,gate)if g.degree()<=2 else replay_field(H,R,g,scratch/f'cell{j}_field{g.degree()}',C,start+600,gate);rec['fields'].append(field);assert field['status']=='ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS',field
            (scratch/'progress.json').write_text(json.dumps(progress,indent=2)+'\n');print('G24_GENUINE_CRITICAL_CROSS_ALL_CLOSED',j,'seconds',time.monotonic()-start,flush=True)
        fresh=C.finish();pins=['code/first_I_G24_projective_polynomial_field_context.py','code/first_I_G24_positive_polynomial_frame_gate.py','code/first_I_projective_ratio_completeness.py','code/first_I_G24_cubic_chart.py','code/first_I_E_positive_specific_frame_field.py','code/first_I_E_regular_field.py','code/first_I_positive_left_small_field.py','code/first_I_E_weight_self_regular.py','code/verify_first_I_ordinary_critical_row.py','code/first_I_E_pair_intersection.py','code/first_I_sylvester_cofactors.cpp','certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_G24_critical_self_polynomial_frame.json.gz']
        result={'status':'ALL_FIVE_G24_GENUINE_CRITICAL_CELLS_AND_REFLECTION_NON_AS','critical_columns':[0,2,11,12,13],'records':progress['records'],'fresh_exact_all3630_polynomial_cubic_chart':C.G24_polynomial_frame[-1],'fresh_original_source_and_coordinates_G6':fresh,'all_original_tau_fibres_covered':True,'explicit_actual_source_and_projective_pencil_units':C.units,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['These five cells and their actual reflections only;other genuine cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','The separately validated ordinary rows andG24 self-cell are needed before removing the G24 factor from global support.']}
        signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as ex:signal.alarm(0);progress.update(status='BOUNDED_G24_GENUINE_CROSS_STOP',error=str(ex),seconds=time.monotonic()-start);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'G24 genuine-critical cross replay mismatch'
