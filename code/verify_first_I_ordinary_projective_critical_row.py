#!/usr/bin/env python3
"""One ordinary critical row,14 cells plus actual reflection,whole600s.
All native/original-equation gates and previously required validators remain.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly,fmpq_poly,fmpq,fmpq_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_positive_specific_frame_field import replay_field
from first_I_projective_positive_left_field_context import context,gate
from first_I_E_weight_self_regular import small_fibre
from first_I_pencil_boundary_field import Field
from first_I_positive_left_small_field import replay as replay_small
from fixed_certificate_archive import write_new_archive


def small_s21(q,atoms):
    cp=q['monic_common_tau_polynomial'];assert len(cp)==2 and cp[1]==['1'],'new non-linear small tau fiber'
    F=Field({'field_polynomial':q['field_polynomial'],'tau_numerator':[0],'tau_denominator':[1]});F.A=-fmpq_poly([fmpq(c)for c in cp[0]]);zero=[]
    for text in atoms:
        P=fmpq_mpoly(text,F.qc);D=max((e[1]for e in P.to_dict()),default=0);values=F.homogeneous(text,D);assert len(values)==1
        if not values[0]:zero.append(text)
    return F,zero


def compute(row):
    assert row in range(7,11);start=time.monotonic();scratch=ROOT/f'work/first_I_ordinary_projective_critical_row{row}_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second ordinary critical row')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    alarm();progress={'status':'ORDINARY_CRITICAL_ROW_WIP','row':row,'records':[]}
    try:
        C=context(scratch);special='certificates/first_I_E_minus2_collision.json.gz';accepted=[]
        for j in range(14):
            elim=build(row,j);alarm();H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];rec={'pair':[row,j],'elimination':elim,'fields':[],'small_fibres':[]};progress['records'].append(rec)
            for f in elim['factors']:
                g=fmpz_poly(f['field_polynomial'])
                if g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]:continue
                if g.degree()<=2:
                    q=small_fibre(H,R,g);rec['small_fibres'].append(q)
                    if q['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE':continue
                    F,zero=small_s21(q,C.S21)
                    if zero:q.update(status='EXACT_FIBRE_OUTSIDE_S21',zero_S21_atoms=zero);continue
                    if g==fmpz_poly([1,0,1])and F.A==fmpq_poly([-2]):
                        proof=archive(special);assert proof['status']=='BOTH_K2_PLUS1_TAU_MINUS2_COEFFICIENT_PAIRS_ALL_PROJECTIVE_KERNELS_NON_AS'and proof['field_polynomial']==[1,0,1]and proof['tau']==-2;q.update(status='ACCEPTED_K2P1_TAU_MINUS2_ALL_CLOSED_EXCLUSION',accepted_certificate=special,accepted_sha256=hashlib.sha256((ROOT/special).read_bytes()).hexdigest());accepted.append(special);continue
                field=replay_small(H,R,q,C,start+600,gate)if g.degree()<=2 else replay_field(H,R,g,scratch/f'cell{j}_field{g.degree()}',C,start+600,gate);rec['fields'].append(field)
                assert field['status']=='ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS',field
            (scratch/'progress.json').write_text(json.dumps(progress,indent=2)+'\n');print('ORDINARY_CRITICAL_ROW_CELL_ALL_CLOSED',row,j,'seconds',time.monotonic()-start,flush=True)
        fresh=C.finish();pins=['code/first_I_projective_positive_left_field_context.py','code/first_I_projective_ratio_completeness.py','code/first_I_positive_left_small_field.py','code/first_I_positive_left_field_context.py','code/first_I_positive_left_regular_frame_gate.py','code/first_I_E_positive_specific_frame_field.py','code/first_I_E_regular_field.py','code/first_I_E_pair_intersection.py','code/first_I_sylvester_cofactors.cpp','code/first_I_E_weight_self_regular.py','certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_C4_all_critical_cross_all_closed.json.gz']+sorted(set(accepted))
        result={'status':'ALL14_ORDINARY_CRITICAL_ROW_CELLS_AND_ACTUAL_REFLECTION_NON_AS','row':row,'critical_columns':list(range(14)),'records':progress['records'],'all_original_tau_fibres_covered':True,'fresh_original_source_and_coordinates_G6':fresh,'explicit_actual_source_and_complete_pencil_units':C.units,'accepted_small_field_certificates':sorted(set(accepted)),'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This row and its actual reflection only;remaining critical rows,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','The positive-left specific433 frame does not prove an all-plane sharpQ4 upper bound.']}
        signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],row,'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as ex:signal.alarm(0);progress.update(status='BOUNDED_ORDINARY_CRITICAL_ROW_STOP',error=str(ex),seconds=time.monotonic()-start);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('row',type=int,choices=range(7,11));ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute(a.row);cert=ROOT/f'certificates/first_I_ordinary_projective_critical_row{a.row}.json.gz'
    if a.generate:write_new_archive(cert,r)
    else:assert r==archive(str(cert.relative_to(ROOT))),'ordinary critical row fixed replay mismatch'
