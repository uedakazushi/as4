#!/usr/bin/env python3
"""C2/G7/G18 self cells via regular positive LEFT columns,not singular monicG4.
Whole600,native120 and all existing polynomial dimension/bit gates retained.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context
from first_I_E_positive_specific_frame_field import replay_field
from first_I_positive_left_regular_frame_gate import gate
from first_I_three_roots_unit_frames import inputs
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_remaining_critical_regular_self_cells.json.gz'


def compute():
    started=time.monotonic();scratch=ROOT/'work/first_I_remaining_critical_regular_self_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second regular-positive-left self cells')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-started))))
    alarm();progress={'status':'REGULAR_LEFT_SELF_CELLS_WIP','records':[]}
    try:
        C=Context(scratch);_,pencil_gates,_=inputs(scratch);extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text())
        # Explicit mathematical localization:the normalized first37 and the
        # actual positive-left coefficients are separately checked by gate.
        # No rawG4 leading coefficient or its monic denominator is inverted.
        C.units=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]+pencil_gates
        atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=atlas['finite_residual_factored_polynomial'];refs={r['polynomial']:r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']}
        C.units+=fs[14:27]+[refs[q]for q in fs[14:27]]
        # Fresh original quadratic forward identities:only monic degree2
        # coefficients are used,so the identities specialize at every gate.
        from first_I_double_cubic_generic_exclusion import Division
        engine=Division(C.candidate)
        for i,text in enumerate(C.model['quadrics']):assert not engine.reduce(engine.parse(text),'actual_forwardQ'+str(i))
        gs=[]
        for ix,degree in [(4,6),(5,14),(6,244)]:
            elim=build(ix,ix);alarm();H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];major=[fmpz_poly(q['field_polynomial'])for q in elim['factors']if q['degree']>1];assert len(major)==1 and major[0].degree()==degree;g=major[0]
            assert all(fmpz_poly(q['field_polynomial'])in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]for q in elim['factors']if q['degree']==1)
            field=replay_field(H,R,g,scratch/f'cell{ix}',C,started+600,gate);assert field['status']=='ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS',field
            gs.append(g);progress['records'].append({'critical_index':ix,'elimination':elim,'actual_field':field});(scratch/'progress.json').write_text(json.dumps(progress,indent=2)+'\n');print('REGULAR_LEFT_SELF_ALL_CLOSED',ix,'degree',degree,'seconds',time.monotonic()-started,flush=True)
        for i,g in enumerate(gs):
            for h in gs[:i]:assert g.gcd(h).degree()==0
            for h in [fmpz_poly([-1,4,3]),fmpz_poly([-3,-4,1])]:assert g.gcd(h).degree()==0
        fresh=C.finish();pins=['code/first_I_positive_left_regular_frame_gate.py','code/first_I_E_positive_specific_frame_field.py','code/first_I_E_regular_field.py','code/first_I_E_pair_intersection.py','code/first_I_sylvester_cofactors.cpp','research/proofs/FIRST_I_REGULAR_QUARTIC_FRAME.tex','certificates/first_I_C4_all_critical_cross_all_closed.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz']
        result={'status':'ALL264_REMAINING_CRITICAL_C2_G7_G18_SELF_PAIRS_NON_AS_BY_POSITIVE_LEFT_FRAME','records':progress['records'],'explicit_source_and_pencil_units':C.units,'fresh_all15_original_quadratic_forward_identities':True,'fresh_original_source_and_coordinates_G6':fresh,'distinct_new_pairs':264,'all_in_remaining14_support_with_W_rhoW_units':True,'disjoint_from_revision68_four_points':True,'remaining_upper_bound':7376,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'proof_logic':['The actual normalized first37 coefficients and the positive-left literal coefficients are regular;the four singular monic quartic normalizations are never evaluated.','The429 triangular columns and four actual positive-left residuals have a nonzero433 minor. The accepted generic specificPf residual belongs to this frame,so polynomial minors transport that one membership to the closed irreducible field.','Original15/117 minors and fresh quadratic forward identities identify the first37 positive spans using the accepted cubic standard representations. The originalPf D is a unit,so A0 is necessary.','The explicitly retained pencil infinity,collision,H4/H6 andD4 gates ensure completeness of the three known projective ratios. Local cubic9/9/16,universal upper bounds,fresh65 identities,original coordinates andG6 give NON-AS.'],
            'limits':['Only these three self cells are closed;other remaining critical cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','No all-plane Q4 upper bound or inversion of a vanishing monic quartic normalization is used.']}
        signal.alarm(0);assert time.monotonic()-started<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-started,flush=True);return result
    except BaseException as e:signal.alarm(0);progress.update(status='BOUNDED_REGULAR_LEFT_SELF_STOP',error=str(e),seconds=time.monotonic()-started);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'regular positive-left self-cell replay mismatch'
