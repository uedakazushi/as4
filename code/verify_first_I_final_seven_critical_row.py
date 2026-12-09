#!/usr/bin/env python3
"""Fresh full original replay of one low-degree row in the final7-factor set.
Whole600s,no native invocation;all proposed unit weights multiply afresh.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpq_mpoly,nmod_poly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context
from first_I_degree4_rank_syzygies import sources
from first_I_pencil_boundary_field import Field
from first_I_positive_left_regular_frame_gate import gate
from first_I_low_degree_tau_field import record as tau_record
from first_I_closed_nf_pencil_flags import verify as verify_pencil
from fixed_certificate_archive import write_new_archive
COLS={9:[0,2,10,11,12,13],10:[0,2,11,12,13],11:[0,2,11,12,13],12:[0,2,12,13],13:[0,2,13]}


def compute(row):
    start=time.monotonic();scratch=ROOT/f'work/first_I_final_seven_row{row}_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second final-seven row replay')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    alarm();progress={'status':'FINAL_SEVEN_ROW_WIP','row':row,'records':[]}
    try:
        C=Context(scratch);extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text());units=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]+C.old['generic_structure']['cleared_relation_normalizers'];spec,data=sources(scratch/'source');x=fmpz_poly([0,1]);Z=fmpz_poly([]);pins=[]
        for col in COLS[row]:
            elim=build(row,col);alarm();from flint import fmpz_mpoly
            H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];cell={'pair':[row,col],'elimination':elim,'fields':[]};progress['records'].append(cell);kind='collision'if row<11 else'boundary';path=f'research_inputs/first_I_{kind}_cell_{row}_{col}_discovery.json.gz';proposal=None
            for factor in elim['factors']:
                g=fmpz_poly(factor['field_polynomial'])
                if g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]:continue
                assert g.degree()<=24;record=tau_record(H,R,g);F=Field(record);A=fmpz_poly(record['tau_numerator']);B=fmpz_poly(record['tau_denominator'])
                # Canonical low-degree tau-gcd,not a divided vanished lead.
                for P in[H,R]:
                    d=int(P.degrees()[1]);value=sum((int(c)*x**a*A**b*B**(d-b)for(a,b),c in P.to_dict().items()),Z);q,r=divmod(value,g);assert not r and q*g==value
                zero=[]
                for text in C.S21:
                    p=fmpq_mpoly(text,F.qc);D=max(0,int(p.degrees()[1]));v=F.homogeneous(text,D);assert len(v)==1
                    if not v[0]:zero.append(text)
                if zero:cell['fields'].append(dict(record,status='EXACT_FIELD_OUTSIDE_S21',zero_S21_atoms=zero));continue
                if proposal is None:
                    proposal=archive(path);pins.append(path)
                    for p,digest in proposal['source_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==digest
                oldfields=proposal['pencil']['fields'];fi=next(i for i,f in enumerate(oldfields)if f['field_polynomial']==record['field_polynomial']);old=oldfields[fi]
                p,k,t=old['actual_A0_witness'];pt=Point(k,t,p);op=Point(pow(k,-1,p),t,p);assert not int(g(k))%p and int(B(k))%p and(int(A(k))-t*int(B(k)))%p==0
                for u in units:pt.nonzero(u,'actual_original_source_or_pencil_normalizer')
                for u in C.S21:op.nonzero(u,'actual_reflected_S21')
                a0=gate(pt,C);C.points.append(pt)
                unit_by_root={r['root_index']:r['actual_Q_P_Pf_unit_identity']for r in proposal['original_unit']['roots']if r['field_index']==fi}
                pencil=verify_pencil(F,C,data,unit_by_root,start+600);cell['fields'].append(dict(record,status='ALL_ORIGINAL_PROJECTIVE_KERNELS_NON_AS',finite_witness=[p,k,t],positive_left_A0_gate=a0,fresh_exact_pencil=pencil))
                print('FINAL_SEVEN_FIELD_ALL_CLOSED',row,col,'degree',g.degree(),'seconds',time.monotonic()-start,flush=True)
            (scratch/'progress.json').write_text(json.dumps(progress,indent=2)+'\n')
        fresh=C.finish();base=['code/first_I_low_degree_tau_field.py','code/first_I_closed_nf_pencil_flags.py','code/first_I_positive_left_regular_frame_gate.py','code/first_I_E_regular_field.py','code/first_I_E_pair_intersection.py','code/first_I_number_field_affine_marker_flags.py','code/first_I_number_field_source_pf.py','code/first_I_L2_small_closed_pencils.py','certificates/first_I_seven_genuine_critical_support.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz'];pins=base+sorted(set(pins))
        result={'status':'ALL_FINAL_SEVEN_ROW_CELLS_AND_REFLECTION_NON_AS','row':row,'columns':COLS[row],'all_original_coefficient_fibres_covered':True,'records':progress['records'],'fresh_source_coordinates_G6':fresh,'actual_source_and_pencil_normalizer_units':units,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'verification_scope':'Fresh original fields,A0 frame,every projective kernel,positive affine flags and every original-unit coefficient. No discovery CAS is reexecuted.','limits':['This row and its actual reflection only;global chart completion needs every final row plus the two empty self-cells and the existing Q2/L8 and k2+1 collision proofs.','Other charts and fullAS4 remain open.']}
        signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],row,'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as ex:signal.alarm(0);progress.update(status='BOUNDED_FINAL_SEVEN_ROW_STOP',error=str(ex),seconds=time.monotonic()-start);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('row',type=int,choices=COLS);ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute(a.row);cert=ROOT/f'certificates/first_I_final_seven_row{a.row}.json.gz'
    if a.generate:write_new_archive(cert,r)
    else:assert r==archive(str(cert.relative_to(ROOT))),'final-seven row replay mismatch'
