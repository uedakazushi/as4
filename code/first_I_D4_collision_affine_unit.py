#!/usr/bin/env python3
"""The one remaining degree2 D4 collision flag,with actual Q/P/Pf sources.

Each genuinely stronger source system gets30seconds/degree8;whole600s.
Every native input roundtrips and every unit identity multiplies exactly.
"""
import hashlib,json,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_pencil_boundary_field import Field
from first_I_L2_small_closed_pencils import NumberFieldPolys
from first_I_tau24_small_closed_pencils import native_lift


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_D4_collision_affine_unit';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat stopped/completed D4 collision unit'
    def expired(a,b):raise TimeoutError('600-second D4 collision affine unit')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    record=archive('research_inputs/first_I_D4_closed_control_discovery.json.gz')['records'][1];F=Field(dict(record,tau_numerator=[1,2,-6,2,1],tau_denominator=[0,1,0,1]));case=next(q for q in archive('research_inputs/first_I_D4_critical_affine_flags.json.gz')['records']if q['field_index']==1);rr=case['roots'][0]['affine_flag_proof'];assert rr['status']=='UNRESOLVED_POSITIVE_AFFINE_FLAG_STALL'and rr['final_free_variables']==2
    P=NumberFieldPolys(F,3)
    images=[{tuple(m)+(0,):fmpq_poly(list(map(fmpq,c)))%F.G for m,c in q}for q in rr['final_affine_images']]
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');spec=prepare(scratch/'raw');model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text());names=('m0','m1')+tuple('s'+str(i)for i in range(6))
    Q=[P.text(s,names,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names,images);I=[q for q in Q if q]+[P.add(P.mul(PP,{(0,0,1):F.one}),P.scalar(-F.one))]
    result=native_lift(I,P,scratch/'actual_Q_P_unit',('z0','z1','zz'));chosen=[]
    if result['status']!='EXACT_AFFINE_UNIT_IDENTITY':
        old8=[P.text(s,names,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(i)for i in range(8)),old8)for s in eight['images']];chosen=list(range(15))
        for i in chosen:
            q=P.text(model['border_Phi'][i],tuple('w'+str(i)for i in range(9)),old9)
            if q:I.append(q)
        result=native_lift(I,P,scratch/'actual_Q_P_unit_all15Pf',('z0','z1','zz'))
    pins=['research_inputs/first_I_D4_critical_affine_flags.json.gz','research_inputs/first_I_D4_closed_control_discovery.json.gz','code/first_I_D4_collision_affine_unit.py']
    report={'status':'BOUNDED_D4_COLLISION_AFFINE_UNIT_DISCOVERY','field_index':1,'root_index':0,'field_polynomial':record['field_polynomial'],'affine_images':[P.encode(q)for q in images],'original_border_Pf_indices':chosen,'lift':result,'fresh_original_source_sha256':spec['fresh_source_sha256'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],result['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
