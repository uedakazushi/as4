#!/usr/bin/env python3
"""Add actual original Pf sources at the two unresolved merged ratios.

This changes the necessary system;no failed Q/P-only lift is repeated.
30seconds per new system,600seconds whole,unchangeddegree8/term100000.
"""
import hashlib,json,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_pencil_boundary_field import Field
from first_I_tau24_small_closed_pencils import Polys,native_lift


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_tau24_collision_original_Pf_lifts';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat stopped/completed collision lift'
    def expired(a,b):raise TimeoutError('600-second collision original-Pf lifts')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    frozen=archive('research_inputs/first_I_tau24_small_closed_positive_discovery.json.gz');closed=archive('certificates/first_I_tau24_closed_A0_and_regular_fields.json.gz');spec=prepare(scratch/'raw')
    model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text());geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    names8=('m0','m1')+tuple('s'+str(i)for i in range(6));records=[]
    for case in frozen['records']:
        for ri,rr in enumerate(case['roots']):
            if rr['status']!='NO_UNIT_CERTIFICATE_WITHIN_DEGREE8':continue
            r=next(r for r in closed['remaining_fields']if r['field_index']==case['field_index']);F=Field(dict(r,tau_numerator=[24],tau_denominator=[1]));P=Polys(F,rr['variables'])
            def decode(q):return {tuple(m):fmpq_poly(list(map(fmpq,c)))%F.G for m,c in q}
            images=list(map(decode,rr['affine_images']));Q=[P.text(s,names8,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names8,images);zz={tuple(int(j==P.n-1)for j in range(P.n)):F.one};I=[q for q in Q if q]+[P.add(P.mul(PP,zz),P.scalar(-F.one))]
            old8=[P.text(s,names8,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(i)for i in range(8)),old8)for s in eight['images']];PF=[P.text(s,tuple('w'+str(i)for i in range(9)),old9)for s in model['border_Phi']]
            result=None
            for chosen in [[0],list(range(15))]:
                current=I+[PF[j]for j in chosen if PF[j]];label='Pf0'if len(chosen)==1 else'all15Pf'
                print('TAU24_COLLISION_NEW_PF_SYSTEM',r['field_index'],ri,label,'sources',len(current),flush=True)
                lift=native_lift(current,P,scratch/f"field{r['field_index']}_root{ri}_{label}",tuple('z'+str(i)for i in range(P.n)))
                result={'field_index':r['field_index'],'root_index':ri,'original_border_Pf_indices':chosen,'lift':lift,'affine_original_nine_images':[P.encode(q)for q in old9]}
                if lift['status']=='EXACT_AFFINE_UNIT_IDENTITY':break
            records.append(result);(scratch/'report.json').write_text(json.dumps({'status':'COLLISION_ORIGINAL_PF_DISCOVERY_PROGRESS','records':records},indent=2)+'\n')
            print('TAU24_COLLISION_ORIGINAL_PF_RESULT',r['field_index'],lift['status'],'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'BOUNDED_TAU24_COLLISION_ORIGINAL_PF_DISCOVERY','records':records,'fresh_original_source_sha256':spec['fresh_source_sha256'],'seconds':time.monotonic()-start}
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
