#!/usr/bin/env python3
"""New actual original Q/P/Pf unit after a stopped positive affine flag.
Native30s/degree8/100000terms are retained;every product replays independently.
"""
import argparse,json,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_pencil_boundary_field import Field
from first_I_L2_small_closed_pencils import NumberFieldPolys
from first_I_tau24_small_closed_pencils import native_lift


def run(row,col):
    start=time.monotonic();src=ROOT/f'work/first_I_remaining_boundary_{row}_{col}_probe/report.json';work=ROOT/f'work/first_I_remaining_boundary_{row}_{col}_original_unit';work.mkdir(exist_ok=True);assert not(work/'report.json').exists(),'preserve completed/stopped original unit discovery'
    def expired(a,b):raise TimeoutError('600-second actual original unit stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);result={'status':'ORIGINAL_UNIT_DISCOVERY_WIP','roots':[]}
    try:
        saved=json.loads(src.read_text());geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');model=json.loads((src.parent/'raw/work/5889_double_surface_conditional_model.json').read_text())
        for fi,field in enumerate(saved['fields']):
            F=Field(field)
            def dec(c):return fmpq_poly(list(map(fmpq,c)))%F.G
            for ri,root in enumerate(field['roots']):
                proof=root['positive_affine_flags']
                if proof['status']!='UNRESOLVED_POSITIVE_AFFINE_FLAG_STALL':continue
                nf=proof['final_free_variables'];P=NumberFieldPolys(F,nf+1);images=[{tuple(m)+(0,):dec(c)for m,c in q}for q in proof['final_affine_images']];names=('m0','m1')+tuple('s'+str(j)for j in range(6));Q=[P.text(s,names,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names,images);z=tuple([0]*nf+[1]);I=[q for q in Q if q]+[P.add(P.mul(PP,{z:F.one}),P.scalar(-F.one))]
                old8=[P.text(s,names,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(j)for j in range(8)),old8)for s in eight['images']]
                for s in model['border_Phi']:
                    q=P.text(s,tuple('w'+str(j)for j in range(9)),old9)
                    if q:I.append(q)
                lift=native_lift(I,P,work/f'field{fi}_root{ri}',tuple('z'+str(j)for j in range(nf+1)));record={'field_index':fi,'root_index':ri,'field_polynomial':field['field_polynomial'],'tau_numerator':field['tau_numerator'],'tau_denominator':field['tau_denominator'],'actual_Q_P_Pf_unit_identity':lift};result['roots'].append(record)
                print('ACTUAL_COLLISION_ORIGINAL_UNIT',row,col,fi,ri,'variables',nf+1,'sources',len(I),lift['status'],'seconds',time.monotonic()-start,flush=True)
        result['status']='EXACT_ORIGINAL_UNIT_DISCOVERY'if all(r['actual_Q_P_Pf_unit_identity']['status']=='EXACT_AFFINE_UNIT_IDENTITY'for r in result['roots'])else'UNRESOLVED_ORIGINAL_UNIT_DISCOVERY';return result
    except BaseException as ex:result.update(status='BOUNDED_ORIGINAL_UNIT_STOP',error=str(ex));raise
    finally:signal.alarm(0);result['seconds']=time.monotonic()-start;(work/'report.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('row',type=int,choices=[11,12,13]);ap.add_argument('col',type=int,choices=range(14));a=ap.parse_args();run(a.row,a.col)
