#!/usr/bin/env python3
"""Bounded concrete kernel-row/weight-column E cells,shared fresh sources.

This discovery retains unresolved fibres explicitly. Whole600seconds,
native120seconds and the existing32/40/512-bit input gates are unchanged.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from first_I_E_C95_regular_field import replay_field_C95
from first_I_E_weight_self_regular import small_fibre
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive


def run(row):
    assert row in[14,18,23];start=time.monotonic();scratch=ROOT/f'work/first_I_E_post_cross_row{row}';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat completed/stopped post-cross discovery'
    def expired(a,b):raise TimeoutError('600-second post-cross row')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);C=Context(scratch);records=[]
    try:
        for column in[15,16,17,19,20,21,22,24,25,26]:
            assert time.monotonic()-start<600;elimination=build(row,column)
            signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
            H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];record={'pair':[row,column],'elimination':elimination,'fields':[],'small_fibres':[]};records.append(record)
            for a in elimination['factors']:
                g=fmpz_poly(a['field_polynomial'])
                if g.degree()==1:
                    assert g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])],('uncovered linear k fibre',row,column,list(map(int,g.coeffs())));continue
                if g.degree()<=2:
                    record['small_fibres'].append(small_fibre(H,R,g));continue
                print('POST_CROSS_FIELD_BEGIN',row,column,g.degree(),'seconds',time.monotonic()-start,flush=True)
                result=replay_field(H,R,g,scratch/f'column{column}_field{g.degree()}_cubic',C,start+600)
                if result['status']=='UNRESOLVED_FINITE_WITNESS_SEARCH'and any(q.get('cubic',{}).get('root')==1 for q in result['failures']):
                    alternative=replay_field_C95(H,R,g,scratch/f'column{column}_field{g.degree()}_Pf',C,start+600)
                    if alternative['status']=='ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS':result=alternative
                record['fields'].append(result);(scratch/'progress.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
                print('POST_CROSS_FIELD',row,column,g.degree(),result['status'],'seconds',time.monotonic()-start,flush=True)
        fresh=C.finish();signal.alarm(0);assert time.monotonic()-start<600
        pins=['code/first_I_E_pair_intersection.py','code/first_I_E_regular_field.py','code/first_I_E_C95_regular_field.py','code/first_I_E_weight_self_regular.py','code/first_I_E_post_cross_batch.py']
        report={'status':'BOUNDED_POST_CROSS_ROW_DISCOVERY','row':row,'records':records,'fresh':fresh,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/f'research_inputs/first_I_E_post_cross_row{row}_discovery.json.gz',report);return report
    except BaseException as e:
        (scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_POST_CROSS_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('row',type=int);a=ap.parse_args();run(a.row)
