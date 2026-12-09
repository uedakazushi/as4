#!/usr/bin/env python3
"""Remaining45 unordered old-weight E cells,with every fibre retained.

Whole600seconds; native120seconds and32/40/512-bit gates unchanged.
Unresolved fields remain explicit discovery data,never adopted as excluded.
"""
import hashlib,itertools,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from first_I_E_C95_regular_field import replay_field_C95
from first_I_E_weight_self_regular import small_fibre
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_E_weight_cross_batch';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat completed/stopped45-cell discovery'
    def expired(a,b):raise TimeoutError('600-second45-cell weight-cross stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);C=Context(scratch);records=[]
    def linear_gate(g):
        for text in C.S21:
            p=fmpz_mpoly(text,PC)
            if p.degrees()[1]>0:continue
            h=fmpz_poly([int(p.to_dict().get((i,0),0))for i in range(int(p.degrees()[0])+1)])
            if h.gcd(g).degree()>0:return text
        return None
    try:
        for left,right in itertools.combinations([15,16,17,19,20,21,22,24,25,26],2):
            assert time.monotonic()-start<600;elimination=build(left,right)
            signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
            H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];record={'pair':[left,right],'elimination':elimination,'fields':[],'small_fibres':[],'S21_linear_fibres':[]};records.append(record)
            for a in elimination['factors']:
                g=fmpz_poly(a['field_polynomial'])
                if g.degree()==1:
                    gate=linear_gate(g);assert gate,('uncovered linear k fibre',left,right,list(map(int,g.coeffs())))
                    record['S21_linear_fibres'].append({'polynomial':a['field_polynomial'],'actual_S21_unit':gate});continue
                if g.degree()<=2:record['small_fibres'].append(small_fibre(H,R,g));continue
                print('WEIGHT_CROSS_FIELD_BEGIN',left,right,g.degree(),'seconds',time.monotonic()-start,flush=True)
                q=replay_field(H,R,g,scratch/f'cell{left}_{right}_field{g.degree()}_cubic',C,start+600)
                if q['status']=='UNRESOLVED_FINITE_WITNESS_SEARCH'and any(r.get('cubic',{}).get('root')==1 for r in q['failures']):
                    alternative=replay_field_C95(H,R,g,scratch/f'cell{left}_{right}_field{g.degree()}_Pf',C,start+600)
                    if alternative['status']=='ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS':q=alternative
                record['fields'].append(q);(scratch/'progress.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
                print('WEIGHT_CROSS_FIELD',left,right,g.degree(),q['status'],'seconds',time.monotonic()-start,flush=True)
        fresh=C.finish();signal.alarm(0);assert time.monotonic()-start<600
        pins=['code/first_I_E_pair_intersection.py','code/first_I_E_regular_field.py','code/first_I_E_C95_regular_field.py','code/first_I_E_weight_self_regular.py','code/first_I_E_weight_cross_batch.py']
        report={'status':'BOUNDED45_WEIGHT_CROSS_CELLS_DISCOVERY','records':records,'fresh':fresh,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_E_weight_cross_discovery.json.gz',report);return report
    except BaseException as e:
        (scratch/'report.json').write_text(json.dumps({'status':'BOUNDED45_WEIGHT_CROSS_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise


if __name__=='__main__':run()
