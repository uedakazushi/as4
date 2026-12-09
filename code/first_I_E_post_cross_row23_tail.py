#!/usr/bin/env python3
"""Continue only the three untouched cells after the S21 k=2 guard.

The first seven completed records are retained verbatim. The new linear
fibre rule checks divisibility by actual tau-independent S21 unit atoms.
No old native determinant is repeated by this discovery continuation.
"""
import hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,Point
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from first_I_E_C95_regular_field import replay_field_C95
from first_I_E_weight_self_regular import small_fibre
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive


def run():
    start=time.monotonic();old_path=ROOT/'work/first_I_E_post_cross_row23/report.json';old=json.loads(old_path.read_text())
    assert old['status']=='BOUNDED_POST_CROSS_STOP'and '[-2, 1]'in old['error']and len(old['records'])==8
    assert old['records'][-1]['pair']==[23,24]and not old['records'][-1]['fields']
    scratch=ROOT/'work/first_I_E_post_cross_row23_tail';scratch.mkdir(exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped row23 continuation'
    def expired(a,b):raise TimeoutError('600-second row23 tail')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);C=Context(scratch);records=old['records'][:7]
    for record in records:
        assert len(record['fields'])==1 and record['fields'][0]['status']=='ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS'
        w=record['fields'][0]['witness'];C.points.append(Point(w['k'],w['tau'],w['prime']))
    def linear_gate(g):
        for text in C.S21:
            p=fmpz_mpoly(text,PC)
            if p.degrees()[1]>0:continue
            a=fmpz_poly([int(p.to_dict().get((i,0),0))for i in range(int(p.degrees()[0])+1)])
            if a.gcd(g).degree()>0:return text
        return None
    try:
        for column in[24,25,26]:
            elimination=build(23,column);signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
            H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];record={'pair':[23,column],'elimination':elimination,'fields':[],'small_fibres':[],'S21_linear_fibres':[]};records.append(record)
            for a in elimination['factors']:
                g=fmpz_poly(a['field_polynomial'])
                if g.degree()==1:
                    gate=linear_gate(g);assert gate,('uncovered linear fibre',column,list(map(int,g.coeffs())))
                    record['S21_linear_fibres'].append({'polynomial':list(map(int,g.coeffs())),'actual_S21_unit':gate});continue
                if g.degree()<=2:record['small_fibres'].append(small_fibre(H,R,g));continue
                q=replay_field(H,R,g,scratch/f'column{column}_field{g.degree()}_cubic',C,start+600)
                if q['status']=='UNRESOLVED_FINITE_WITNESS_SEARCH'and any(r.get('cubic',{}).get('root')==1 for r in q['failures']):
                    alternative=replay_field_C95(H,R,g,scratch/f'column{column}_field{g.degree()}_Pf',C,start+600)
                    if alternative['status']=='ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS':q=alternative
                record['fields'].append(q);print('ROW23_NEW_TAIL_FIELD',column,g.degree(),q['status'],'seconds',time.monotonic()-start,flush=True)
            (scratch/'progress.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
        fresh=C.finish();signal.alarm(0);assert time.monotonic()-start<600
        pins=['code/first_I_E_pair_intersection.py','code/first_I_E_regular_field.py','code/first_I_E_C95_regular_field.py','code/first_I_E_weight_self_regular.py','code/first_I_E_post_cross_row23_tail.py']
        report={'status':'BOUNDED_POST_CROSS_ROW_DISCOVERY','row':23,'records':records,'fresh':fresh,
          'continuation_reason':'Original conservative linear guard stopped before native at k2. Actual S21 atom k-2 excludes that entire fibre. Only columns24/25/26 were newly computed.',
          'preserved_stopped_WIP_sha256':hashlib.sha256(old_path.read_bytes()).hexdigest(),'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_E_post_cross_row23_completed_discovery.json.gz',report);return report
    except BaseException as e:
        (scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_ROW23_TAIL_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise


if __name__=='__main__':run()
