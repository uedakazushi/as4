#!/usr/bin/env python3
"""New small critical cell:direct positive PA0 membership on Q2/reciprocalL8.

No global sharp quartic rank is assumed. Whole600s,native30s/degree4,
100000terms;the native proposal must multiply on every actual coefficient.
"""
import hashlib,json,signal,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_degree4_rank_syzygies import sources,MONS
from first_I_pencil_boundary_field import Field
from first_I_L2_small_closed_pencils import NumberFieldPolys
from first_I_number_field_positive_membership import native_membership
from fixed_certificate_archive import write_new_archive


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_critical_Q2_reflected_L8_A0';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat completed/stopped critical membership stage'
    def expired(a,b):raise TimeoutError('600-second critical Q2/L8 membership stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    try:
        spec,data=sources(scratch/'raw');raw=scratch/'raw/work';model=json.loads((raw/'5889_double_surface_conditional_model.json').read_text());rows=json.loads((raw/'5900_conditional_parameter_module.json').read_text())['targets']
        F=Field({'field_polynomial':[-1,4,3],'tau_numerator':[4,12],'tau_denominator':[1]});P=NumberFieldPolys(F,9);names=tuple('w'+str(i)for i in range(9));images=[{tuple(int(h==i)for h in range(9)):F.one}for i in range(9)]
        Q=[P.text(s,names,images)for s in model['quadrics']];cache={}
        def coefficient(ts):
            assert F.B==F.one
            if ts not in cache:cache[ts]=sum((c*F.mul(F.power(F.k,a),F.power(F.A,b))for a,b,c in ts),F.zero)%F.G
            return cache[ts]
        Phi=[]
        for source in data[675:708]:
            q={}
            for at,ts in source.items():
                c=coefficient(ts)
                if c:q[MONS[4][at]]=c
            Phi.append(q)
        PP=P.text(model['P'],names,images);L={}
        for i,text in enumerate(rows[0]['linear_coefficients']):
            scalar=P.text(text,(),[]);assert all(m==P.zero for m in scalar)
            L=P.add(L,P.scale(images[i],scalar.get(P.zero,F.zero)))
        target=P.mul(PP,L);I=Q+Phi;assert len(I)==48 and all(sum(m)==4 for m in target)
        print('CRITICAL_Q2_L8_ACTUAL48_SOURCES_READY','target_terms',len(target),'seconds',time.monotonic()-start,flush=True)
        lift=native_membership(I,target,P,scratch/'native_degree4',names)
        pins=['code/first_I_number_field_positive_membership.py','code/first_I_critical_Q2_reflected_L8_A0.py','code/first_I_L2_small_closed_pencils.py']
        report={'status':'BOUNDED_CRITICAL_Q2_REFLECTED_L8_A0_DISCOVERY','field_record':F.record,'fresh_original_source_sha256':spec['fresh_source_sha256'],
          'source_count':48,'source_labels':['original_Q'+str(i)for i in range(15)]+['original_quartic_source'+str(i)for i in range(675,708)],'target':'original_P times original_cleared_A0_linear_form',
          'lift':lift,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
        signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_critical_Q2_reflected_L8_A0_discovery.json.gz',report)
        print('CRITICAL_Q2_L8_A0',lift['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as e:
        (scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_CRITICAL_Q2_L8_A0_STOP','error':str(e),'seconds':time.monotonic()-start},indent=2)+'\n');raise


if __name__=='__main__':run()
