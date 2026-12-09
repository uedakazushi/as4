#!/usr/bin/env python3
"""Bounded discovery of all ten old quartic-weight self-reflection cells.

Small resultant factors are evaluated in their original tau fibres.
Unresolved fibres or rank witnesses remain explicit; no success is inferred.
"""
import hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from first_I_pencil_boundary_field import Field
from first_I_tau24_small_closed_pencils import trim,divrem,gcd
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive


def small_fibre(H,R,g):
    assert g.degree()<=2
    F=Field({'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':[0],'tau_denominator':[1]})
    def poly(P):
        a=[F.zero for j in range(int(P.degrees()[1])+1)]
        for(i,j),c in P.to_dict().items():a[int(j)]=(a[int(j)]+int(c)*F.power(F.k,int(i)))%F.G
        return trim(a)
    a,b=poly(H),poly(R);original=[a,b];steps=[]
    while b:
        q,r=divrem(a,b,F);product=[F.zero for j in range(max(len(a),len(q)+len(b)-1,len(r)))]
        for i,c in enumerate(q):
            for j,d in enumerate(b):product[i+j]=(product[i+j]+F.mul(c,d))%F.G
        for j,c in enumerate(r):product[j]=(product[j]+c)%F.G
        assert trim(product)==a
        steps.append({'quotient':[F.encode(c)for c in q],'remainder':[F.encode(c)for c in r]});a,b=b,r
    assert a;a=[F.mul(c,F.inv(a[-1]))for c in a]
    return {'field_polynomial':list(map(int,g.coeffs())),'degree':g.degree(),'original_tau_polynomials':[[F.encode(c)for c in p]for p in original],
      'exact_euclidean_steps':steps,'monic_common_tau_polynomial':[F.encode(c)for c in a],
      'status':'EXACT_EMPTY_FINITE_TAU_FIBRE'if len(a)==1 else'ACTUAL_TAU_FIBRE_REQUIRES_SEPARATE_EXCLUSION'}


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_E_weight_self_regular';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat completed/stopped weight-self discovery'
    def expired(a,b):raise TimeoutError('600-second weight-self stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);C=Context(scratch);records=[]
    expected={15:[26],16:[42],17:[150],19:[16],20:[20,28],21:[174],22:[482],24:[88],25:[168],26:[274]}
    try:
        for index,degrees in expected.items():
            assert time.monotonic()-start<600;elimination=build(index,index)
            signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
            H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];record={'index':index,'elimination':elimination,'regular_fields':[],'small_fibres':[]};records.append(record);actual=[]
            for a in elimination['factors']:
                g=fmpz_poly(a['field_polynomial'])
                if g.degree()==1:
                    assert g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])];continue
                if g.degree()<=2:
                    record['small_fibres'].append(small_fibre(H,R,g));continue
                actual.append(g.degree());print('WEIGHT_SELF_FIELD_BEGIN',index,g.degree(),'seconds',time.monotonic()-start,flush=True)
                result=replay_field(H,R,g,scratch/f'cell{index}_field{g.degree()}',C,start+600);record['regular_fields'].append(result)
                (scratch/'progress.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
                print('WEIGHT_SELF_FIELD',index,g.degree(),result['status'],'seconds',time.monotonic()-start,flush=True)
            assert sorted(actual)==degrees
        fresh=C.finish();signal.alarm(0);assert time.monotonic()-start<600
        pins=['code/first_I_E_pair_intersection.py','code/first_I_E_regular_field.py','code/first_I_E_weight_self_regular.py']
        report={'status':'BOUNDED_WEIGHT_SELF_REGULAR_DISCOVERY_WITH_EXPLICIT_SMALL_FIBRES','records':records,'fresh':fresh,
          'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_E_weight_self_regular_discovery.json.gz',report)
        return report
    except BaseException as e:
        (scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_WEIGHT_SELF_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise


if __name__=='__main__':run()
