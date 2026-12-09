#!/usr/bin/env python3
"""Exact original tau-gcd and S21 classification of small grid fibers only."""
import json,signal,time
from flint import fmpz_poly,fmpz_mpoly,fmpq_poly,fmpq,fmpq_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_weight_self_regular import small_fibre
from first_I_pencil_boundary_field import Field


def run():
    start=time.monotonic();work=ROOT/'work/first_I_ordinary_critical_small_fibre_probe';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();result={'status':'SMALL_FIBER_WIP','records':[]}
    def expired(a,b):raise TimeoutError('120-second small fibre scan')
    signal.signal(signal.SIGALRM,expired);signal.alarm(120)
    try:
        data=json.loads((ROOT/'work/first_I_ordinary_critical_grid_elimination/report.json').read_text());S21=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
        for cell in data['records']:
            H,R=[fmpz_mpoly(s,PC)for s in cell['equations']]
            for field in cell['factors']:
                g=fmpz_poly(field['field_polynomial'])
                if g.degree()>2 or g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]:continue
                q=small_fibre(H,R,g);record={'pair':cell['pair'],'tau_fibre':q};result['records'].append(record)
                if q['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE':continue
                cp=q['monic_common_tau_polynomial'];assert len(cp)==2 and cp[1]==['1'];F=Field({'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':[0],'tau_denominator':[1]});F.A=-fmpq_poly([fmpq(c)for c in cp[0]]);bad=[]
                for text in S21:
                    P=fmpq_mpoly(text,F.qc);D=max((e[1]for e in P.to_dict()),default=0);v=F.homogeneous(text,D);assert len(v)==1
                    if not v[0]:bad.append(text)
                record.update(tau_numerator=F.encode(F.A),zero_S21_atoms=bad,status='EXACT_OUTSIDE_S21'if bad else'ACTUAL_SMALL_S21_FIBRE_UNRESOLVED')
                print('SMALL_ORDINARY_CRITICAL_FIBRE',cell['pair'],'g',g,'tau',F.A,'status',record['status'],'zeros',bad,flush=True)
        result['status']='EXACT_SMALL_TAU_FIBERS_CLASSIFIED_NO_AS_CLAIM';return result
    except BaseException as ex:result.update(status='BOUNDED_SMALL_FIBER_STOP',error=str(ex));raise
    finally:signal.alarm(0);result['seconds']=time.monotonic()-start;(work/'report.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
