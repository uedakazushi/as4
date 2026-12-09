#!/usr/bin/env python3
"""Exact NF tau-gcd census on7 low-degree factors,not an AS exclusion.
New bounded protocol:gdegree<=24,tau-inputdegree<=4,coefficient16384bits;
whole300s/percell30s. No old native or small-fiber guard is changed.
"""
import json,signal,time
from flint import fmpz_poly,fmpz_mpoly,fmpq_mpoly,fmpq_mpoly_ctx
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_pencil_boundary_field import Field
from first_I_tau24_small_closed_pencils import trim,divrem,gcd


def run():
    start=time.monotonic();work=ROOT/'work/first_I_seven_critical_tau_census_v2';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();report={'status':'TAU_CENSUS_WIP','cells':[]};indices=[0,2,9,10,11,12,13]
    def expired(a,b):raise TimeoutError('300-second seven-factor tau census')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(300-(time.monotonic()-start))))
    alarm()
    try:
        S21=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms'];count=0
        for i in indices:
            for j in indices:
                if i>j:continue
                cellstart=time.monotonic();elim=build(i,j);alarm();H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];assert max(H.degrees()[1],R.degrees()[1])<=4;cell={'pair':[i,j],'elimination':elim,'fields':[]};report['cells'].append(cell)
                for factor in elim['factors']:
                    g=fmpz_poly(factor['field_polynomial'])
                    if g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]:continue
                    assert g.degree()<=24,'new census field24 cap';F=Field({'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':[0],'tau_denominator':[1]})
                    def poly(P):
                        dd=P.to_dict();deg=max((int(e[1])for e in dd),default=0);out=[]
                        for b in range(deg+1):
                            c=F.zero
                            for(a,t),v in dd.items():
                                if int(t)==b:c=(c+v*F.power(F.k,int(a)))%F.G
                            out.append(c)
                        return trim(out)
                    def guard(poly):
                        assert time.monotonic()-cellstart<30,'30-second census cell cap'
                        for c in poly:
                            assert c.degree()<g.degree()
                            for a in c.coeffs():assert max(abs(int(a.numerator)).bit_length(),int(a.denominator).bit_length())<=16384,'census coefficient16384bit cap'
                    a,b=poly(H),poly(R);original=[a,b];steps=[]
                    while b:
                        q,r=divrem(a,b,F);guard(q);guard(r);product=[F.zero]*max(len(a),len(q)+len(b)-1,len(r))
                        for u,c in enumerate(q):
                            for v,d in enumerate(b):product[u+v]=(product[u+v]+F.mul(c,d))%F.G
                        for u,c in enumerate(r):product[u]=(product[u]+c)%F.G
                        assert trim(product)==a;steps.append({'quotient':[F.encode(c)for c in q],'remainder':[F.encode(c)for c in r]});a,b=b,r
                    assert a;common=[F.mul(c,F.inv(a[-1]))for c in a];guard(common)
                    derivative=[u*common[u]for u in range(1,len(common))];repeated=gcd(common,derivative,F);squarefree,rem=divrem(common,repeated,F);assert not rem;current=squarefree;removed=[]
                    for text in S21:
                        unit=poly(fmpq_mpoly(text,fmpq_mpoly_ctx.get(('k','tau'))));part=gcd(current,unit,F)
                        if len(part)>1:
                            after,rem=divrem(current,part,F);assert not rem;removed.append({'S21_atom':text,'removed_tau_factor':[F.encode(c)for c in part]});current=after
                        guard(current)
                    # Direct remainders in the retained squarefree tau factor
                    # prove every retained root solves both ORIGINAL equations.
                    for P in original:assert not divrem(P,current,F)[1]
                    degree=len(current)-1;contribution=int(g.degree())*degree*(1 if i==j else 2);count+=contribution
                    cell['fields'].append({'field_polynomial':list(map(int,g.coeffs())),'degree':int(g.degree()),'exact_original_tau_euclidean_steps':steps,'monic_original_tau_gcd':[F.encode(c)for c in common],'squarefree_tau_gcd':[F.encode(c)for c in squarefree],'S21_removed_factors':removed,'remaining_S21_tau_polynomial':[F.encode(c)for c in current],'tau_degree':degree,'ordered_cell_contribution_bound':contribution})
                (work/'progress.json').write_text(json.dumps(report,indent=2)+'\n');print('SEVEN_TAU_CENSUS_CELL',i,j,'running_ordered_bound',count,'seconds',time.monotonic()-start,flush=True)
        report.update(status='EXACT_SEVEN_FACTOR_S21_TAU_FIBRE_CENSUS_UPPER_BOUND',ordered_support_upper_bound=count,known_four_non_AS_points=4,remaining_AS_upper_bound=count-4,limits=['Cell overlaps can reduce this count;no disjointness is assumed.','W*rhoW nonzero is not saturated here;the counted finite set contains the AS support.','This is a coefficient support bound,not an AS exclusion or a full classification.']);return report
    except BaseException as ex:report.update(status='BOUNDED_SEVEN_FACTOR_TAU_CENSUS_STOP',error=str(ex));raise
    finally:signal.alarm(0);report['seconds']=time.monotonic()-start;(work/'report.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':run()
