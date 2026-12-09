#!/usr/bin/env python3
"""Distinct exact reduced-RF cofactors, followed by primitive kernel contraction.
300s whole,60s percofactor and16384 reduced coefficient complexity.
"""
import itertools,json,signal,time
from flint import fmpz_mpoly
from exact_parameter_fraction import RF,PC,ZERO,ONE
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();work=ROOT/'work/first_I_new_positive_frame_cofactor';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    def expired(a,b):raise TimeoutError('300-second reduced-cofactor protocol')
    signal.signal(signal.SIGALRM,expired);signal.alarm(300);result={'status':'REDUCED_COFACTOR_DISCOVERY_WIP','cofactors':[]}
    try:
        lit=archive('research/experiments/checkpoint_6064/6063_four_quartic_membership_state.json.gz');rows=[[RF.decode([c['n'],c['d']]if isinstance(c,dict)else c)for c in r['quartic_coefficients']]for r in lit['completed_relations'][:3]]
        def guard(v):assert v.complexity()<=16384,'reduced RF core16384';return v
        cof=[]
        for omit in range(4):
            begun=time.monotonic();cols=[j for j in range(4)if j!=omit];value=ZERO
            for perm in itertools.permutations(range(3)):
                inv=sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));term=RF((-1)**(inv+3+omit))
                for i,j in enumerate(perm):term=guard(term*rows[i][cols[j]])
                value=guard(value+term);assert time.monotonic()-begun<60,'60-second exact cofactor cap'
            cof.append(value);result['cofactors'].append(value.encode());(work/'progress.json').write_text(json.dumps(result,indent=2)+'\n');print('EXACT_REDUCED_COFACTOR',omit,'complexity',value.complexity(),'seconds',time.monotonic()-start,flush=True)
        D=PC.constant(1)
        for c in cof:D=D//D.gcd(c.den)*c.den
        ns=[c.num*(D//c.den)for c in cof];g=ns[0]
        for n in ns[1:]:g=g.gcd(n)
        assert g;primitive=[n//g for n in ns]
        result.update(status='EXACT_PRIMITIVE_KERNEL_FOR_THREE_OLD_POSITIVE_ROWS',common_numerator=str(g),common_denominator=str(D),primitive_kernel=list(map(str,primitive)))
        for row in rows:assert not sum((c*RF(n)for c,n in zip(row,primitive)),ZERO)
        print(result['status'],'primitive_degrees',[n.degrees()for n in primitive],'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as e:result.update(status='BOUNDED_REDUCED_COFACTOR_STOP',error=str(e));raise
    finally:signal.alarm(0);result['seconds']=time.monotonic()-start;(work/'report.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
