#!/usr/bin/env python3
"""Bounded exact determinant/factor discovery for the selected positive frame."""
import itertools,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from exact_parameter_fraction import RF
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF


def run():
    started=time.monotonic();work=ROOT/'work/first_I_new_positive_frame_determinant';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    def expired(a,b):raise TimeoutError('120-second exact new frame determinant discovery')
    signal.signal(signal.SIGALRM,expired);signal.alarm(120)
    result={'status':'DETERMINANT_DISCOVERY_WIP'}
    try:
        inv=archive('research_inputs/first_I_A0_scalar_factors.json');base.initialize(inv['factors'],screen=True)
        lit=archive('research/experiments/checkpoint_6064/6063_four_quartic_membership_state.json.gz');selected=archive('certificates/first_I_C4_selected_positive_quartic_pair.json.gz');rows=[]
        for rec in lit['completed_relations'][:3]:rows.append([VF.from_old(RF.decode([c['n'],c['d']]if isinstance(c,dict)else c))for c in rec['quartic_coefficients']])
        rows.append([VF(fmpq_mpoly(c['core'],base.PC),c['valuations'])for c in selected['four_RREF_coefficients']]);det=VF()
        for perm in itertools.permutations(range(4)):
            inversions=sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4));v=VF(-1 if inversions%2 else 1)
            for i,j in enumerate(perm):v=v*rows[i][j]
            det=det+v;assert len(det.num)<=16384,'determinant core16384'
        assert det
        content,factors=det.num.factor();product=base.PC.constant(content)
        ff=[]
        for p,e in factors:product*=p**e;ff.append({'factor':str(p),'multiplicity':e,'bidegree':list(map(int,p.degrees()))})
        assert product==det.num
        result.update(status='EXACT_NEW_FRAME_DETERMINANT_FACTORIZED_DISCOVERY',signed_valuations=list(det.valuations),core=str(det.num),core_content=str(content),core_factors=ff)
        print(result['status'],'core_degrees',det.num.degrees(),'factors',[(a['bidegree'],a['multiplicity'])for a in ff],'seconds',time.monotonic()-started,flush=True);return result
    except BaseException as e:result.update(status='BOUNDED_NEW_FRAME_DETERMINANT_STOP',error=str(e));raise
    finally:signal.alarm(0);result['seconds']=time.monotonic()-started;(work/'report.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
