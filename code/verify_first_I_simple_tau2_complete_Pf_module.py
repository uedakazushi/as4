#!/usr/bin/env python3
"""Exact full degree4 module:39 original Pf replace all495 on the two-L plane.

Fresh constant715x1320 QQ matrix andselected715x864 matrix,not finite-field
rank inference. This gives equality of the homogeneous generator ideals.
"""
import argparse,hashlib,itertools,time
from flint import fmpq_mat,fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_two_linear_source import generate
from fixed_certificate_archive import write_new_archive

DISC='research_inputs/first_I_simple_tau2_projective_unit_discovery.json.gz'
WIP='research_inputs/first_I_simple_tau2_two_linear_methods_WIP.json.gz'
CERT='certificates/first_I_simple_tau2_complete_Pf_module.json.gz'


def compute():
    start=time.monotonic();work=ROOT/'work/first_I_simple_tau2_complete_Pf_verify';work.mkdir(exist_ok=True);cols,metadata=generate(work)
    saved=archive(DISC);pfs=saved['original_input_source_keys'][15:];assert len(pfs)==39 and len(set(pfs))==39 and all(825<=j<1320 for j in pfs)
    matrix=fmpq_mat([[cols[j].get(r,0)for j in range(1320)]for r in range(715)]);fullrank=matrix.rank();assert fullrank==636
    selected=list(range(825))+pfs;small=fmpq_mat([[cols[j].get(r,0)for j in selected]for r in range(715)]);assert small.rank()==636
    # Existing proposed functional is independently checked from all fresh
    # sources. It also detects one actual changed omitted-Pf coefficient.
    old=archive(WIP)['left_functional'];mons=[tuple(w.count(i)for i in range(10))for w in itertools.combinations_with_replacement(range(10),4)];where={m:j for j,m in enumerate(mons)}
    lam={where[tuple((int(key)>>(4*i))&15 for i in range(10))]:fmpq(value)for key,value in old.items()}
    def dot(q):return sum((lam.get(r,fmpq(0))*c for r,c in q.items()),fmpq(0))
    assert all(not dot(q)for q in cols[:1320]);row=next(r for r,c in lam.items()if c);key=next(j for j in range(825,1320)if j not in pfs)
    changed=cols[key].copy();changed[row]=changed.get(row,0)+1;assert dot(changed)
    pins=[DISC,WIP,'code/first_I_simple_tau2_two_linear_source.py','code/first_I_simple_xy_one_source.py']
    result={'status':'EXACT_SIMPLE_TAU2_TWO_LINEAR_PLANE_FULL_PF_IDEAL_GENERATED_BY_ORIGINAL39',
        'coefficient_scope':'x=y=1,t^2=2,on originalL0=L2=0;no L1 or Punit imposed for this homogeneous ideal equality',
        'homogeneous_variables':10,'all_original_monomial_rows':715,'all_source_columns':1320,'full_exact_QQ_rank':fullrank,
        'selected_Q_multiple_columns':825,'selected_Pf_columns':39,'selected_exact_QQ_rank':636,
        'selected_original_Pf_indices':[j-825 for j in pfs],
        'exact_ideal_equality':'(original15Q,all495originalPf)=(original15Q,selected39originalPf)',
        'actual_changed_omitted_Pf_coefficient_detected':True,
        'complete_original_source_sha256':metadata['input_sha256'],
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['The equality is on the proved two-linear plane at this fixed closed coefficient;it does not impose L1 or decide AS regularity.','No minimality of the39 additional generators is claimed.','The v11=1 candidate chart and fullAS4 remain open.']}
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'complete original Pf module replay mismatch'
