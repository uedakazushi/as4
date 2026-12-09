#!/usr/bin/env python3
"""Original-source regeneration of allnine projective boundary unit identities.

Proves v11!=0 at x=y=1,t²2 without any L1 assumption. No CAS during replay.
"""
import argparse,hashlib,itertools,json,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_two_linear_source import generate
from fixed_certificate_archive import write_new_archive

DISC='research_inputs/first_I_simple_tau2_projective_unit_discovery.json.gz'
CERT='certificates/first_I_simple_tau2_v11_nonzero.json.gz'


def compute():
    start=time.monotonic();saved=archive(DISC);work=ROOT/'work/first_I_simple_tau2_v11_nonzero_verify';work.mkdir(exist_ok=True)
    cols,metadata=generate(work);ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(10)));U=ctx.gens();zero=ctx.constant(0)
    mons=[tuple(w.count(i)for i in range(10))for w in itertools.combinations_with_replacement(range(10),4)]
    def polynomial(key,quad=False):
        terms={}
        for r,c in cols[key].items():
            m=list(mons[r])
            if quad:m[0]-=2;assert min(m)>=0
            terms[tuple(m)]=c
        return ctx.from_dict(terms)
    pfs=saved['original_input_source_keys'][15:];assert len(pfs)==39 and all(825<=j<1320 for j in pfs)and len(set(pfs))==39
    I=[polynomial(55*j,True)for j in range(15)]+[polynomial(j)for j in pfs]
    target=polynomial(1320);B=U[0]-4*U[1]+U[2]+6*U[4]-2*U[8]+2*U[9];P,rem=divmod(target,B);assert not rem and str(P)==saved['P_polynomial']
    # Compare the actual ORIGINAL selected Pfaffian,not just a target factor.
    spec=json.loads((work/'source_spec.json').read_text());old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));base=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)))
    data=[(e[:12],e[-1]+sum(spec['top_weights'][j]*e[j]for j in range(12)),c)for e,c in fmpq_mpoly(spec['original_P'],old).to_dict().items()]
    lo=min(p for m,p,c in data);assert len({p%2 for m,p,c in data})==1
    terms={}
    for m,p,c in data:terms[m]=terms.get(m,0)+c*2**((p-lo)//2)
    Pbase=base.from_dict(terms);images=[fmpq_mpoly(q,ctx)for q in metadata['original_images']];actual=Pbase.compose(*images);assert actual
    ratio=P.to_dict()[P.monoms()[0]]/actual.to_dict()[P.monoms()[0]];assert ratio and P==ratio*actual
    order=saved['chart_order'];assert order==[9,4,0,1,2,3,5,6,7,8]and set(order)==set(range(10))
    records=[]
    for chart,oldrecord in enumerate(saved['charts'][1:],1):
        pivot=order[chart];free=order[chart+1:];small=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in free)+('invP',));gens=small.gens();invP=gens[-1];z=small.constant(0);one=small.constant(1);im=[z]*10
        for j,q in zip(free,gens[:-1]):im[j]=q
        im[pivot]=one;source=[q.compose(*im)for q in I];source=[q for q in source if q]+[invP*P.compose(*im)-one]
        assert oldrecord['chart']==chart and oldrecord['unit_coordinate']==pivot and oldrecord['earlier_zero_coordinates']==order[:chart]and oldrecord['free_coordinates']==free
        assert source==[fmpq_mpoly(q,small)for q in oldrecord['inputs']],'fresh original chart source mismatch'
        weights=[fmpq_mpoly(q,small)for q in oldrecord['weights']];assert len(weights)==len(source)
        total=sum((q*w for q,w in zip(source,weights)),z);assert total==one
        wrong=weights[:];wrong[-1]+=one;assert sum((q*w for q,w in zip(source,wrong)),z)!=one
        records.append({'chart':chart,'earlier_zero_coordinates':order[:chart],'unit_coordinate':pivot,'free_coordinates':free,'source_count':len(source),'full_polynomial_product_one':True,'actual_changed_weight_rejected':True,'weight_terms':sum(len(w)for w in weights)})
    pins=[DISC,'code/first_I_simple_tau2_two_linear_source.py','code/first_I_simple_xy_one_source.py',
          'certificates/first_I_simple_xy_one_tau2_linear_boundary.json.gz',
          'research/proofs/FIRST_I_SIMPLE_XY_ONE_TAU2_LINEAR_BOUNDARY.tex']
    result={'status':'ORIGINAL_SIMPLE_TAU2_ALL_PUNIT_RANK6_CANDIDATES_HAVE_V11_NONZERO',
        'coefficient_scope':'x=y=1,t^2=2,both t square roots andboth scalar Nakayama signs',
        'no_original_L1_assumed':True,'all_original_source_regeneration_exact':True,
        'actual_original_selected_P_comparison':{'t_power_removed':int(lo),'nonzero_rational_ratio':str(ratio)},
        'nine_disjoint_projective_boundary_charts':records,
        'chart_order':order,'all_v11_zero_candidates_excluded':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['The v11=1 chart remains to be classified;no AS existence or all-candidate exclusion follows.','L1 necessity and AS sufficiency are not asserted.','FullAS4 remains OPEN.']}
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'original v11 boundary coverage replay mismatch'
