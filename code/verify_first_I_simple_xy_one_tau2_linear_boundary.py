#!/usr/bin/env python3
"""Fresh original1365-row positive identities and degree4 obstruction at tau2.

No native/CAS solve during replay. Rebuild all1665 original columns and all
three PL targets,then multiply every saved original rational weight/functional.
"""
import argparse,hashlib,itertools,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from fixed_certificate_archive import write_new_archive

DISC='research_inputs/first_I_simple_xy_one_tau2_linear_discovery.json.gz'
CERT='certificates/first_I_simple_xy_one_tau2_linear_boundary.json.gz'


def compute():
    start=time.monotonic();candidate=archive(DISC);work=ROOT/'work/first_I_simple_xy_one_tau2_linear_verify';work.mkdir(exist_ok=True)
    sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==candidate['fresh_source_sha256']
    S=[{r:int(p(2))for r,p in q.items()if p(2)}for q in sources]
    T=[{r:int(p(2))for r,p in q.items()if p(2)}for q in targets]
    weights={}
    for line in candidate['original_weights_tsv'].splitlines():
        k,a,b=line.split();k=int(k);assert 0<=k<1665 and k not in weights
        weights[k]=[fmpq(a),fmpq(b)]
    assert len(weights)==1120
    positive=[]
    for i,target in enumerate([T[0],T[2]]):
        total=[fmpq(0)for r in range(1365)]
        for j,pair in weights.items():
            if pair[i]:
                for r,c in S[j].items():total[r]+=pair[i]*c
        assert all(total[r]==target.get(r,0)for r in range(1365))
        j=next(j for j,pair in weights.items()if pair[i]and S[j]);bad=total[:]
        for r,c in S[j].items():bad[r]+=c
        assert any(bad[r]!=target.get(r,0)for r in range(1365))
        positive.append({'original_L_index':[0,2][i],'all1365_original_coefficients_exact':True,
                         'actual_one_weight_plus_one_rejected':True,'nonzero_weights':sum(bool(q[i])for q in weights.values())})
    mons=[tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)}
    lam={}
    for line in candidate['original_lambda_tsv'].splitlines():
        key,value=line.split();key=int(key);m=tuple((key>>(4*i))&15 for i in range(12));assert sum(m)==4
        j=where[m];assert j not in lam;lam[j]=fmpq(value)
    def dot(col,vector):return sum((vector.get(r,fmpq(0))*c for r,c in col.items()),fmpq(0))
    assert all(not dot(q,lam)for q in S),'all1665 original source columns must be annihilated'
    values=[dot(q,lam)for q in T];assert not values[0]and values[1]and not values[2]
    normalized={r:c/values[1]for r,c in lam.items()};assert dot(T[1],normalized)==1
    assert all(not dot(q,normalized)for q in S)
    row=next(r for r in normalized if any(q.get(r,0)for q in S));wrong=normalized.copy();wrong[row]+=1
    assert any(dot(q,wrong)for q in S),'actual changed original functional must fail'
    pins=[DISC,'code/first_I_simple_xy_one_source.py',
          'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json',
          'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json',
          'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_FIFTEEN_NECESSARY_QUADRICS.tex']
    result={'status':'ORIGINAL_TAU2_L0_L2_NECESSARY_AND_PL1_OUTSIDE_ORIGINAL_DEGREE4_SOURCE_SPAN',
        'coefficient_scope':{'x':1,'y':1,'tau':2,'both_t_square_roots':True,'both_scalar_Nakayama_signs':True},
        'original_source_count':1665,'original_row_count':1365,
        'fresh_all1668_source_target_column_normalizers_restored':True,
        'fresh_source_sha256':spec['fresh_source_sha256'],'positive_identities':positive,
        'all1665_original_sources_annihilated_exact':True,
        'normalized_left_functional':{str(r):str(c)for r,c in sorted(normalized.items())},
        'normalized_PL1_value':'1','actual_changed_functional_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['L0=L2=0 follows for original rank6/Punit candidates;L1 is not yet proved necessary or unnecessary.',
                  'PL1 is outside the original degree4 source span;higher-degree saturation is not decided.',
                  'No actual AS counterexample,exhaustion,AS sufficiency or complete AS4 classification is inferred.']}
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'original tau2 linear boundary replay mismatch'
