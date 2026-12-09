#!/usr/bin/env python3
"""Fresh original715-coefficient positive P*D identity;no CAS during replay."""
import argparse,hashlib,itertools,time
from flint import fmpq_mpoly_ctx,fmpq,fmpq_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_two_linear_source import generate
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau2_linear_saturation_discovery.json.gz'
CERT='certificates/first_I_simple_tau2_extra_linear.json.gz'


def compute():
    start=time.monotonic();saved=archive(DISC);record=saved['stages'][0];assert record['variables']==10 and len(record['positive_linears'])==1
    work=ROOT/'work/first_I_simple_tau2_extra_linear_verify';work.mkdir(exist_ok=True);cols,metadata=generate(work);assert metadata['input_sha256']==saved['base_source_metadata']['input_sha256']
    ctx=fmpq_mpoly_ctx.get(tuple('u'+str(i)for i in range(10)));U=ctx.gens();mons=[tuple(w.count(i)for i in range(10))for w in itertools.combinations_with_replacement(range(10),4)]
    T=ctx.from_dict({mons[r]:c for r,c in cols[1320].items()});J=U[0]-4*U[1]+U[2]+6*U[4]-2*U[8]+2*U[9];P,rem=divmod(T,J);assert not rem and str(P)==record['P']
    # This is the same canonical factor compared with the actual selected
    # original Pfaffian in the independently registered v11 verifier.
    assert str(P)==archive('research_inputs/first_I_simple_tau2_projective_unit_discovery.json.gz')['P_polynomial']
    D=2*U[0]-5*U[1]+6*U[3]+12*U[4]+10*U[5]-16*U[6]-10*U[7]+4*U[8]+6*U[9]
    proposal=record['positive_linears'][0];linear=sum((fmpq(c)*u for c,u in zip(proposal['linear_vector'],U)),ctx.constant(0));assert 6*linear==D
    keys=record['selected_source_keys'];weights=[6*fmpq(c)for c in proposal['selected_source_weights']];assert len(keys)==len(set(keys))==len(weights)==636 and all(0<=j<1320 for j in keys)
    total=[fmpq(0)for r in range(715)]
    for key,w in zip(keys,weights):
        if w:
            for r,c in cols[key].items():total[r]+=w*c
    expected=(P*D).to_dict();assert all(total[r]==expected.get(m,0)for r,m in enumerate(mons))
    changed=total[:];at=next(i for i,w in enumerate(weights)if w and cols[keys[i]])
    for r,c in cols[keys[at]].items():changed[r]+=c
    assert any(changed[r]!=expected.get(m,0)for r,m in enumerate(mons))
    pins=[DISC,'research_inputs/first_I_simple_tau2_projective_unit_discovery.json.gz',
          'code/first_I_simple_tau2_two_linear_source.py','code/first_I_simple_xy_one_source.py',
          'certificates/first_I_simple_xy_one_tau2_linear_boundary.json.gz',
          'certificates/first_I_simple_tau2_v11_nonzero.json.gz']
    result={'status':'ORIGINAL_SIMPLE_TAU2_ADDITIONAL_LINEAR_D_NECESSARY_BY_POSITIVE_PD_IDENTITY',
        'coefficient_scope':'x=y=1,t^2=2,originalrank6/Punit,provedL0=L2=0,both scalar Nakayama signs',
        'original_ten_free_coordinates':[0,1,2,3,4,5,6,8,9,11],
        'necessary_D':str(D),'original_all715_coefficients_exact':True,
        'nonzero_positive_source_weights':sum(bool(w)for w in weights),
        'actual_changed_source_weight_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['D is an additional required linear,not the unproved originalL1.','The remaining nine-dimensional homogeneous kernel and v11=1 candidate chart require classification.','AS sufficiency and fullAS4 remain OPEN.']}
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'additional original tau2 linear replay mismatch'
