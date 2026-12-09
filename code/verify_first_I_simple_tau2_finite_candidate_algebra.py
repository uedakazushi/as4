#!/usr/bin/env python3
"""Original-source proof of the exact eight-point Punit coefficient scheme.

No native CAS. Positive initial rows by complete graded quotients,positive
completion by all S-remainders and exact row-space inclusion,all final pairs.
"""
import argparse,hashlib,itertools,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_small_graded_replay import fresh_eight,Quotient,clear_affine
from first_I_simple_tau2_seven_affine_positive import exact_check
from first_I_simple_tau2_finite_affine_algebra import calculate
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau2_affine_small_basis_discovery.json.gz'
CERT='certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz'


def compute():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(DISC)
    work=ROOT/'work/first_I_simple_tau2_finite_candidate_verify';work.mkdir(exist_ok=True)
    ctx,Q,Pf,P,metadata=fresh_eight(work);record=saved['eight_graded_model']
    assert list(ctx.names())==record['names']and list(map(str,Q))==record['original_Q']
    assert list(map(str,Pf))==record['original_Pf']and str(P)==record['P']
    model=Quotient(ctx,Q,Pf,record,True)
    original=saved['initial_affine'];names=original['names'];ac=fmpq_mpoly_ctx.get(tuple(names));one=ac.constant(1);zero=ac.constant(0)
    images=list(ac.gens()[:-1])+[one];p=P.compose(*images)
    source=[q.compose(*images)for q in Q]+[Pf[j].compose(*images)for j in list(range(37))+[55,56]]
    source=[q for q in source if q]+[ac.gen(7)*p-one]
    assert list(map(str,source))==original['inputs']and str(p)==original['P']
    proofs=[]
    for i,(text,item)in enumerate(zip(original['basis'],saved['cleared_basis_memberships'])):
        assert i==item['basis']and 'NOT_PROVED'not in item
        H,d,B,K=clear_affine(fmpq_mpoly(text,ac),P,ctx);power=item['extra_P_power'];degree=d+3*power
        assert(d,B,K,degree)==(item['cleared_degree'],item['inverse_P_degree'],item['v11_power'],item['degree'])
        assert degree<=8 and not any(model.evaluate(H*P**power,degree))
        proofs.append({'basis':i,'total_P_denominator_power':B+power,'v11_denominator_power':K,'original_ideal_degree':degree})
    assert len(proofs)==len(original['basis'])==34
    H,d,B,K=clear_affine(fmpq_mpoly(original['basis'][0],ac)+one,P,ctx);power=saved['cleared_basis_memberships'][0]['extra_P_power']
    assert any(model.evaluate(H*P**power,d+3*power))
    completion=saved['completion'];gc=fmpq_mpoly_ctx.get(tuple(names),ordering='degrevlex')
    G=[fmpq_mpoly(q,gc)for q in original['basis']];G=[g/g.leading_coefficient()for g in G];rounds=[]
    for item in completion['rounds']:
        signal.alarm(120);assert len(G)==item['previous_basis_count']
        checks=exact_check(names,original['inputs'],list(map(str,G)),None)
        found=checks['nonzero_S_remainders'];assert [q['pair']for q in found]==item['nonzero_pair_keys']
        assert [q['remainder']for q in found]==item['nonzero_remainders']
        residuals=[fmpq_mpoly(q['remainder'],gc)for q in found];new=[fmpq_mpoly(q,gc)for q in item['new_basis_rows']]
        mons=sorted(set(m for q in residuals+new for m in q.to_dict()));dictionaries=[q.to_dict()for q in residuals]
        rows=[[q.get(m,0)for m in mons]for q in dictionaries];newrows=[[q.to_dict().get(m,0)for m in mons]for q in new]
        rank=fmpq_mat(rows).rank();assert rank==item['exact_row_space_rank']==len(new)
        assert fmpq_mat(rows+newrows).rank()==rank and fmpq_mat(newrows).rank()==rank
        # A changed row with constant1 is not in the residual row space.
        bad=newrows[0][:];constant=(0,)*len(names)
        if constant in mons:
            bad[mons.index(constant)]+=1;assert fmpq_mat(rows+[bad]).rank()>rank
        G.extend(new);rounds.append({'all_S_pairs':checks['all_S_pairs'],'nonzero_remainders':len(found),'exact_new_row_space_rank':rank,'all_positive_inclusions_exact':True})
    assert list(map(str,G))==completion['complete_basis']and len(G)==37
    checks=exact_check(names,original['inputs'],list(map(str,G)),None)
    assert checks['complete_GB']and checks['all_original_inputs_reduce_zero']and checks['all_S_pairs']==666
    finite=calculate(names,list(map(str,G)));assert finite['dimension']==8
    matrices=[fmpq_mat([[fmpq(c)for c in row]for row in A])for A in finite['multiplication_matrices']]
    theta=64*matrices[-1];chi=theta.charpoly();assert chi.degree()==8 and chi.gcd(chi.derivative()).degree()==0
    content,factors=chi.factor();assert sorted((g.degree(),e)for g,e in factors)==[(2,1),(6,1)]
    f2=fmpq_poly([2,2,1]);f6=fmpq_poly([54569318257,27869994632,3055631712,-47767296,124934144,-2310144,32768])
    assert chi==f2*f6/32768 and len(f6.factor()[1])==1
    e=fmpq_mat(8,1);e[0,0]=1;powers=[];v=fmpq_mat(e)
    for j in range(8):powers.append([v[i,0]for i in range(8)]);v=theta*v
    K=fmpq_mat([[powers[j][i]for j in range(8)]for i in range(8)]);assert K.rank()==8
    maps=[]
    for A in matrices:
        weights=K.solve(A*e);maps.append(fmpq_poly([weights[j,0]for j in range(8)]))
    assert maps[-1]==fmpq_poly([0,fmpq(1,64)])
    X=fmpq_poly([0,1]);Z=fmpq_poly([])
    def evaluate(poly,mp=maps):
        out=Z
        for m,c in poly.to_dict().items():
            term=fmpq_poly([c])
            for q,k in zip(mp,m):
                if k:term=(term*(q**int(k)))%chi
            out=(out+term)%chi
        return out
    # Both inclusions of the final finite presentation are checked from the
    # actual original all495 Pfaffians,not merely the selected39.
    allsource=[q.compose(*images)for q in Q+Pf]+[ac.gen(7)*p-one]
    assert all(not evaluate(q)for q in allsource)
    assert all(not evaluate(fmpq_mpoly(q,ac))for q in list(map(str,G)))
    wrong=maps[:];wrong[-1]+=1;assert evaluate(ac.gen(7)*p-one,wrong)
    pins=[DISC,'code/first_I_simple_tau2_small_graded_replay.py','code/first_I_simple_tau2_finite_affine_algebra.py','code/first_I_simple_tau2_seven_affine_positive.py','certificates/first_I_simple_tau2_graded_P2_linear.json.gz','certificates/first_I_simple_tau2_complete_Pf_module.json.gz','certificates/first_I_simple_tau2_v11_nonzero.json.gz']
    result={'status':'EXACT_EIGHT_REDUCED_CLOSED_PUNIT_COEFFICIENT_CANDIDATES_AT_SIMPLE_TAU2',
        'scope':'x=y=1,t^2=2,rank6/Punit,L0=L2=D=E=0,v11=1,both scalar signs',
        'original_full_source_regenerated':True,'graded_quotients':model.reports,
        'initial_basis_positive_clearing_proofs':proofs,'positive_completion_rounds':rounds,
        'final_basis_count':37,'all_final_S_pairs_exact_zero':666,'all_original_input_reductions_zero':True,
        'coefficient_algebra_dimension':8,'primitive_element':'theta=64 invP',
        'theta_squarefree_minimal_polynomial':str(chi),'irreducible_factors':[str(f2),str(f6)],
        'primitive_Krylov_rank':8,'coordinate_names':names,'all_coordinate_polynomial_maps':list(map(str,maps)),
        'all_original15Q_495Pf_and_inverseP_vanish_mod_minpoly':True,
        'exact_geometric_candidate_points':8,'actual_initial_basis_row_change_rejected':True,'actual_completion_row_change_rejected':True,'actual_coordinate_map_change_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['Eight points are exact necessary coefficient candidates;their AS regularity is not yet proved.','No L1 necessity was assumed.','Other simple-root coefficients and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'finite candidate algebra replay mismatch'
