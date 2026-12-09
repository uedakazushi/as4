#!/usr/bin/env python3
"""Fresh all-source proof of the nonreduced tau3 coefficient algebra.

Complete graded selected frames and all omitted commutations are replayed.
Finite multiplication is proved by spanning,commutativity,cyclicity and
every original Q/Pf,then exact localization at P. No native CAS.
"""
import argparse,hashlib,itertools,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau3_source_rebuild import rebuild
from first_I_simple_tau3_closed_source import generate
from first_I_simple_tau2_small_graded_replay import Quotient
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau3_full_discovery.json.gz'
CERT='certificates/first_I_simple_tau3_finite_candidates.json.gz'


def verify_graded(ctx,Q,Pf,saved):
    n=9;model=Quotient(ctx,Q,Pf,saved,False);reports=[]
    for item in saved['stages']:
        signal.alarm(120);d=item['degree'];B=model.B[d];base=model.basis[d]
        if d<=4:
            labels=[tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),d)];S=Q if d==2 else([q*ctx.gen(i)for q in Q for i in range(n)]if d==3 else[q*ctx.gen(i)*ctx.gen(j)for q in Q for i in range(n)for j in range(i,n)]+Pf);D=[q.to_dict()for q in S];M=fmpq_mat([[q.get(m,0)for m in labels]for q in D]);count=len(S)
        else:
            labels=[tuple(m[j]+int(i==j)for j in range(n))for m in model.basis[d-1]for i in range(n)];width=len(labels);assert width<=500
            def allrows():
                for m in model.basis[d-2]:
                    products=[model.nf(d-1,tuple(m[j]+int(i==j)for j in range(n)))for i in range(n)]
                    for a,b in itertools.combinations(range(n),2):
                        row=[fmpq(0)]*width
                        for h in range(len(model.basis[d-1])):row[h*n+b]+=products[a][h];row[h*n+a]-=products[b][h]
                        yield row
            count=len(model.basis[d-2])*36;assert count==item['all_original_candidate_relations'];chosen=item['positive_frame_original_indices'];assert len(chosen)==len(set(chosen))<=1665;wanted=set(chosen);M=fmpq_mat([row for i,row in enumerate(allrows())if i in wanted])
            checked=0;stream=iter(allrows())
            while True:
                batch=list(itertools.islice(stream,256))
                if not batch:break
                C=fmpq_mat(batch);assert C*B==fmpq_mat(len(batch),B.ncols());checked+=len(batch)
            assert checked==count
        assert M.nrows()==item['source_rows']and M.ncols()==item['coefficient_columns']and M.nrows()*M.ncols()<=1000000
        assert M*B==fmpq_mat(M.nrows(),len(base))and M.rank()==item['rank']==M.ncols()-len(base)and B.rank()==len(base)
        for j,m in enumerate(base):
            hits=[i for i,q in enumerate(labels)if q==m];assert hits and all(tuple(B[i,k]for k in range(len(base)))==tuple(fmpq(int(j==k))for k in range(len(base)))for i in hits)
        if d>=5:assert all(model.nf(d,m)==tuple(B[i,k]for k in range(len(base)))for i,m in enumerate(labels))
        reports.append({'degree':d,'dimension':len(base),'rank':item['rank'],'retained_source_rows':M.nrows(),'all_original_relations_checked':count,'all_full_projection_products_and_QQ_ranks_exact':True})
    return model,reports


def finite(ctx,Q,Pf,P,model,expected):
    d=24;products=[]
    for i in range(9):
        columns=[model.nf(5,tuple(int(a)+int(i==j)for j,a in enumerate(m)))for m in model.basis[4]];products.append(fmpq_mat([[v[j]for v in columns]for j in range(d)]))
    assert products[8].rank()==24;X=[products[8].solve(A)for A in products];identity=fmpq_mat(d,d)
    for j in range(d):identity[j,j]=1
    assert X[8]==identity and all(A*B==B*A for A,B in itertools.combinations(X,2));e=fmpq_mat([[c]for c in model.nf(4,(0,)*8+(4,))]);cache={}
    def vector(m):
        if m not in cache:
            v=fmpq_mat(e)
            for A,k in zip(X,m):
                for _ in range(int(k)):v=A*v
            cache[m]=v
        return cache[m]
    for j,m in enumerate(model.basis[4]):assert vector(m)==fmpq_mat([[int(i==j)]for i in range(d)])
    def evaluate(poly):
        out=fmpq_mat(d,1)
        for m,c in poly.to_dict().items():out+=vector(m)*c
        return out
    assert all(evaluate(q)==fmpq_mat(d,1)for q in Q+Pf)
    T=fmpq_mat(d,d)
    for j,m in enumerate(model.basis[4]):
        v=evaluate(P*ctx.from_dict({m:1}))
        for i in range(d):T[i,j]=v[i,0]
    assert T.rank()==(T*T).rank()==12;E,rank=T.rref();keys=[next(j for j in range(d)if E[i,j])for i in range(rank)];B=fmpq_mat([[T[i,j]for j in keys]for i in range(d)]);ER,_=B.transpose().rref();rows=[next(j for j in range(d)if ER[i,j])for i in range(rank)];A=fmpq_mat([[B[i,j]for j in range(rank)]for i in rows]);Y=[]
    for M in X:
        target=M*B;C=A.solve(fmpq_mat([[target[i,j]for j in range(rank)]for i in rows]));assert B*C==target;Y.append(C)
    target=T*B;TP=A.solve(fmpq_mat([[target[i,j]for j in range(rank)]for i in rows]));assert TP.rank()==12;theta=64*TP.inv();chi=theta.charpoly();assert list(map(str,chi.coeffs()))==expected['theta_charpoly_coefficients'];cyclic=A.solve(fmpq_mat([[(T*e)[i,0]]for i in rows]));powers=[];v=fmpq_mat(cyclic)
    for j in range(rank):powers.append([v[i,0]for i in range(rank)]);v=theta*v
    K=fmpq_mat([[powers[j][i]for j in range(rank)]for i in range(rank)]);assert K.rank()==12;maps=[]
    for M in Y:
        c=K.solve(M*cyclic);maps.append(fmpq_poly([c[j,0]for j in range(rank)]))
    assert[list(map(str,p.coeffs()))+['0']*(12-len(p.coeffs()))for p in maps]==expected['original_nine_coordinate_polynomial_coefficients_in_theta'];assert maps[8]==fmpq_poly([1])
    zero=fmpq_poly([])
    def evalpoly(poly):
        out=zero
        for m,c in poly.to_dict().items():
            term=fmpq_poly([c])
            for q,e in zip(maps,m):
                if e:term=(term*q**int(e))%chi
            out=(out+term)%chi
        return out
    assert all(not evalpoly(q)for q in Q+Pf)and(evalpoly(P)*fmpq_poly([0,1])-64)%chi==0
    assert(evalpoly(P)*fmpq_poly([1,1])-64)%chi
    factors=chi.factor()[1];assert sorted((p.degree(),e)for p,e in factors)==[(2,2),(8,1)]and chi.gcd(chi.derivative()).degree()==2
    return chi,maps


def compute():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(DISC);work=ROOT/'work/first_I_simple_tau3_finite_verify';work.mkdir(exist_ok=True);rebuild(work);ctx,Q,Pf,P,meta=generate(work);record=saved['graded'];assert list(map(str,Q))==record['original_Q']and list(map(str,Pf))==record['original_Pf']and str(P)==record['P'];model,reports=verify_graded(ctx,Q,Pf,record);chi,maps=finite(ctx,Q,Pf,P,model,saved['finite'])
    source=Q+Pf[:15];order=[8,0,1,2,3,4,5,6,7];units=[]
    for item in saved['boundary_units']:
        chart=item['chart'];pivot=item['pivot'];assert 1<=chart<=8 and pivot==order[chart];free=order[chart+1:];small=fmpq_mpoly_ctx.get(tuple(item['names']));zero=small.constant(0);one=small.constant(1);images=[zero]*9;images[pivot]=one
        for j,z in zip(free,small.gens()[:-1]):images[j]=z
        I=[q.compose(*images)for q in source];I=[q for q in I if q]+[small.gens()[-1]*P.compose(*images)-one];assert list(map(str,I))==item['inputs'];weights=[fmpq_mpoly(q,small)for q in item['weights']];assert len(weights)==len(I)and sum(len(w)for w in weights)<=100000;assert sum((w*q for w,q in zip(weights,I)),zero)==one
        bad=weights[:];bad[-1]+=one;assert sum((w*q for w,q in zip(bad,I)),zero)!=one;units.append(chart)
    assert units==list(range(1,9))
    pins=[DISC,'code/first_I_simple_tau3_source_rebuild.py','code/first_I_simple_tau3_closed_source.py','code/first_I_simple_tau2_small_graded_replay.py','certificates/first_I_simple_tau3_three_linears.json.gz']
    result={'status':'EXACT_TAU3_NONREDUCED_PUNIT_COEFFICIENT_ALGEBRA_LENGTH12_TEN_POINTS',
        'all_original_Q15_and_Pf495_fresh':True,'all_complete_graded_quotients':reports,'all_eight_v11_zero_boundary_units_exact':units,
        'full_normalized_affine_dimension':24,'exact_P_localized_dimension':12,'primitive_element':'theta=64/P',
        'minimal_polynomial_coefficients':list(map(str,chi.coeffs())),'irreducible_factor_degrees_and_multiplicities':[[2,2],[8,1]],
        'geometric_reduced_candidate_points':10,'original_nine_coordinate_polynomial_coefficients_in_theta':[list(map(str,p.coeffs()))for p in maps],
        'all_original_sources_vanish_mod_full_nonreduced_polynomial':True,'actual_inverseP_and_unit_weight_changes_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['Length12 is not twelve distinct algebra points;there are ten reduced points.','Their AS regularity and all isomorphisms are verified separately.','FullAS4 remains OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'tau3 exact finite-candidate replay mismatch'
