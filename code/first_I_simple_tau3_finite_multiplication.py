#!/usr/bin/env python3
"""Exact finite coefficient algebra from complete graded quotients.

Use an invertible homogenizer between degrees4/5,commuting multiplication
matrices,all original sources and cyclicity;then localize at actualP.
24-square QQ matrices,120s/2GiB. No native GB or AS inference.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau2_small_graded_replay import Quotient
from first_I_simple_tau3_closed_source import generate


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau3_finite_multiplication';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();saved=json.loads((ROOT/'work/first_I_simple_tau3_frame_graded/report.json').read_text());ctx,Q,Pf,P,meta=generate();model=Quotient(ctx,Q,Pf,saved,False);n=9;d=24;assert len(model.basis[4])==len(model.basis[5])==d
    products=[]
    for i in range(n):
        columns=[model.nf(5,tuple(int(a)+int(i==j)for j,a in enumerate(m)))for m in model.basis[4]];products.append(fmpq_mat([[col[j]for col in columns]for j in range(d)]))
    ranks=[A.rank()for A in products];print('TAU3_HOMOGENIZER_RANKS',ranks,flush=True);assert ranks[8]==24,'v11 is not a regular homogenizer at this degree'
    X=[products[8].solve(A)for A in products];I=fmpq_mat(d,d)
    for j in range(d):I[j,j]=1
    assert X[8]==I and all(A*B==B*A for A,B in itertools.combinations(X,2));e=fmpq_mat([[c]for c in model.nf(4,(0,)*8+(4,))])
    def vector(m):
        v=fmpq_mat(e)
        for A,k in zip(X,m):
            for _ in range(int(k)):v=A*v
        return v
    for j,m in enumerate(model.basis[4]):assert vector(m)==fmpq_mat([[int(i==j)]for i in range(d)])
    cache={}
    def evaluate(poly):
        out=fmpq_mat(d,1)
        for m,c in poly.to_dict().items():
            if m not in cache:cache[m]=vector(m)
            out+=cache[m]*c
        return out
    assert all(evaluate(q)==fmpq_mat(d,1)for q in Q+Pf)
    # Matrix of P from its action on the monomial cyclic basis.
    T=fmpq_mat(d,d)
    for j,m in enumerate(model.basis[4]):
        out=evaluate(P*ctx.from_dict({m:1}))
        for i in range(d):T[i,j]=out[i,0]
    power=fmpq_mat(T);ranksP=[power.rank()]
    for k in range(1,25):
        nxt=T*power;rr=nxt.rank();ranksP.append(rr)
        if rr==ranksP[-2]:break
        power=nxt
    else:raise AssertionError('finite24-step localization rank gate')
    rank=ranksP[-1];assert rank>0;E,_=power.rref();keys=[next(j for j in range(d)if E[i,j])for i in range(rank)];B=fmpq_mat([[power[i,j]for j in keys]for i in range(d)]);ER,_=B.transpose().rref();rows=[next(j for j in range(d)if ER[i,j])for i in range(rank)];A=fmpq_mat([[B[i,j]for j in range(rank)]for i in rows]);Y=[]
    for M in X:
        target=M*B;C=A.solve(fmpq_mat([[target[i,j]for j in range(rank)]for i in rows]));assert B*C==target;Y.append(C)
    TB=A.solve(fmpq_mat([[(T*B)[i,j]for j in range(rank)]for i in rows]));assert TB.rank()==rank
    theta=64*TB.inv();chi=theta.charpoly();factors=chi.factor();cyclic=A.solve(fmpq_mat([[(power*e)[i,0]]for i in rows]));columns=[];v=fmpq_mat(cyclic)
    for j in range(rank):columns.append([v[i,0]for i in range(rank)]);v=theta*v
    K=fmpq_mat([[columns[j][i]for j in range(rank)]for i in range(rank)]);kr=K.rank();maps=[]
    if kr==rank:
        for M in Y:
            w=K.solve(M*cyclic);maps.append([str(w[j,0])for j in range(rank)])
    enc=lambda M:[[str(M[i,j])for j in range(M.ncols())]for i in range(M.nrows())]
    report={'status':'EXACT_TAU3_FINITE_COEFFICIENT_ALGEBRA_DISCOVERY','full_affine_coefficient_dimension':24,'v11_homogenizer_rank':24,'homogeneous_basis_degree4':model.basis[4],'all_variable_multiplication_matrices':list(map(enc,X)),'all_original15Q_495Pf_vanish':True,'cyclic_monomial_basis_exact':True,'P_localization_rank_sequence':ranksP,'Punit_coefficient_dimension':rank,'Punit_multiplication_matrices':list(map(enc,Y)),'primitive_element':'theta=64/P','theta_charpoly_coefficients':list(map(str,chi.coeffs())),'theta_charpoly_factorization':[[list(map(str,g.coeffs())),e]for g,e in factors[1]],'primitive_Krylov_rank':kr,'original_nine_coordinate_polynomial_coefficients_in_theta':maps,'seconds':time.monotonic()-begin,'limits':['Full graded/source replay is required before adoption.','These are coefficient candidates,not yet AS regular algebras.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Punitdim',rank,'primitive',kr,'factors',[(g.degree(),e)for g,e in factors[1]],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
