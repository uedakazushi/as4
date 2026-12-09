#!/usr/bin/env python3
"""Independently replay all original graded presentations and the P^2 flag.

These are commutative coefficient quotients, never the Hilbert function of A.
The original ideal has generators only in degrees2 and4. For d>4 its degree-d
quotient is presented by R[d-2] tensor wedge2(V) -> R[d-1] tensor V.
"""
import argparse,hashlib,itertools,resource,signal,time
from functools import lru_cache
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_two_linear_source import generate
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau2_graded_quotient_discovery.json.gz'
CERT='certificates/first_I_simple_tau2_graded_P2_linear.json.gz'


def monomials(n,d):
    return [tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),d)]


def fresh_nine(work):
    columns,metadata=generate(work)
    ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(10)));U=ctx.gens();mons=monomials(10,4)
    def poly(key,quad=False):
        out={}
        for r,c in columns[key].items():
            m=list(mons[r])
            if quad:m[0]-=2;assert min(m)>=0
            out[tuple(m)]=c
        return ctx.from_dict(out)
    Q=[poly(55*j,True)for j in range(15)];Pf=[poly(825+j)for j in range(495)]
    J=U[0]-4*U[1]+U[2]+6*U[4]-2*U[8]+2*U[9]
    P,rem=divmod(poly(1320),J);assert not rem
    D=2*U[0]-5*U[1]+6*U[3]+12*U[4]+10*U[5]-16*U[6]-10*U[7]+4*U[8]+6*U[9]
    new=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(9)));Z=new.gens()
    images=[fmpq(5,2)*Z[0]-3*Z[2]-6*Z[3]-5*Z[4]+8*Z[5]+5*Z[6]-2*Z[7]-3*Z[8]]+list(Z)
    assert not D.compose(*images)
    return new,[q.compose(*images)for q in Q],[q.compose(*images)for q in Pf],P.compose(*images),metadata


def replay(ctx,Q,Pf,P,saved):
    n=len(ctx.names());basis={};projection={};indices={};reports=[];bad_projection_rejected=False
    @lru_cache(None)
    def nf(d,m):
        if d<=4:return tuple(projection[d][indices[d][m],j]for j in range(len(basis[d])))
        i=next(i for i,c in enumerate(m)if c);a=list(m);a[i]-=1
        previous=nf(d-1,tuple(a));B=projection[d]
        return tuple(sum((previous[h]*B[h*n+i,j]for h in range(len(previous))),fmpq(0))for j in range(B.ncols()))
    for d,record in zip(range(2,8),saved['stages']):
        signal.alarm(120);assert record['degree']==d
        if d<=4:
            labels=monomials(n,d);indices[d]={m:j for j,m in enumerate(labels)}
            if d==2:source=Q
            elif d==3:source=[q*ctx.gen(i)for q in Q for i in range(n)]
            else:source=[q*ctx.gen(i)*ctx.gen(j)for q in Q for i in range(n)for j in range(i,n)]+Pf
            dictionaries=[q.to_dict()for q in source]
            M=fmpq_mat([[q.get(m,0)for m in labels]for q in dictionaries])
            assert record['kind']=='original homogeneous sources'
        else:
            width=len(basis[d-1])*n;assert width<=500
            labels=[tuple(m[j]+int(j==i)for j in range(n))for m in basis[d-1]for i in range(n)]
            raw=[]
            for b in basis[d-2]:
                products=[nf(d-1,tuple(b[j]+int(j==i)for j in range(n)))for i in range(n)]
                for i,j in itertools.combinations(range(n),2):
                    row=[fmpq(0)]*width
                    for h in range(len(basis[d-1])):row[h*n+j]+=products[i][h];row[h*n+i]-=products[j][h]
                    raw.append(row)
            assert len(raw)<=2000 and len(raw)*width<=1000000
            M=fmpq_mat(raw)
            assert record['kind']=='all lower-degree commutations;no new generators'
        assert M.nrows()==record['source_rows'] and M.ncols()==record['coefficient_columns']
        B=fmpq_mat([[fmpq(c)for c in row]for row in record['projection']])
        base=[tuple(m)for m in record['basis_monomials']];dim=record['dimension']
        assert B.nrows()==len(labels) and B.ncols()==dim and len(base)==dim
        assert len(set(base))==dim and all(sum(m)==d for m in base)
        assert M*B==fmpq_mat(M.nrows(),dim)
        rank=M.rank();assert rank==record['rank']==M.ncols()-dim
        assert B.rank()==dim
        # Surjectivity and full rank make this an exact quotient, rather than
        # only a list of relations which happen to vanish under a projection.
        for j,m in enumerate(base):
            hits=[i for i,a in enumerate(labels)if a==m];assert hits
            assert all(tuple(B[i,k]for k in range(dim))==tuple(fmpq(int(k==j))for k in range(dim))for i in hits)
        projection[d]=B;basis[d]=base
        if d>=5:
            # Every border product agrees with canonical recursive reduction,
            # including repeated monomials reached by different factorizations.
            assert all(nf(d,m)==tuple(B[i,j]for j in range(dim))for i,m in enumerate(labels))
        if d==4:
            at=next(j for j in range(M.ncols())if any(M[i,j]for i in range(M.nrows())))
            bad=fmpq_mat(B);bad[at,0]+=1
            assert M*bad!=fmpq_mat(M.nrows(),dim);bad_projection_rejected=True
        reports.append({'degree':d,'dimension':dim,'rank':rank,'relations':M.nrows(),'all_relation_products_exact':True,'projection_surjective':True,'complete_quotient_by_rank_and_no_new_generators':True})
    def evaluate(poly,d):
        result=[fmpq(0)]*len(basis[d])
        for m,c in poly.to_dict().items():
            assert sum(m)==d
            for j,a in enumerate(nf(d,tuple(map(int,m)))):result[j]+=c*a
        return result
    square=P*P;psq=evaluate(square,6);targets=[evaluate(square*ctx.gen(i),7)for i in range(n)]
    assert list(map(str,psq))==saved['P_square_class_degree6'] and any(psq)
    assert [[str(c)for c in v]for v in targets]==saved['P_square_linear_targets_degree7']
    T=fmpq_mat([[targets[j][i]for j in range(n)]for i in range(len(basis[7]))]);rank=T.rank()
    assert rank==8 and len(saved['P_square_linear_colon'])==1
    flag=saved['P_square_linear_colon'][0];v=[fmpq(c)for c in flag['vector']]
    E=sum((c*ctx.gen(i)for i,c in enumerate(v)),ctx.constant(0));assert str(E)==flag['linear']
    assert T*fmpq_mat([[c]for c in v])==fmpq_mat(T.nrows(),1)
    assert not any(evaluate(square*E,7))
    wrong=E+ctx.gen(next(i for i in range(n)if any(targets[i])))
    assert any(evaluate(square*wrong,7))
    return reports,E,bad_projection_rejected


def compute():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    saved=archive(DISC);work=ROOT/'work/first_I_simple_tau2_graded_P2_verify';work.mkdir(exist_ok=True)
    ctx,Q,Pf,P,metadata=fresh_nine(work)
    assert list(ctx.names())==saved['names'] and list(map(str,Q))==saved['original_Q']
    assert list(map(str,Pf))==saved['original_Pf'] and str(P)==saved['P']
    assert metadata['input_sha256']==archive('research_inputs/first_I_simple_tau2_linear_saturation_discovery.json.gz')['base_source_metadata']['input_sha256']
    reports,E,bad=replay(ctx,Q,Pf,P,saved)
    pins=[DISC,'code/first_I_simple_tau2_two_linear_source.py','code/first_I_simple_xy_one_source.py','certificates/first_I_simple_xy_one_tau2_linear_boundary.json.gz','certificates/first_I_simple_tau2_extra_linear.json.gz','certificates/first_I_simple_tau2_v11_nonzero.json.gz']
    result={'status':'ORIGINAL_SIMPLE_TAU2_P_SQUARED_LINEAR_E_NECESSARY',
        'scope':'x=y=1,t^2=2,rank6/Punit,L0=L2=D=0,both scalar signs',
        'necessary_E_in_nine_coordinates':str(E),'graded_coefficient_quotients':reports,
        'P_squared_nonzero_degree6':True,'P_squared_times_E_zero_degree7':True,
        'all_original_Q15_Pf495_fresh':True,'actual_projection_change_rejected':bad,'actual_linear_change_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['These dimensions concern the commutative coefficient ideal,not the noncommutative algebra A.','E is not the unproved originalL1.','AS sufficiency,remaining simple-root candidates and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'graded P-squared flag replay mismatch'
