"""Finite positive minor atlas at the explicit n0 source exception factors.

600s whole,120s/factor,2GiB,at most64 primes and2proper places/factor.
No char0 NF/Dixon extension of large degree is instantiated:only scalar
factor polynomials and prime-field source matrices,with nonzero minors.
Failed finite ranks give NO charzero upper bound or NONAS conclusion.
"""
import json,resource,signal,time,itertools
import sympy as sp
from flint import fmpq,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_original_finite_source import source
from first_I_diagonal_original_boundary_ranks import conditional_source
from first_I_diagonal_L0_exact_original_linears import pivots
INPUT='research_inputs/first_I_diagonal_n_zero_source_exception_factor_input.json.gz'


def positive_minor(M,expected,p):
    cols=pivots(M)
    if len(cols)!=expected:return {'status':'FINITE_RANK_NOT_EXPECTED_NO_CHARZERO_UPPER_BOUND','rank':len(cols),'expected':expected}
    rows=pivots(nmod_mat([[M[i,j]for i in range(M.nrows())]for j in cols],p));assert len(rows)==expected;det=int(nmod_mat([[M[i,j]for j in cols]for i in rows],p).det());assert det;return {'status':'POSITIVE_ACTUAL_FINITE_MINOR','shape':[M.nrows(),M.ncols()],'monomial_row_indices':rows,'source_column_indices':cols,'determinant':det,'rank':expected}


def point(p,t):
    raw,targets,mons,packed=source(p,0,t);O=positive_minor(nmod_mat([[int(q.get(m,0))for q in raw]for m in mons],p),1132,p)
    if O['status']!='POSITIVE_ACTUAL_FINITE_MINOR':return {'status':'NO_1132_POSITIVE_AT_PLACE','original':O}
    O['packed_degree4_monomial_rows']=[sum(a<<(4*j)for j,a in enumerate(mons[i]))for i in O['monomial_row_indices']];B,Q,data,cm,P=conditional_source(p,0,t);C=positive_minor(nmod_mat([[int(q.get(m,0))for q in data]for m in cm],p),471,p)
    if C['status']!='POSITIVE_ACTUAL_FINITE_MINOR':return {'status':'NO_471_POSITIVE_AT_PLACE','original':O,'conditional':C}
    mons2=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),2)];where={m:j for j,m in enumerate(mons2)};cols=[a*45+where[m]for a in range(15)for m in mons2 if not m[8]]+list(range(675,1170));bm=[tuple(w.count(j)for j in range(8))for w in itertools.combinations_with_replacement(range(8),4)];trials=[]
    for lam in[0,1,2]:
        dd=[]
        for j in cols:
            d={}
            for m,c in data[j].items():q=list(m[:8]);q[0]+=m[8];key=tuple(q);d[key]=(d.get(key,0)+int(c)*pow(-lam,int(m[8]),p))%p
            dd.append(d)
        R=positive_minor(nmod_mat([[q.get(m,0)for q in dd]for m in bm],p),330,p);trials.append({'lambda':lam,'status':R['status'],'rank':R['rank']})
        if R['status']=='POSITIVE_ACTUAL_FINITE_MINOR':R['full1170_source_column_indices']=[cols[j]for j in R['source_column_indices']];return {'status':'THREE_POSITIVE_ORIGINAL_SOURCE_MINORS','p':p,'t':t,'n':0,'gamma':'u8+'+str(lam)+'u0','gamma_lambda':lam,'original1132':O,'conditional471':C,'boundary330':R,'earlier_boundary_trials':trials[:-1]}
    return {'status':'NO_330_POSITIVE_AT_PLACE','original':O,'conditional':C,'boundary_trials':trials}


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(INPUT);primes=list(sp.primerange(101,600))[:64];records=[];cache={};folder=ROOT/'work/first_I_diagonal_n_zero_exception_minor_probe';folder.mkdir(exist_ok=True);assert not(folder/'report.json').exists(),'do not retry unchanged completed/stopped exception probe'
    for f in saved['irreducible_factors']:
        if time.monotonic()-start>=600:break
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));coeff=list(map(int,f['coefficients']));rational=-fmpq(coeff[0],coeff[1])if f['degree']==1 else None
        if rational in[0,1,-1,2,-2]:
            records.append({'factor_id':f['id'],'coefficients':f['coefficients'],'status':'KNOWN_COMPLETED_T1_OR_OUTSIDE_BASE','rational_root':str(rational)});continue
        attempts=[];found=None;places=0
        for p in primes:
            if coeff[-1]%p==0:continue
            q=nmod_poly([c%p for c in coeff],p);roots=[a for a in range(p)if q(a)==0 and q.derivative()(a)!=0 and a and(a*a-4)%p]
            for a in roots[:1]:
                places+=1;key=p,a
                if key not in cache:cache[key]=point(p,a)
                result=cache[key];attempts.append({'p':p,'t':a,'status':result['status']})
                if result['status']=='THREE_POSITIVE_ORIGINAL_SOURCE_MINORS':found={'factor_id':f['id'],'coefficients':f['coefficients'],'factor_degree':f['degree'],'proper_simple_place':{'p':p,'t':a,'leading_coefficient_unit':True,'actual_minpoly_value':int(q(a)),'actual_derivative_value':int(q.derivative()(a))},'actual_minors':result};break
                if places>=2:break
            if found is not None or places>=2:break
        rec=found or{'factor_id':f['id'],'coefficients':f['coefficients'],'factor_degree':f['degree'],'status':'NO_POSITIVE_COVER_WITHIN_DECLARED_PLACES_NO_NONAS_INFERENCE','attempts':attempts};rec.setdefault('status','POSITIVE_FACTOR_COVER');records.append(rec);(folder/(f['id']+'.json')).write_text(json.dumps(rec,indent=2)+'\n');print('N_ZERO_FACTOR_MINOR',f['id'],'degree',f['degree'],'status',rec['status'],'places',places,'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);out={'status':'FINITE_POSITIVE_EXCEPTION_ATLAS_REQUIRES_EXACT_FACTOR_GUIDE_AND_GLOBAL_SOURCE_THEOREM_ADOPTION','records':records,'seconds':time.monotonic()-start,'all_factor_count':len(saved['irreducible_factors']),'processed':len(records),'no_charzero_upper_or_NONAS_from_failed_places':True};(folder/'report.json').write_text(json.dumps(out,indent=2)+'\n');return out

if __name__=='__main__':run()
