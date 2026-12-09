"""Independent exact integer evaluations prove all six polynomial minors.

600s whole,120s/2GiB eachblock.No native determinant rerun during replay.
Actual QQ[s] source and all indexed integer matrices are regenerated.
A full entry-parity certificate halves the degree-bound interpolation grid;
every needed original integer determinant is recomputed,not sampled.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpz,fmpz_poly,fmpz_mat
from first_I_diagonal_n_zero_polynomial_minors_probe import prepare
from first_I_diagonal_n_zero_constant_pivot_minors_probe import decode
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
INPUT='research_inputs/first_I_diagonal_n_zero_conditional_boundary_determinant_proposals.json.gz'
CERT='certificates/first_I_diagonal_n_zero_conditional_boundary_minors.json.gz'


def parity(M):
    n=len(M);adj=[[]for _ in range(2*n)]
    for i,row in enumerate(M):
        for j,q in row.items():
            eps={e%2 for e,c in enumerate(q.coeffs())if c};assert len(eps)==1;e=next(iter(eps));adj[i].append((n+j,e));adj[n+j].append((i,e))
    values=[None]*(2*n)
    for first in range(2*n):
        if values[first]is not None:continue
        values[first]=0;todo=[first]
        while todo:
            i=todo.pop()
            for j,e in adj[i]:
                v=values[i]^e
                if values[j]is None:values[j]=v;todo.append(j)
                else:assert values[j]==v
    assert all((values[i]+values[n+j])%2==next(e%2 for e,c in enumerate(q.coeffs())if c)for i,row in enumerate(M)for j,q in row.items());return values[:n],values[n:],sum(values)%2


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(INPUT);actual=prepare();results=[];allfactors={};product=fmpz_poly([1])
    for rec,proposal in zip(actual,saved['records']):
        assert rec==proposal['input_definition'];assert time.monotonic()-start<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));label=rec['label']+'_weight'+str(rec['weight']);M=decode(ROOT/rec['input']);assert hashlib.sha256((ROOT/rec['input']).read_bytes()).hexdigest()==rec['input_sha256'];P=fmpz_poly([fmpz(c)for c in proposal['candidate_original_integer_determinant_coefficients']]);assert P and P.degree()<=1600 and max(abs(int(c)).bit_length()for c in P.coeffs())<=250000;rp,cp,eps=parity(M);assert all(e%2==eps for e,c in enumerate(P.coeffs())if c);bound=rec['det_degree_bound'];assert P.degree()<=bound;D=(bound-eps)//2;n=len(M);digest=hashlib.sha256();begin=time.monotonic()
        for x in range(1,D+2):
            A=fmpz_mat(n,n)
            for i,row in enumerate(M):
                for j,q in row.items():
                    z=q(x);assert z.denominator==1;A[i,j]=int(z)
            value=A.det();assert value==P(x),(label,x,'original exact integer determinant mismatch');digest.update((str(value)+'\n').encode())
            if x==1:assert value!=(P+1)(x),'actual changed determinant coefficient must fail'
        fac=P.factor();Q=fmpz_poly([fac[0]])
        for q,e in fac[1]:Q*=q**e;allfactors[tuple(map(str,q.coeffs()))]=q
        assert Q==P;product*=P;results.append({'label':label,'order':n,'original_input_sha256':rec['input_sha256'],'row_parities':rp,'column_parities':cp,'determinant_parity':eps,'full_t_degree_bound':bound,'T_degree_bound_after_parity':D,'all_required_exact_integer_determinants':D+1,'evaluation_parameters':{'first':1,'last':D+1},'all_exact_integer_determinants_sha256':digest.hexdigest(),'candidate_degree':P.degree(),'integer_determinant_coefficients':list(map(str,P.coeffs())),'content':str(fac[0]),'all_primitive_integer_factors':[[list(map(str,q.coeffs())),e]for q,e in fac[1]],'actual_changed_coefficient_rejected':True});print('PASS_N_ZERO_EXACT_POLYNOMIAL_MINOR',label,'degree',P.degree(),'allintegerdeterminants',D+1,'seconds',time.monotonic()-begin,flush=True)
    assert len(results)==6 and product.degree()<=1600;E=fmpz_poly([1])
    for key in sorted(allfactors):E*=allfactors[key]
    assert E.gcd(E.derivative()).degree()==0;assert not product%E;out={'status':'ALL_SIX_ACTUAL_nZERO_CONDITIONAL_AND_BOUNDARY_POLYNOMIAL_MINOR_FACTORIZATIONS_PROVED_BY_EXACT_COMPLETE_INTERPOLATION','minor_proofs':results,'all6_product_degree':product.degree(),'squarefree_support_degree':E.degree(),'squarefree_support_integer_coefficients':list(map(str,E.coeffs())),'all_squarefree_primitive_factors':[list(key)for key in sorted(allfactors)],'all_needed_original_integer_determinants':sum(q['all_required_exact_integer_determinants']for q in results),'scope':'E(s)!=0 is exactly the simultaneous nonvanishing of the selected conditional471 andboundary330 minors on n0,up to constant column clears and row/column permutations.The original1132 minor is a separate condition;no full originalAS axis classification follows from E alone.','limits':['No inference from finite samples:the parity and full degree bound make the entire required interpolation grid complete.','No original1132factorization or sourcecomplement resolution is asserted here.','Pzero recognition,other forms and globalAS4remainOPEN.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in[INPUT,'code/first_I_diagonal_n_zero_polynomial_source.py','code/first_I_diagonal_n_zero_polynomial_minors_probe.py','code/first_I_diagonal_n_zero_constant_pivot_minors_probe.py','certificates/first_I_diagonal_n_zero_original_classification_open.json.gz']}};signal.alarm(0);print('PASS allsix n0 polynomial minors and exact squarefree support','degree',E.degree(),'integerdeterminants',out['all_needed_original_integer_determinants'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'n0 exact source polynomialminor replay mismatch'
