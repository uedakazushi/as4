"""Exact original n0 minor factorizations,independent source/degree replay.

600s whole,120s/block,2GiB.No native determinant call during replay.
Rebuild the true source,all constant Schur identities and T-entry balance;
positive matching degree certificates give complete integer interpolation.
"""
import argparse,hashlib,json,math,resource,signal,time
from flint import fmpq,fmpq_poly,fmpz,fmpz_poly,fmpz_mat
from first_I_diagonal_n_zero_original_polynomial_minors_probe import prepare as original_prepare
from first_I_diagonal_n_zero_constant_pivot_minors_probe import reduce_case,decode
from first_I_diagonal_n_zero_balanced_original_minors_probe import prepare as balanced_prepare
from polynomial_matrix_degree_bound import degree_bound
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
INPUT='research_inputs/first_I_diagonal_n_zero_original_determinant_proposals.json.gz'
GUIDE='research_inputs/first_I_diagonal_n_zero_source_exception_factor_input.json.gz'
CERT='certificates/first_I_diagonal_n_zero_original_polynomial_minors.json.gz'


def clean(x):
    if isinstance(x,dict):return{k:clean(v)for k,v in x.items()if k!='seconds'}
    if isinstance(x,list):return[clean(v)for v in x]
    return x


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(INPUT);actual=original_prepare();proofs=[];factors={}
    stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))))
    for w,(src,proposal)in enumerate(zip(actual,saved['records'])):
        assert time.monotonic()-start<600;begin=time.monotonic();stage();assert json.loads(json.dumps(src))==proposal['source_definition'];reduction=reduce_case(src);stage();balance=balanced_prepare(w);assert clean(balance)==proposal['balanced_input_definition'];M0=decode(ROOT/src['input']);bound=degree_bound(M0);assert bound['proved_determinant_degree_bound']<=src['det_degree_bound'];d=(bound['proved_determinant_degree_bound']-balance['net_t_power'])//2;B=decode(ROOT/balance['balanced_input']);n=len(B);assert n<=250;Q=fmpz_poly([fmpz(c)for c in proposal['balanced_determinant_coefficients']]);assert Q.degree()<=d;digest=hashlib.sha256()
        for x in range(d+1):
            A=fmpz_mat(n,n)
            for i,row in enumerate(B):
                for j,q in row.items():z=q(x);assert z.denominator==1;A[i,j]=int(z)
            value=A.det();assert value==Q(x),(w,x,'balanced actual integer determinant mismatch');digest.update((str(value)+'\n').encode())
            if x==0:assert value!=(Q+1)(x),'changed determinant constant coefficient rejected'
        a=[fmpq(0)]*(2*Q.degree()+1)
        for e,c in enumerate(Q.coeffs()):a[2*e]=fmpq(c)
        P=fmpq_poly(a);t=fmpq_poly([0,1]);k=balance['net_t_power']
        if k>=0:P*=t**k
        else:assert not P%(t**(-k));P//=t**(-k)
        P*=fmpq(reduction['constant_determinant_scalar'])*math.prod(int(c)for c in balance['integer_column_contents']);P/=math.prod(int(c)for c in reduction['residual_column_clears']);assert list(map(str,P.coeffs()))==proposal['original_integer_determinant_coefficients'];assert P.degree()<=min(1600,bound['proved_determinant_degree_bound'])and all(c.denominator==1 and abs(int(c.numerator)).bit_length()<=250000 for c in P.coeffs());P=fmpz_poly([int(c)for c in P.coeffs()]);fac=P.factor();product=fmpz_poly([fac[0]])
        for q,e in fac[1]:product*=q**e;factors[tuple(map(str,q.coeffs()))]=q
        assert product==P;proofs.append({'label':balance['label'],'source_input_sha256':src['input_sha256'],'source_block_order':len(M0),'constant_pivot_residual_order':n,'all_constant_pivot_trace':reduction['constant_pivot_trace'],'constant_determinant_scalar':reduction['constant_determinant_scalar'],'all_T_balance_entry_identities_checked':True,'net_t_power':k,'row_parities':balance['row_parities'],'column_parities':balance['column_parities'],'actual_integer_column_contents':balance['integer_column_contents'],'positive_matching_degree_certificate':bound,'balanced_T_degree_bound':d,'all_required_original_integer_determinants':d+1,'all_integer_determinants_sha256':digest.hexdigest(),'actual_original_minor_degree':P.degree(),'actual_original_integer_determinant_coefficients':list(map(str,P.coeffs())),'content':str(fac[0]),'all_primitive_integer_factors':[[list(map(str,q.coeffs())),e]for q,e in fac[1]],'changed_coefficient_rejected':True});assert time.monotonic()-begin<120;print('PASS_N_ZERO_ORIGINAL_POLYNOMIAL_MINOR',w,'degree',P.degree(),'matchingbound',bound['proved_determinant_degree_bound'],'allintegerdeterminants',d+1,'seconds',time.monotonic()-begin,flush=True)
    CB=archive('certificates/first_I_diagonal_n_zero_conditional_boundary_minors.json.gz');ER=fmpz_poly([1])
    for q in factors.values():ER*=q
    for a in CB['all_squarefree_primitive_factors']:factors[tuple(a)]=fmpz_poly([fmpz(c)for c in a])
    E=fmpz_poly([1])
    for key in sorted(factors):E*=factors[key]
    guide=archive(GUIDE);assert list(map(str,E.coeffs()))==guide['squarefree_coefficients'];assert E.degree()<=1600 and E.gcd(E.derivative()).degree()==0;assert all(i%2==1 for i,c in enumerate(E.coeffs())if c);e=fmpz_poly([E[2*i+1]for i in range((E.degree()+1)//2)]);T=fmpz_poly([0,1]);outside=(T-1)*(T-4);assert not e%outside;F=e//outside;assert F.gcd(F.derivative()).degree()==0 and F(0)and F(1)and F(4);sym=json.loads((ROOT/'work/first_I_diagonal_n_zero_original_minor_proposals/source_symmetries.json').read_text());assert sym['actual_P_joint_parity']==1
    pins=[INPUT,GUIDE,'certificates/first_I_diagonal_n_zero_conditional_boundary_minors.json.gz','certificates/first_I_diagonal_n_zero_original_classification_open.json.gz','code/first_I_diagonal_n_zero_original_polynomial_minors_probe.py','code/first_I_diagonal_n_zero_constant_pivot_minors_probe.py','code/first_I_diagonal_n_zero_balanced_original_minors_probe.py','code/polynomial_matrix_degree_bound.py'];out={'status':'ALL_NINE_ACTUAL_nZERO_SOURCE_MINOR_POLYNOMIALS_AND_EXPLICIT_FINITE_EXCEPTION_SUPPORT_EXACT','original_minor_proofs':proofs,'original1132_block_sizes':[q['source_block_order']for q in proofs],'all_required_original_integer_determinants':sum(q['all_required_original_integer_determinants']for q in proofs),'retained_conditional_boundary_integer_determinants':CB['all_needed_original_integer_determinants'],'all_nine_squarefree_support_degree':E.degree(),'all_nine_squarefree_support_integer_coefficients':list(map(str,E.coeffs())),'all_nine_primitive_squarefree_factors':[list(key)for key in sorted(factors)],'original1132_squarefree_support_degree':ER.degree(),'T_exception_polynomial_degree':F.degree(),'T_exception_polynomial_integer_coefficients':list(map(str,F.coeffs())),'actual_T_sign_original_generator_symmetry':sym,'new_all_closed_open':'n0,t(T-4)!=0,E(t)!=0 exactly the three indexed source-minor unitconditions of theorem122.All originalPunitcandidates are classified there.n0t+/-1 is separately completed by theorem121 and the actualt-sign source symmetry.The remainingpossibleTvalues are precisely roots of the displayed F(T),not claimed to be AS obstructions.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This coefficient support calculation alone does not remove the displayed exceptional factors.','No full9minor multiplicity product of excessive degree is formed;the degree<=1600 squarefree scalar support is verified from the exact individual factors.','Pzero recognition,other forms/globalAS4remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS exact allnine n0 source factors','Edegree',E.degree(),'Texceptions',F.degree(),'newintegerchecks',out['all_required_original_integer_determinants'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'n0 original polynomialminor replay mismatch'
