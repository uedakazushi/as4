"""Exact original-minor proposals by complete integer interpolation in T.

The proved original source degree bound and constant-pivot/parity identities
bound detB(T),much more sharply than its entry-column degrees.This is a
new method,not a larger FFLU budget.120s/2GiB per complete block,600s whole;
orders<=250,entrydegree100/40000bits,scalar1600/250000bits unchanged.
"""
import json,math,resource,signal,time
from flint import fmpq,fmpq_poly,fmpz,fmpz_poly,fmpz_mat
from first_I_diagonal_n_zero_balanced_original_minors_probe import prepare
from first_I_diagonal_n_zero_constant_pivot_minors_probe import decode
from first_I_reflected_regular_points import ROOT


def interpolate(values):
    differences=list(map(fmpz,values));coeff=[]
    while differences:
        coeff.append(differences[0]);differences=[b-a for a,b in zip(differences,differences[1:])]
    X=fmpq_poly([0,1]);basis=fmpq_poly([1]);P=fmpq_poly([])
    for k,c in enumerate(coeff):
        P+=c*basis;basis=basis*(X-k)/(k+1)
    assert all(c.denominator==1 for c in P.coeffs());return fmpz_poly([int(c)for c in P.coeffs()])


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));original=json.loads((ROOT/'work/first_I_diagonal_n_zero_original_minor_proposals/inputs.json').read_text());folder=ROOT/'work/first_I_diagonal_n_zero_balanced_integer_interpolation';folder.mkdir(exist_ok=True);records=[]
    for w,source in enumerate(original):
        assert time.monotonic()-start<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));rec=prepare(w);A=decode(ROOT/rec['balanced_input']);n=len(A);assert n<=250;degree=(source['det_degree_bound']-rec['net_t_power'])//2;assert 0<=degree<=1600;label=rec['label'];path=folder/(label+'.json');assert not path.exists(),'do not retry identical completed interpolation';values=[];begin=time.monotonic()
        for x in range(degree+1):
            M=fmpz_mat(n,n)
            for i,row in enumerate(A):
                for j,q in row.items():z=q(x);assert z.denominator==1;M[i,j]=int(z)
            d=M.det();assert abs(int(d)).bit_length()<=250000;values.append(d)
            if x%50==0:print('N_ZERO_ORIGINAL_INTEGER_INTERPOLATION',label,x,'of',degree,'seconds',time.monotonic()-begin,flush=True)
        Q=interpolate(values);assert all(Q(x)==y for x,y in enumerate(values));k=rec['net_t_power'];a=[fmpq(0)]*(2*Q.degree()+1)
        for e,c in enumerate(Q.coeffs()):a[2*e]=fmpq(c)
        P=fmpq_poly(a);t=fmpq_poly([0,1])
        if k>=0:P*=t**k
        else:assert not P%t**(-k);P//=t**(-k)
        old=rec['constant_reduction_record'];P*=fmpq(old['constant_determinant_scalar'])*math.prod(int(c)for c in rec['integer_column_contents']);P/=math.prod(int(c)for c in old['residual_column_clears']);assert P and P.degree()<=min(1600,source['det_degree_bound'])and all(c.denominator==1 and abs(int(c.numerator)).bit_length()<=250000 for c in P.coeffs());P=fmpz_poly([int(c)for c in P.coeffs()]);assert fmpq(P(3))==fmpq(old['exact_determinant_at3_crosscheck']);fac=P.factor();product=fmpz_poly([fac[0]])
        for q,e in fac[1]:product*=q**e
        assert product==P;out={'status':'EXACT_ORIGINAL_POLYNOMIAL_MINOR_BY_ALL_INTEGER_T_INTERPOLATION','source_definition':source,'balanced_input_definition':rec,'original_degree_bound':source['det_degree_bound'],'proved_balanced_T_degree_bound':degree,'all_required_exact_integer_determinant_values':list(map(str,values)),'balanced_determinant_coefficients':list(map(str,Q.coeffs())),'original_integer_determinant_coefficients':list(map(str,P.coeffs())),'actual_original_degree':P.degree(),'original_content':str(fac[0]),'original_primitive_integer_factors':[[list(map(str,q.coeffs())),e]for q,e in fac[1]],'seconds':time.monotonic()-begin};path.write_text(json.dumps(out,indent=2)+'\n');records.append({'label':label,'degree':P.degree(),'required_integer_determinants':degree+1,'seconds':out['seconds']});(folder/'stage_report.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_MINORS_INTERPOLATION_PROPOSALS_NOT_YET_ADOPTED','records':records,'seconds':time.monotonic()-start},indent=2)+'\n');print('PASS_N_ZERO_ORIGINAL_MINOR_COMPLETE_INTERPOLATION',label,'degree',P.degree(),'integerdeterminants',degree+1,'seconds',out['seconds'],flush=True);signal.alarm(0)
    return records

if __name__=='__main__':run()
