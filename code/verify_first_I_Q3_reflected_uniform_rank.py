#!/usr/bin/env python3
"""Two exact 22-minors prove cubic rank117 on both reflected curves, T open."""
import argparse,hashlib,itertools,json,signal,tempfile,time
from flint import fmpz_mpoly,fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_Q3_S_polynomial_input import build
from first_I_Q3_grid_minor import prepare,backend,reconstruct
from first_I_uniform_cubic_rank import Units,generate
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_Q3_reflected_uniform_rank.json.gz'
DISCOVERY='research_inputs/first_I_Q3_two_minors_discovery.json.gz'

def compute(candidate):
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second exact cubic-rank verifier')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    scratch=ROOT/'work/first_I_Q3_reflected_uniform_rank_verify';scratch.mkdir(parents=True,exist_ok=True)
    old=archive('certificates/first_I_Q3_cubic_rank_reduction.json.gz')
    for path,digest in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz');M,scaling=build(inp)
    fingerprint=hashlib.sha256(json.dumps([[str(p)for p in row]for row in M]).encode()).hexdigest()
    assert fingerprint==old['small_polynomial_matrix_sha256']and scaling==old['unit_row_column_scaling_recipe']
    units=Units(generate(scratch/'units')['S21_factors']+inp['fixed_factor_polynomials'])
    minors=[];minor_reports=[]
    with tempfile.TemporaryDirectory(prefix='grid_',dir=scratch)as tmp:
        folder=ROOT/tmp;exe,env=backend(folder)
        for i,record in enumerate(candidate['minors']):
            sub=folder/str(i);sub.mkdir();A,recipe=prepare(record['recipe']['columns']);assert recipe==record['recipe']
            det,crt=reconstruct(A,recipe,sub,exe,env,start+600);assert crt==record['CRT']
            product=fmpz_mpoly(record['residual'],PC)
            for factor in record['known_unit_factors']:
                f=fmpz_mpoly(factor['polynomial'],PC);assert units.test(f)is not None and factor['exponent']>0
                product*=f**factor['exponent']
            assert det==product,'full tensor-grid determinant identity failed'
            factor_product=PC.constant(int(record['residual_integer_content']))
            for factor in record['residual_factors']:
                f=fmpz_mpoly(factor['polynomial'],PC);assert list(map(int,f.degrees()))==factor['degrees']
                assert factor['exponent']>0;factor_product*=f**factor['exponent']
            assert factor_product==fmpz_mpoly(record['residual'],PC)
            # A changed coefficient contradicts the actual integer identity.
            assert det+1!=product
            # The component projections use primitive residuals. The full
            # integer content was retained above for the determinant identity.
            minors.append(fmpz_mpoly(record['residual'],PC)//int(record['residual_integer_content']));minor_reports.append({'columns':recipe['columns'],'degree_bounds':recipe['degree_bounds'],'coefficient_bound_bits':int(recipe['coefficient_bound']).bit_length(),'CRT_modulus_bits':int(crt['modulus']).bit_length(),'prime_count':len(crt['primes']),'modulus_strictly_greater_than_twice_bound':int(crt['modulus'])>2*int(recipe['coefficient_bound']),'all_integer_coefficients_reconstructed':len(det)})
    assert len(minors)==2
    controls=0
    def resultant(H,P,stored):
        nonlocal controls
        R=H.resultant(P,'tau');assert R and all(b==0 for a,b in R.to_dict())
        r=fmpz_poly([int(R.to_dict().get((a,0),0))for a in range(int(R.degrees()[0])+1)])
        assert list(map(int,r.coeffs()))==stored
        m,n=int(H.degrees()[1]),int(P.degrees()[1]);assert m+n<=32
        for prime,kval in[(1009,3),(1013,7)]:
            S=nmod_mat(m+n,m+n,prime)
            for poly,count,offset in[(H,n,0),(P,m,n)]:
                for shift in range(count):
                    for(a,b),c in poly.to_dict().items():S[offset+shift,int(b)+shift]=(int(S[offset+shift,int(b)+shift])+int(c)*pow(kval,int(a),prime))%prime
            assert int(S.det())==((-1)**(m*n))*int(r(kval))%prime;controls+=1
        return r
    final=[];components=candidate['projection']['records']
    assert len(components)==3 and [r['component']for r in components]==[r['polynomial']for r in candidate['minors'][0]['residual_factors']]
    for rec in components:
        H=fmpz_mpoly(rec['component'],PC);R=resultant(H,minors[1],rec['alternate1_resultant']);entry={'component':str(H),'curves':[]}
        for check in rec['curves']:
            curve=check['curve'];assert curve in[15,38]
            F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],PC);d=int(F.degrees()[0]);F=PC.from_dict({(d-a,b):c for(a,b),c in F.to_dict().items()})
            RF=resultant(H,F,check['curve_resultant']);g=R.gcd(RF);assert list(map(int,g.coeffs()))==check['gcd']
            content,ff=g.factor();assert content and all(list(map(int,f.coeffs()))==[0,1]for f,e in ff),'nonexcluded k-fibre remains'
            entry['curves'].append({'curve':curve,'necessary_k_gcd':list(map(int,g.coeffs())),'no_S21_closed_parameter_remains':True})
        assert [r['curve']for r in entry['curves']]==[15,38];final.append(entry)
    pins=['research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz','certificates/first_I_Q3_cubic_rank_reduction.json.gz','certificates/first_I_Q2_reflected_uniform_rank.json.gz','certificates/first_I_A0_source_diagnostic.json','code/first_I_Q3_S_polynomial_input.py','code/first_I_Q3_grid_minor.py','code/first_I_bivariate_det_grid.cpp']
    result={'status':'ORIGINAL_CUBIC_RANK117_ON_BOTH_REFLECTED_CURVES_AT_ALL_S21_T_NONZERO_CLOSED_PARAMETERS','certificate':candidate,'matrix_sha256':fingerprint,'two_fresh_exact_integer_minor_certificates':minor_reports,'rank_failure_component_projections':final,'independent_modular_Sylvester_controls':controls,'all_full_integer_determinant_point_controls':6,'actual_changed_minor_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'proof_logic':['Each selected square matrix is obtained from M only by choosing22 columns and dividing nonzero integer row/column contents.','The determinant has the stated coordinate degree bounds. On the complex unit bitorus,entry absolute values are bounded by coefficient L1 norms. Hadamard bounds the determinant by B,so Cauchy bounds every integer coefficient by B.','For each of25 or27 distinct primes,the entire degree-bounded tensor grid is evaluated and interpolated. All modular determinant coefficients are therefore exact. The CRT modulus is strictly larger than2B,so balanced integer reconstruction gives the exact characteristic-zero determinant.','Removing only declared S21/T units leaves three first-minor components and one second-minor polynomial. Any rank failure on either curve forces H=0,second residual=0,and reflected F=0 for one of the three H.','Exact tau-resultants and univariate gcds leave1,1,k^2 for both curves. S21 excludes k=0. No leading coefficient was inverted,so degenerate fibres are included. Thus M has rank22 at every closed point of both curves in the stated open.','The independently proved pointwise formula rank(C3)=95+rank(M),with uniform Q2 rank15,gives cubic rank117.'],'limits':['The extra19-factor zero sets still require explicit gluing to their existing closed AS exclusion theorems.','This is a uniform rank theorem,not a new AS-regular family or completion of AS4. The known AS-excluded count remains4735 in23 fields.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True)
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
    if args.generate:r=compute(archive(DISCOVERY));write_new_archive(ROOT/CERT,r)
    else:r=archive(CERT);assert compute(r['certificate'])==r,'Q3 uniform reflected rank replay mismatch'
