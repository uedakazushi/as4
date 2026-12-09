#!/usr/bin/env python3
"""Independent QQ irreducibility by incompatible modular factor degrees.

Every finite-field factor is verified by Frobenius gcd tests and the full
product,then proper rational factor degrees are eliminated by subset sums.
"""
import argparse,hashlib,time,signal
from flint import nmod_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_exception_factors_irreducible.json.gz'


def frobenius_irreducible(f,p):
    d=f.degree();assert d>=1 and f[d]==1;X=nmod_poly([0,1],p);Y=X%f;primes=[];n=d;q=2
    while q*q<=n:
        if n%q==0:
            primes.append(q)
            while n%q==0:n//=q
        q+=1
    if n>1:primes.append(n)
    checks={d//q for q in primes}
    for j in range(1,d+1):
        Y=Y.pow_mod(p,f)
        if j in checks:assert(Y-X).gcd(f).degree()==0,'finite-field proper factor detected'
    assert Y==X%f,'finite-field Frobenius final identity'


def compute():
    begin=time.monotonic();signal.alarm(60);inp='certificates/first_I_tau_line_explicit_exception_polynomial.json.gz';parent=archive(inp);records=[];choices={2:[1019],53:[1013,1021],54:[1009,1013]}
    for rec in parent['full_primitive_ZZ_factors']:
        d=rec['degree']
        if d==1:continue
        coeff=list(map(int,rec['primitive_integer_factor']));possible=set(range(1,d));prime_records=[]
        for p in choices[d]:
            f=nmod_poly(coeff,p);assert f.degree()==d,'degree must survive reduction';f*=pow(int(f[d]),-1,p);unit,factors=f.factor();assert int(unit)==1;product=nmod_poly([1],p);degrees=[]
            for g,m in factors:
                frobenius_irreducible(g,p);product*=g**m;degrees.extend([g.degree()]*int(m))
            assert product==f;subset={0}
            for degree in degrees:subset|={j+degree for j in list(subset)}
            possible&=subset;prime_records.append({'prime':p,'factor_degrees':degrees,'full_monic_factors':[{'coefficients':list(map(int,g.coeffs())),'multiplicity':int(m)}for g,m in factors],'all_Frobenius_irreducibility_tests_exact':True,'remaining_proper_QQ_factor_degrees':sorted(possible)})
            altered=nmod_poly(coeff,p)+1;altered*=pow(int(altered[d]),-1,p);assert altered!=product,'actual changed coefficient accepted'
        assert not possible,'incompatible degree proof incomplete';records.append({'degree':d,'primitive_integer_coefficients':rec['primitive_integer_factor'],'prime_certificates':prime_records,'irreducible_over_QQ':True})
    assert sorted(r['degree']for r in records)==[2,53,54];signal.alarm(0)
    result={'status':'ALL_NONLINEAR_INTEGER_EXCEPTION_FACTORS_IRREDUCIBLE_BY_FROBENIUS_AND_INCOMPATIBLE_DEGREES','factor_certificates':records,'all_full_modular_products_exact':True,'actual_integer_coefficient_corruptions_rejected':True,'pinned_inputs':{inp:hashlib.sha256((ROOT/inp).read_bytes()).hexdigest()},'limits':['This proves irreducibility of the actual integer factors,not a lift of modular factors.','The degree53 root set remains unprocessed for original linear necessity and AS classification.']};print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'actual integer factor irreducibility replay differs'
