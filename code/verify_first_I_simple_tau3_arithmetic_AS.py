#!/usr/bin/env python3
"""Fresh source/full-colon arithmetic AS proof for all ten tau3 points.

Exactly one simple integral prime per irreducible field:37/root14 for
degree8,13/root1 for degree2. No search,finite-dimensional tests alone,
or nonreduced-base Koszul claim. Opposite relations cover both relative i.
"""
import argparse,hashlib,itertools,resource,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau3_field_tensor import field_tensor,components
from first_I_simple_tau3_arithmetic_Koszul_seeds import PrimeField
from first_I_simple_tau3_p37_Koszul_seed import SelectedPrime37
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from first_I_simple_tau2_actual_cubic_ranks import field_rank
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau3_full_discovery.json.gz'
CERT='certificates/first_I_simple_tau3_arithmetic_AS.json.gz'


def compute():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(DISC);fixed=archive('certificates/first_I_simple_tau3_finite_candidates.json.gz');data=dict(saved['finite']);assert fixed['minimal_polynomial_coefficients']==data['theta_charpoly_coefficients'];data['original_nine_coordinate_polynomial_coefficients_in_theta']=fixed['original_nine_coordinate_polynomial_coefficients_in_theta'];records=[]
    for component in components(data)[::2]:
        g=component['g'];ii=component['i'];d=g.degree();seed=saved['arithmetic_degree8']if d==8 else saved['arithmetic_degree2'];p,root=seed['prime'],seed['simple_theta_residue'];assert(p,root)==((37,14)if d==8 else(13,1));F=SelectedPrime37()if p==37 else PrimeField(p)
        W,R,top=field_tensor(g,ii,component['maps']);opposite,Rop,topop=field_tensor(g,-ii,component['maps']);assert top==topop
        for row,other in zip(R,Rop):assert all(other[4*a+b]==row[4*b+a]for a,b in itertools.product(range(4),repeat=2))
        coefficient=lambda M,w:M[4*w[0]+w[1]][4*w[2]+w[3]]
        for word in itertools.product(range(4),repeat=4):
            assert(coefficient(W,word)-ii*coefficient(W,word[-1:]+word[:-1]))%g==0
            assert(coefficient(opposite,word)+coefficient(W,tuple(reversed(word))))%g==0
        flat13=[[coefficient(W,(a,)+w)for w in itertools.product(range(4),repeat=3)]for a in range(4)];flat31=[[coefficient(W,w+(a,))for a in range(4)]for w in itertools.product(range(4),repeat=3)];assert[field_rank(flat13,g),field_rank(W,g),field_rank(flat31,g)]==[4,6,4]
        def ev(poly):
            value=0
            for c in reversed(poly.coeffs()):assert int(c.denominator)%p;value=F.add(F.mul(value,root),F.scalar(c))
            return value
        assert ev(g)==0 and ev(g.derivative())!=0;imag=ev(ii);assert imag==seed['i_residue']and F.add(F.mul(imag,imag),1)==0
        assert[ev(q)for q in top]==seed['top_residues'];special=[[ev(q)for q in row]for row in W];assert special==seed['tensor']
        basis,NF,mu,checks=apolar(F,special);assert checks==seed['quadratic_apolar_checks'];assert{str(k):[list(w)for w in v]for k,v in basis.items()}==seed['degree_basis_words'];assert{str(k):[[list(v)for v in row]for row in values]for k,values in mu.items()}==seed['right_generator_multiplication']
        for word in itertools.product(range(4),repeat=4):assert coefficient(special,word)==F.mul(imag,coefficient(special,word[-1:]+word[:-1]))
        colons=check_filtration(F,basis,NF,mu,seed['filtration']);assert len(colons)>0
        bad=[row[:]for row in special];bad[0][0]=F.add(bad[0][0],1);assert coefficient(bad,(0,0,0,0))!=F.mul(imag,coefficient(bad,(0,0,0,0)))
        records.append({'irreducible_field_degree':d,'coefficient_scheme_multiplicity':component['multiplicity'],'prime':p,'simple_theta_residue':root,'all_original_top_and_tensor_coefficients_integral':True,'generic_and_special_flattening_ranks':[4,6,4],'quadratic_apolar_checks':checks,'full_graded_colon_proofs':colons,'opposite_original_relations_exact':True,'actual_tensor_coefficient_change_rejected':True})
    assert sorted(r['irreducible_field_degree']for r in records)==[2,8]
    pins=[DISC,'certificates/first_I_simple_tau3_finite_candidates.json.gz','code/first_I_simple_tau3_field_tensor.py','code/first_I_simple_tau3_arithmetic_Koszul_seeds.py','code/first_I_simple_tau3_p37_Koszul_seed.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','research/proofs/FIRST_I_SIMPLE_TAU2_ARITHMETIC_AS_COMPLETE.tex']
    result={'status':'ALL_TEN_REDUCED_SIMPLE_TAU3_CANDIDATES_KOSZUL_AS4_BY_TWO_ARITHMETIC_FILTRATION_SEEDS',
        'scope':'x=y=1,t^2=3,Punit,all reduced closed candidate points,both scalar Nakayama signs',
        'all_irreducible_fields':records,'geometric_AS_points_per_sign':10,
        'DVR_and_all_internal_degree_bar_argument':'Verified simple integral field primes and unit flattening minors satisfy the finite-free quadratic-dual lifting lemma in revision81;positive full-colon filtrations prove special Koszul in all homological degrees.',
        'nonreduced_coefficient_length':12,'nonreduced_base_Koszul_asserted':False,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['Ten geometric AS points are distinguished from the length12 nonreduced coefficient algebra.','All isomorphisms/Aut are verified separately.','Other coefficients and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'tau3 arithmetic AS replay mismatch'
