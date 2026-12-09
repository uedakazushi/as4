#!/usr/bin/env python3
"""Explicit degree89 uniform closed AS open for the constructed hi cover.

600s/2GiB;all existing native gates are retained.Full original E2 cycles,
15 unit norms,every scalar pole,and an independent all-degree finite
filtration replay are checked.The universal Frobenius lemma is in the proof.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_uniform_Koszul_norms import run as norms
from first_I_hi_quartic_actual_tensor import construct
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_uniform_Koszul_open.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=norms();signal.alarm(max(1,int(600-(time.monotonic()-start))));D=fmpq_poly([fmpq(c)for c in r['squarefree_QQ_exclusion_polynomial']]);assert D.degree()==89 and D.gcd(D.derivative()).degree()==0 and r['degree_after_removing_0_2_4']==86
    def rad(p):return p//p.gcd(p.derivative())if p.degree()>0 else fmpq_poly([1])
    product=fmpq_poly([1]);factors=[]
    for q in r['squarefree_exception_factors']:
        p=fmpq_poly([fmpq(c)for c in q]);assert p.gcd(p.derivative()).degree()==0;assert all(p.gcd(z).degree()==0 for z in factors);factors.append(p);product*=p
    assert product/product.leading_coefficient()==D
    for q in r['all_regular_scalar_denominator_polynomials']:
        p=fmpq_poly([fmpq(c)for c in q]);assert not D%rad(p)
    for n in r['all15_actual_unit_norms']:
        p=fmpq_poly([fmpq(c)for c in n['Gaussian_QQ_numerator_coefficients']]);den=fmpq_poly([fmpq(c)for c in n['quadratic_then_quartic_scalar_norm']['den']]);assert p and not D%rad(p)and not D%rad(den)
    branch=fmpq_poly([96,-744,493,-104,8]);assert D.gcd(branch).degree()==0 and D(3)and D(6)
    # A fresh original tensor at a proper D-unit residue verifies all degrees
    # independently of the new abstract Frobenius reduction.
    B,F,T,ii,W,R=construct();signal.alarm(max(1,int(600-(time.monotonic()-start))));point=None
    for rec in r['original_rank_minor_selections']:
        sample=rec['proper_sample'];p=sample['p']
        if any(not int(c.denominator)%p for c in D.coeffs()):continue
        if sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(sample['T'],j,p)for j,c in enumerate(D.coeffs()))%p:point=sample;break
    assert point;p=point['p'];P=PrimeField(p)
    def rat(c):
        c=fmpq(c);assert int(c.denominator)%p
        return int(c.numerator)*pow(int(c.denominator),-1,p)%p
    def native_base(c):
        def ev(poly):return sum(rat(v)*pow(point['T'],int(m[0]),p)for m,v in poly.to_dict().items())%p
        den=ev(c.den);assert den
        return(ev(c.real)+point['i']*ev(c.imag))*pow(den,-1,p)%p
    def native_field(c):return sum(native_base(v)*pow(point['s'],m[0],p)*pow(point['u'],m[1],p)for v,m in zip(c.values,F.standard))%p
    WW=[[native_field(c)for c in row]for row in W]
    def encoded_base(c):
        def ev(poly):return sum(rat(x)*pow(point['T'],j,p)for j,x in enumerate(poly))%p
        den=ev(c['den']);assert den
        return(ev(c['real'])+point['i']*ev(c['imag']))*pow(den,-1,p)%p
    def encoded_field(values):return sum(encoded_base(c)*pow(point['s'],m[0],p)*pow(point['u'],m[1],p)for c,m in zip(values,F.standard))%p
    def encoded_quad(c):return(encoded_field(c[0])+point['l']*encoded_field(c[1]))%p
    def vector(v):return[encoded_quad(c)for c in v]
    cy=r['exact_original_E2_cycles'];pr=cy['plane_cycle']['records'];up=[0,1,(-point['T']+point['l'])*pow(2,-1,p)%p,0];um=[0,1,(-point['T']-point['l'])*pow(2,-1,p)%p,0];eu,au=vector(pr[0]['canonical_plane_generator']),vector(pr[0]['second_plane_generator']);em,am=vector(pr[1]['canonical_plane_generator']),vector(pr[1]['second_plane_generator']);xx=[vector(q['new_generator'])for q in cy['hyperplane_records']];spaces={1:[up],2:[um],3:[up,eu],4:[up,au],5:[um,em],6:[um,am],7:[up,eu,xx[0]],8:[um,em,xx[1]],9:[up,eu,xx[2]],10:[um,em,xx[3]],11:[[int(i==j)for j in range(4)]for i in range(4)]};steps={1:(0,up,1),2:(0,um,2),3:(1,eu,4),4:(1,au,5),5:(2,em,6),6:(2,am,3),7:(3,xx[0],8),8:(5,xx[1],9),9:(3,xx[2],10),10:(5,xx[3],7),11:(7,[0,0,0,1],11)};items=[]
    for j in range(1,12):
        rows,rank,cols=P.rref(spaces[j]);assert rank==len(spaces[j]);parent,g,target=steps[j];dims={1:[0,1,3,3,1],2:[0,2,5,4,1],3:[0,3,6,4,1],4:[0,4,6,4,1]}[rank];items.append({'ideal':j,'linear_subspace_basis':rows[:rank],'graded_ideal_dimensions':dims,'parent':parent,'new_generator':g,'colon':target})
    filtration={'ideals':items,'radical_ideal':11};basis,NF,mu,checks=apolar(P,WW);colons=check_filtration(P,basis,NF,mu,filtration);assert len(colons)==11
    h=vector(cy['hyperplane_records'][0]['actual_colon_equation']);target=em;assert sum(a*b for a,b in zip(h,target))%p==0;bad=h[:];bad[0]=(bad[0]+1)%p;assert sum(a*b for a,b in zip(bad,target))%p!=0
    badD=D+1;assert badD(0)and not D(0)
    pins=['code/first_I_hi_nil_parent_primitive_basis.py','code/bounded_modular_quartic_division.py','code/first_I_hi_canonical_plane_orbit.py','code/first_I_hi_hyperplane_colon_orbit.py','code/first_I_hi_uniform_Koszul_norms.py','code/first_I_hi_quartic_coefficient_algebra.py','certificates/first_I_hi_native_quartic_generic_AS.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz','certificates/first_I_hi_genus2_coefficient_curve.json.gz','certificates/first_I_hi_tau6_constructed_all_AS.json.gz','code/verify_first_I_simple_tau2_arithmetic_AS.py']
    report={'status':'ALL_CLOSED_HI_KOSZUL_AS4_ON_EXPLICIT_DEGREE89_OPEN_INCLUDING_ALL_RAMIFICATION_FIBERS','all_original_cycles_norms_and_poles':r,'all_D_factor_products_pairwise_coprimality_and_pole_unit_divisions_exact':True,'independent_original_finite_all_degree_filtration':{'proper_Dunit_point':point,'actual_original_tensor':WW,'filtration':filtration,'all11_full_colons':colons,'quadratic_apolar_checks':checks,'all_multiplication_associativity_and_Frobenius_exact':True},'all_four_ramification_parameters_AS':'gcd(D,B)=1,soeverygeometric hi point over all4 B roots isKoszulAS4;threeclasses/sign onthehi pair,fiveincludingh1,allAutGm.','unprocessed_allowed_parameter_upper_bound':86,'known_T3_and_T6_inside_new_open':True,'actual_hyperplane_coefficient_and_D_coefficient_changes_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The86 excludedallowedparameter values are not asserted NONAS.','AS is asserted at geometric closed points,not as Koszulness over nonreduced coefficient bases.','No original-candidate exhaustiveness or fullAS4 completeness.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'uniformhi degree89 Koszul open replay mismatch'
