#!/usr/bin/env python3
"""Closed AS lift of the actual hi genus2 slope-infinity point at T6.

600s/2GiB whole;the finite F13 search is bounded independently at120s.
All original Gaussian coefficients,unit minors,finite colons and products
are verified;the every-internal-degree DVR/bar argument is in the proof.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_tau6_F13_Koszul_seed import compute as finite_seed,actual_tensor
from first_I_hi_quartic_coefficient_algebra import decode_field
from first_I_hi_native_quotient import determinant,solve,gaussian_poly,encode_field
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_tau6_infinity_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=finite_seed();signal.alarm(max(1,int(600-(time.monotonic()-start))));assert r['status']=='POSITIVE_FINITE_F13_TAU6_KOSZUL_FILTRATION_DISCOVERY';assert len(r['full_filtration']['ideals'])==11
    old=archive('research_inputs/first_I_hi_tau6_F13_Koszul_seed_WIP.json.gz');assert r==old
    B,W=actual_tensor();F=PrimeField(13)
    def rational(c):
        c=fmpq(c);assert int(c.denominator)%13
        return int(c.numerator)*pow(int(c.denominator),-1,13)%13
    def reduced(c):
        assert all(p.degrees()[0]<=0 for p in[c.real,c.imag,c.den]);a=rational(c.real.to_dict().get((0,),0));b=rational(c.imag.to_dict().get((0,),0));den=rational(c.den.to_dict().get((0,),0));assert den
        return(a+5*b)*pow(den,-1,13)%13
    assert [[encode_field(c)for c in row]for row in W]==r['actual_original_Gaussian_tensor'];WW=[[reduced(c)for c in row]for row in W];assert WW==r['actual_special_tensor']
    ii=B(sp.I)
    for word in itertools.product(range(4),repeat=4):
        cyc=word[-1:]+word[:-1];assert W[4*word[0]+word[1]][4*word[2]+word[3]]==ii*W[4*cyc[0]+cyc[1]][4*cyc[2]+cyc[3]]
    assert B.one!=ii;assert W[0][0]==0 and W[0][0]+1!=ii*(W[0][0]+1)
    flats=[]
    for d,expected in[(1,4),(2,6),(3,4),(4,1)]:
        M=[[W[4*w[0]+w[1]][4*w[2]+w[3]]for tail in itertools.product(range(4),repeat=4-d)for w in[prefix+tail]]for prefix in itertools.product(range(4),repeat=d)];mod=[[reduced(c)for c in row]for row in M];cols=F.rref(mod)[2];rows=F.rref(list(map(list,zip(*mod))))[2];assert len(rows)==len(cols)==expected
        square=[[M[i][j]for j in cols]for i in rows];det=determinant(B,square);assert reduced(det)
        inverse=[]
        for k in range(expected):inverse.append(solve(B,square,[B(int(k==j))for j in range(expected)]))
        inverse=list(map(list,zip(*inverse)));basisrows=[M[j]for j in rows]
        for row in M:
            coordinates=[sum((row[cols[i]]*inverse[i][j]for i in range(expected)),B.zero)for j in range(expected)]
            assert all(sum((c*basisrows[j][k]for j,c in enumerate(coordinates)),B.zero)==value for k,value in enumerate(row))
        flats.append({'degree':d,'full_shape':[len(M),len(M[0])],'original_rows':rows,'original_columns':cols,'13_unit_original_minor':encode_field(det),'exact_full_original_map_row_reconstruction':True})
    basis,NF,mu,checks=apolar(F,WW);colons=check_filtration(F,basis,NF,mu,r['full_filtration']);assert checks==r['quadratic_apolar_checks']and colons==r['all_original_full_colons']and len(colons)==11
    # The exact original conics are also checked at the Gaussian point.
    parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz');T=B.parameters[0];ss=B((1-sp.I)/2);uu=B(-sp.Rational(3,5)-6*sp.I/5)
    for table in parent['all_closed_conic_cover']['conics_monomial_coefficient_tables']:
        total=B.zero
        for rec in table:
            coeff=B.zero
            for j,(a,b)in enumerate(rec['coefficient']):coeff+=B(sp.Rational(a)+sp.I*sp.Rational(b))*6**j
            total+=coeff*ss**rec['monomial'][0]*uu**rec['monomial'][1]
        assert not total
    assert 6**2-10*6+32==8
    pins=['code/first_I_hi_tau6_F13_Koszul_seed.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','code/first_I_hi_homogeneous_top_frame.py','code/first_I_h1_homogeneous_top_frame.py','certificates/first_I_hi_genus2_coefficient_curve.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz','certificates/first_I_hi_reflection_generic_classes.json.gz']
    report={'status':'HI_TAU6_SLOPE_INFINITY_POINT_KOSZUL_AS4_WITH_FULL_AUT_GM','fresh_original_F13_Koszul_seed_and_all_full_colons':r,'all_original_Gaussian_coefficients_13_integral_at_i5':True,'all_original_flattenings_generic_and_special_unit_minors':flats,'all256_actual_cyclic_coefficients_exact':True,'all_finite_multiplication_associativity_quadraticity_and_Frobenius_exact':True,'all_original_point_and_main_Punit_conditions':True,'actual_tensor_coefficient_change_rejected':True,'DVR':'Z_(13)[i] localized at (13,i-5);fraction fieldQQ(i)','DVR_bar_argument':'Unit original flattening minors give finitefreeapolar Frobenius pieces.Residue11ideal filtration provesKoszul;degreewiseNakayama gives quadraticity;eachinternaldegree finitefreebarcomplex givesgenericKoszul;finiteFrobenius top4 dual gives originalAS4,H=(1-t)^-4.','closed_classification_scope':'The uniquehi r-infinity pointT6 and itsactualJ image giveone completeASisoclass per scalarNakayamasign.FullgradedAut/trivialunipotentcentralizerGm,no nontrivialunipotents,disjointfromcompletedh1.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The otherthree hi points atT6 and uniformclosedAS still need proofs.','No originalcandidate exhaustion or fullAS4 completeness.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'T6hi infinity AS replay mismatch'
