#!/usr/bin/env python3
"""Independent original-equation and Euclidean-trace replay of7-factor atlas.
Replays full28 resultants,all NF integer identities and S21 decisions.
"""
import argparse,hashlib,json,math,time
from flint import fmpq,fmpq_poly,fmpz_poly,fmpz_mpoly,fmpq_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_pencil_boundary_field import Field
from first_I_tau24_small_closed_pencils import trim
from fixed_certificate_archive import write_new_archive
INPUT='research_inputs/first_I_seven_critical_tau_census_discovery.json.gz'
CERT='certificates/first_I_seven_critical_tau_census.json.gz'


def compute():
    start=time.monotonic();saved=archive(INPUT);source='code/first_I_seven_critical_tau_census.py';assert hashlib.sha256((ROOT/source).read_bytes()).hexdigest()==saved['source_sha256'];r=saved['report'];assert r['status']=='EXACT_SEVEN_FACTOR_S21_TAU_FIBRE_CENSUS_UPPER_BOUND';indices=[0,2,9,10,11,12,13];assert [c['pair']for c in r['cells']]==[[i,j]for i in indices for j in indices if i<=j]
    S21=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms'];count=0;fields=0;controls={};rows=[]
    for cell in r['cells']:
        assert time.monotonic()-start<300;i,j=cell['pair'];elim=build(i,j);assert elim==cell['elimination'];H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];actual=[q['field_polynomial']for q in elim['factors']if q['field_polynomial']not in[[0,1],[-1,1],[1,1]]];assert actual==[f['field_polynomial']for f in cell['fields']]
        for f in cell['fields']:
            g=fmpz_poly(f['field_polynomial']);assert g.degree()<=24;F=Field({'field_polynomial':f['field_polynomial'],'tau_numerator':[0],'tau_denominator':[1]})
            def dec(c):return fmpq_poly(list(map(fmpq,c)))%F.G
            def original(P):
                q=[F.zero for b in range(int(P.degrees()[1])+1)]
                for(a,b),c in P.to_dict().items():q[b]=(q[b]+int(c)*F.power(F.k,a))%F.G
                return trim(q)
            a,b=original(H),original(R);old=[a,b]
            for step in f['exact_original_tau_euclidean_steps']:
                assert b;q=[dec(c)for c in step['quotient']];rem=[dec(c)for c in step['remainder']];assert not rem or len(rem)<len(b)
                product=[F.zero]*max(len(a),len(q)+len(b)-1,len(rem))
                for u,c in enumerate(q):
                    for v,d in enumerate(b):product[u+v]=(product[u+v]+F.mul(c,d))%F.G
                for u,c in enumerate(rem):product[u]=(product[u]+c)%F.G
                assert trim(product)==a,'all original Euclidean identity coefficients'
                if 'actual_quotient_plus_one_rejected'not in controls:
                    damaged=product[:]
                    for u,c in enumerate(b):damaged[u]=(damaged[u]+c)%F.G
                    assert trim(damaged)!=a;controls['actual_quotient_plus_one_rejected']={'pair':[i,j],'field_degree':int(g.degree())}
                a,b=b,rem
            assert a and not b;common=[F.mul(c,F.inv(a[-1]))for c in a];assert[ F.encode(c)for c in common]==f['monic_original_tau_gcd'];assert len(common)<=2
            zero=[]
            if len(common)==2:
                assert common[1]==F.one;F.A=-common[0];F.B=F.one;F.cache.clear()
                for text in S21:
                    p=fmpq_mpoly(text,F.qc);D=max(0,int(p.degrees()[1]));v=F.homogeneous(text,D);assert len(v)==1
                    if not v[0]:zero.append(text)
                if not zero and 'actual_wrong_tau_rejected'not in controls:
                    wrong=F.A+F.one
                    def evaluate(poly):return sum((F.mul(c,F.power(wrong,u))for u,c in enumerate(poly)),F.zero)%F.G
                    assert evaluate(old[0])or evaluate(old[1]);controls['actual_wrong_tau_rejected']={'pair':[i,j],'field_degree':int(g.degree())}
            degree=1 if len(common)==2 and not zero else 0;expected=[F.encode(c)for c in common]if degree else[['1']]
            assert f['remaining_S21_tau_polynomial']==expected and f['tau_degree']==degree
            if zero:
                assert f['S21_removed_factors']and all(q['S21_atom']in zero and q['removed_tau_factor']==[F.encode(c)for c in common]for q in f['S21_removed_factors'])
                controls['actual_forbidden_S21_fibre_removed']={'pair':[i,j],'field_polynomial':f['field_polynomial'],'zero_atoms':zero}
            else:assert not f['S21_removed_factors']
            contribution=int(g.degree())*degree*(1 if i==j else 2);assert contribution==f['ordered_cell_contribution_bound'];count+=contribution;fields+=1
        rows.append({'pair':[i,j],'source_field_count':len(cell['fields'])})
    assert count==r['ordered_support_upper_bound']==308 and count-4==r['remaining_AS_upper_bound']==304;assert len(controls)==3
    pins=[INPUT,source,'code/first_I_E_pair_intersection.py','code/first_I_pencil_boundary_field.py','certificates/first_I_seven_genuine_critical_support.json.gz','certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz']
    result={'status':'ALL_SEVEN_FACTOR_ORIGINAL_TAU_FIBRES_REPLAYED_SUPPORT_UPPER308_REMAINING304','all28_unordered_cells':rows,'irreducible_coefficient_field_records':fields,'all_original_euclidean_coefficient_identities_exact':True,'all_admissible_tau_fibres_linear':True,'ordered_support_upper_bound':308,'known_four_excluded':4,'remaining_upper_bound':304,'actual_controls':controls,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Cell overlaps and W*rhoW zeros may lower this bound;no new distinct-point census or AS classification is inferred.','This command is an independent full original trace replay,not a rerun of the discovery Euclidean algorithm.']}
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'seven-factor original tau trace replay mismatch'
