#!/usr/bin/env python3
"""All closed original Punit AS exhaustion on x=y=1,T!=0,2,4.

Fresh original source,21 integer471/330minor evaluations,19 rational
irreducibility proofs by exact modular factor products and Rabin tests.
600s/2GiB,<=16primes per irreducibility certificate;no rational inverse.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpz,fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_xy_one_threeL_nine_source import source
from first_I_xy_one_closed_exception_minor_lift import monomials,irreducible_QQ,source_matrix,boundary_matrix
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_xy_one_all_closed_original_exhaustion.json.gz'
INPUT='research_inputs/first_I_xy_one_closed_exception_minor_input.json.gz'


def primitive(p):
    import math
    g=math.gcd(*(abs(int(c))for c in p.coeffs()));return p//fmpz_poly([g])


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));inp=archive(INPUT);old=archive('certificates/first_I_xy_one_flat_closure_exhaustion.json.gz');assert old['status']=='ALL_CLOSED_ORIGINAL_XY_ONE_PUNIT_AS_EXHAUSTION_ON_SOURCE548_OPEN_BY_FLAT_CLOSURE'
    for p,h in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    E=fmpz_poly(old['squarefree_source_localization_polynomial']);assert E.degree()==548;Q,Pf,P,spec=source();assert spec['fresh_source_sha256']==inp['fresh_source_sha256']and spec['all_polynomial_threeL_split_and_phase_restorations_exact'];assert all(c.den==fmpz_poly([1])for q in Q+Pf for c in q.values());mons=monomials(9,4);mons2=monomials(9,2);assert len(mons)==495 and len(mons2)==45;product=fmpz_poly([0,1])*fmpz_poly([-2,1])*fmpz_poly([-4,1]);records=[]
    assert len(inp['factors'])==21 and inp['factor_degree_sum']==545
    for index,row in enumerate(inp['factors']):
        f=fmpz_poly(row['factor_coefficients']);assert f.degree()==row['degree']and f(0)and f(2)and f(4);irr=irreducible_QQ(f,row['QQ_irreducibility_modular_factorizations']);product*=f;w=row['positive_place_minor'];p,t=w['p'],w['T'];assert fmpz(p).is_prime()and 0<=t<p and t not in[0,2,4]and not int(f(t))%p and int(f.leading_coefficient())%p
        M=source_matrix(Q,Pf,mons,mons2,p,t);rr,cc=w['source_minor_rows'],w['source_minor_columns'];assert len(rr)==len(set(rr))==len(cc)==len(set(cc))==471 and all(0<=j<495 for j in rr)and all(0<=j<1170 for j in cc);det=int(nmod_mat([[M[i,j]for j in cc]for i in rr],p).det());assert det==w['source_minor_determinant']and det
        B=boundary_matrix(M,mons,w['ell_terms'],p);bc=w['boundary_minor_columns'];assert B.nrows()==330 and B.ncols()==1170 and len(bc)==len(set(bc))==330 and all(0<=j<1170 for j in bc);bdet=int(nmod_mat([[B[i,j]for j in bc]for i in range(330)],p).det());assert bdet==w['boundary_minor_determinant']and bdet
        records.append({'factor_coefficients':row['factor_coefficients'],'degree':f.degree(),'QQ_irreducibility':irr,'positive_place':{'p':p,'T':t},'actual_original_471minor':det,'actual_boundary_330minor':bdet,'ell_terms':w['ell_terms'],'all_characteristic_zero_conjugate_roots_covered':True});print('EXACT_ALL_CONJUGATE_CLOSED_MINOR_LIFT',index,f.degree(),p,t,det,bdet,'seconds',time.monotonic()-start,flush=True)
    assert primitive(product)==primitive(E)and product.gcd(product.derivative()).degree()==0;assert sum(r['degree']for r in records)==545;assert sum(r['ell_terms']==[[8,1],[0,1]]for r in records)==2
    pins=[INPUT,'code/first_I_xy_one_threeL_nine_source.py','code/first_I_xy_one_closed_exception_minor_lift.py','certificates/first_I_xy_one_flat_closure_exhaustion.json.gz','certificates/first_I_simple_xy_one_generic_exhaustion.json.gz','certificates/first_I_hi_F2_Punit_AS.json.gz','certificates/first_I_h1_all_projective_fibers_AS.json.gz','research/proofs/FIRST_I_XY_ONE_FLAT_CLOSURE_EXHAUSTION.tex','research/proofs/FIRST_I_XY_ONE_EXPLICIT_CLOSED_EXHAUSTION_OPEN.tex'];report={'status':'ALL_CLOSED_ORIGINAL_FIRST_I_XY_ONE_PUNIT_AS_CANDIDATES_EXACTLY_CONSTRUCTED_FOR_T_NOT_0_2_4','fresh_source_sha256':spec['fresh_source_sha256'],'fresh_source_polynomial_threeL_split_phase_and_normalizations_exact':True,'source_shape':[495,1170],'boundary_shape_with_zero_source_columns_retained':[330,1170],'all21_QQ_factors_and_all545_previously_unprocessed_allowed_roots':records,'all19_nonlinear_QQ_irreducibility_proofs_exact':True,'all_finite_field_factors_Rabin_irreducible_and_products_exact':True,'E548_factor_product_and_squarefreeness_exact':True,'old_source_open_plus_all_exception_neighborhoods_cover_every_allowed_T':True,'coefficient_necessary_algebra_locally_finite_flat24':True,'constructed_K12_and_Pzero_rank4_flat_closure_disjoint_global_product':True,'all_original_Punit_AS_candidates_exhausted':True,'all_closed_AS_and_isomorphism_conclusions':'PerNakayamasign,T!=0,2,4:5classesifT=3orB4(T)F2(T)=0,6otherwise;AutGm,nounipotents.T2usesitsseparatelyproved3classes.','allowed_unprocessed_parameter_count':0,'mathematical_lift':'ForprimitiveQQirreduciblef,a nonzerointegerminormodpatf(root)=0impliesfdoesnotdividetheminorbyGauss,thereforeitdoesnotvanishatANYchar0root.Thisisnotfinitepointsampling.','limits':['ThiscompletesthefirstIxyonelineonly.T0/T4chartconnections,offaxisparameters,otherformsandfullAS4remainOPEN.','Rank4ofthedualclosureisastatementaboutgeometric support;6Pfaffiansmaybenilpotent.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'all closed original xy-one exhaustion replay mismatch'
