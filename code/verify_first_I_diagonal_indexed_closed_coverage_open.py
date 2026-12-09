#!/usr/bin/env python3
"""An explicit indexed polynomial open with ALL CLOSED original coverage.

The all-closed conclusion uses the written constant-rank/flat-closure
proof.New computations are exact original finite seed minors and their
bindings,not finite sampling for the all-closed conclusion.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');assert old['all_closed_augmented_rank_upper_bound']==1132 and old['old_generic_positive_membership_used_as_dependency'];assert len(set(old['original_source_columns']))==len(set(old['original_monomial_rows']))==1132
    for p,d in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d,p
    nine=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];div=archive('certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz');assert div['all12_constructed_geometric_points_Punit_iff_D_nonzero'];p=1009;seeds=[]
    for rational_n,rational_t in[('1','3'),('3/4','5/4')]:
        nn,tt=fmpq(rational_n),fmpq(rational_t);n=int(nn.numerator)%p*pow(int(nn.denominator)%p,-1,p)%p;t=int(tt.numerator)%p*pow(int(tt.denominator)%p,-1,p)%p;d,raw,targets,mons,packed=selected_minor(p,n,t,old);a,b=conditional_minors(p,n,t,nine);assert d and a and b;T=t*t%p;D=0
        for m,c in div['expanded_squarefree_parameter_divisor']:
            co=fmpq(c);D=(D+int(co.numerator)%p*pow(int(co.denominator)%p,-1,p)*pow(n,m[0],p)*pow(T,m[1],p))%p
        assert D and t and(n+1)%p and(n-3)%p;seeds.append({'rational_n':rational_n,'rational_t':rational_t,'p':p,'n_residue':n,'t_residue':t,'fresh_original1132minor':d,'fresh_original471minor':a,'fresh_original_boundary330minor':b,'explicit_P_divisor_nonzero_residue':D,'old_A_zero_exactly':nn*nn-tt*tt+1==0});print('EXACT_INDEXED_DIAGONAL_OPEN_SEED',seeds[-1],'seconds',time.monotonic()-start,flush=True)
    assert seeds[0]['fresh_original1132minor']==81 and seeds[0]['fresh_original471minor']==375 and seeds[0]['fresh_original_boundary330minor']==238;assert seeds[1]['old_A_zero_exactly']
    pins=['code/first_I_diagonal_original_finite_source.py','certificates/first_I_xy_one_tau_line_minor.json.gz','certificates/first_I_simple_xy_one_generic_exhaustion.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research/proofs/FIRST_I_DIAGONAL_H1_FLAT_FOUR_COVER.tex'];report={'status':'ALL_CLOSED_ORIGINAL_DIAGONAL_PUNIT_CANDIDATE_COVERAGE_ON_EXPLICIT_INDEXED_RANK_AND_P_DIVISOR_OPEN','open_polynomial_definition':'t*(n+1)*(n-3)*delta1132(n,t)*delta471(n,t)*beta330(n,t)*D(n,t^2)!=0','delta1132_definition':{'matrix':'Original15Q*78degree2monomials+all495Pf8,beforeimposingthreeL;1365rowsx1665columns;actualpolynomialQQsource,notitsparameterdividednormalization','source_columns':old['original_source_columns'],'packed_degree4_monomial_rows':old['original_monomial_rows']},'delta471_definition':{'matrix':'AftertheglobalpolynomialthreeLsplitB=(I-GL)E,coordinateorder[v0+2v7,v1,v3,v4,v5,v6,v8,v9,v11];15Q*45thenall495Pf8;495x1170','monomial_row_indices':nine['fresh_M4_minor_rows'],'source_column_indices':nine['fresh_M4_minor_source_columns']},'beta330_definition':{'matrix':'Sameconditionalsourcewithu8=v11=0;15Q*36thenall495Pf8;330x1035','source_column_indices':nine['fresh_boundary_minor_columns']},'D_definition':'(T-4)*(n-T+1)*((n-1)^2-T)*G(n,T)*H(n,T),fromthepinnedallclosedprojectivePresultant','fresh_original_finite_seed_minors':seeds,'open_nonempty_and_meets_old_A_curve_at_exact_rational_closed_point':True,'global1133_and_conditional472minor_zero_upper_bounds':'Retainedwrittenandhash-boundgenericpositiveidentitiesandlength24sandwich;notinferredfromfiniteseeds.','all_closed_U_threeL_necessary':True,'all_closed_U_conditional_necessary_algebra_finite_flat24':True,'all_closed_U_original_Punit_candidate_scheme_is_embedded_constructed_finite_flat12':True,'all_closed_U_dual_closure_finite_flat12_Pzero_rank4_support':True,'closed_exhaustion_proof':'Overtheintegral2parameterlocalizedbase,Aflat24andclosedK12flat12withPunit.GenericdualclosureBfiniteimagehasPzero;CRTandgenericequalitygiveA=K12xB,thenBflat.Noregularity/Dedekind/integralityoftheclassifiednoncommutativealgebraassumptionadded.','all_closed_U_AS_sufficiency':False,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Thisisanindexedpositiveopenwithrealpolynomialminors;noexplicitexpansionofthosehugedeterminantsisclaimed.','GeometricpointcountsandASsufficiencyatallclosedUvaluesremainseparateresearchobligations;thelength12schememayramify.','OutsideUvaluesarenotassertedNONAS.OtherformsandfullAS4OPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'indexeddiagonalclosedcandidatecoveragereplaymismatch'
