#!/usr/bin/env python3
"""Fresh originals,unit prefix and independent full polynomial membership.

Uses saved positive field coordinates.No p-adic search is repeated.
All537 residual rows and real weight/nonminor-row corruptions are checked.
"""
import argparse,hashlib,json,resource,signal,subprocess,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_tau_line_H53_inputs import rebuild,write_weights
from fixed_certificate_archive import write_new_archive
PL1='research_inputs/first_I_tau_line_H53_PL1_positive_WIP.json.gz'
PL2='research_inputs/first_I_tau_line_H53_PL2_positive.json.gz'
CERT='certificates/first_I_tau_line_H53_three_linears.json.gz'


def compute():
    begin=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));data=archive(PL1);second=archive(PL2);assert second['target_key']==1667 and len(second['positive_coefficients'])==304*53
    for path,h in data['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,('H53 pinned source mismatch',path)
    work=ROOT/'work/first_I_tau_line_H53_three_linears';fresh=rebuild(work,data);assert fresh['unit_report']==data['fresh_unit_prefix_report'];model=data['field_model'];rows=model['all537_original_residual_rows'];outside=next(row for i,row in enumerate(rows)if i not in set(model['selected_row_positions']))
    assert len(model['selected_row_positions'])==304 and outside not in{rows[i]for i in model['selected_row_positions']}
    binary=work/'positive';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_tau_line_H53_positive_replay.cpp'),'/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0','-lgmp','-o',str(binary)],env=fresh['env'],check=True,timeout=30)
    weights={1666:work/'PL1_weights.tsv',1667:work/'PL2_weights.tsv'};write_weights(weights[1666],data['PL1_coefficients']);write_weights(weights[1667],second['positive_coefficients']);reports=[]
    for target in[1666,1667]:
        report=work/('target'+str(target)+'.json');logpath=report.with_suffix('.out')
        if report.exists():report.unlink()
        with logpath.open('w')as log:r=subprocess.run([str(binary),str(fresh['residual']),str(fresh['field']),str(weights[target]),str(fresh['rows']),str(target),str(report),'positive'],stdout=log,stderr=subprocess.STDOUT,env=fresh['env'],timeout=130)
        assert r.returncode==0,('bounded full original H53 polynomial product stopped',target,r.returncode)
        rec=json.loads(report.read_text());assert rec['status']=='EXACT_H53_INTEGER_POLYNOMIAL_REPLAY_ALL_DECLARED_ROWS'and rec['rows']==537 and rec['sources']==304 and rec['field_degree']==53 and rec['target']==target and rec['all_exact_field_rows_zero'];reports.append(rec);print('FRESH_H53_POSITIVE_ALL537',target,'D_bits',rec['common_denominator_bits'],'seconds',time.monotonic()-begin,flush=True)
    controls=[]
    for label,mode in[('actual_weight','weight'),('actual_nonminor_row','rhs:'+str(outside))]:
        report=work/(label+'.json');logpath=report.with_suffix('.out')
        if report.exists():report.unlink()
        with logpath.open('w')as log:r=subprocess.run([str(binary),str(fresh['residual']),str(fresh['field']),str(weights[1666]),str(fresh['rows']),'1666',str(report),mode],stdout=log,stderr=subprocess.STDOUT,env=fresh['env'],timeout=130)
        assert r.returncode!=0 and not report.exists()and'actual nonzero original field row'in logpath.read_text(),('control did not prove mathematical rejection',label,r.returncode)
        controls.append({'actual_control':label,'expected_nonzero_field_row_rejected':True});print('H53_ACTUAL_CORRUPTION_REJECTED',label,'seconds',time.monotonic()-begin,flush=True)
    pins=[PL1,PL2,'code/first_I_tau_line_H53_inputs.py','code/first_I_tau_line_H53_unit_prefix.cpp','code/first_I_tau_line_H53_positive_replay.cpp','code/first_I_simple_xy_one_source.py','code/exact_univariate_polynomial_module_rank.cpp','code/first_I_constant_prefix_reverse.cpp','certificates/first_I_tau_line_explicit_exception_polynomial.json.gz','certificates/first_I_tau_line_exception_factors_irreducible.json.gz','certificates/first_I_simple_tau2_arithmetic_AS.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'H53_ALL_ORIGINAL_THREE_LINEARS_NECESSARY_AND_NONZERO_TAU_LINE_AS_NECESSITY_COMPLETE','field_scope':'all53 roots of the explicit irreducible H53,originalrank6/Punit candidates,both scalar signs and both t signs','combined_scope':'x=y=1,tau=t^2!=0,4:all AS candidates satisfy threeL;at tau!=2 all originalrank6/Punit candidates satisfy threeL;at2 AS necessity only','fresh_original_source_sha256':data['fresh_universal_source_sha256'],'fresh_complete_selected_residual_sha256':fresh['fresh_residual_sha256'],'exact_prefix_unit_checks':fresh['unit_report'],'two_full537_row_integer_polynomial_reports':reports,'actual_negative_controls':controls,'all_original1365_coefficients_covered_by_prefix_and_full537_replay':True,'remaining_nonzero_tau_values_for_AS_threeL_necessity':0,'p_adic_reconstruction_used_only_for_discovery_not_reexecuted':True,'full_AS4_classification':False,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The original tau2 degree4 PL1 nonmembership and its two NONAS points are retained.','This completes threeL AS necessity on the nonzero simple tau line,not all tau AS sufficiency,isomorphisms,or fullAS4.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'full H53/nonzero tau necessity replay mismatch'
