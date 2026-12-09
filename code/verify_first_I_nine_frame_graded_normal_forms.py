#!/usr/bin/env python3
"""New nine-coordinate AS coefficient quotient,complete degrees2 and3.

Actual source identities and a nonzero rational minor prove generic ranks.
The dimensions reported are of the commutative coefficient ring,not A_n.
"""
import argparse,hashlib,itertools,json,os,resource,signal,subprocess,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_tau_line_AS_frame import quadrics,FREE
from first_I_nine_graded_normal_forms import encoded,clear_columns,point_trace,write_input,read_history,normal_form,check,minor_polynomial
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_nine_frame_graded_normal_forms.json.gz'


def encode(p):return list(map(str,p.coeffs()))


def compute():
    begin=time.monotonic();signal.alarm(300);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_nine_frame_graded_normal_forms';work.mkdir(exist_ok=True);L,E,Q,spec=quadrics(work)
    A=[[row[j]for j in[2,5,10]]for row in L];det=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);assert det==fmpq(8,3)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=work/'prefix';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_nine_graded_polynomial_prefix.cpp'),'/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0','-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    records={}
    for degree in[2,3]:
        folder=work/('degree'+str(degree));folder.mkdir(exist_ok=True);rows=[encoded(tuple(w.count(i)for i in range(9)))for w in itertools.combinations_with_replacement(range(9),degree)]
        raw=Q
        if degree==3:
            raw=[]
            for q in Q:
                for i in range(9):
                    col={}
                    for m,p in q.items():ex=list(m);ex[i]+=1;col[tuple(ex)]=p
                    raw.append(col)
        columns,scales=clear_columns(raw);trace=point_trace(columns);expected=15 if degree==2 else 118;assert len(trace)==expected
        path=folder/'source.bin';write_input(path,columns);pp=folder/'pivots.txt';pp.write_text('1009 '+str(len(trace))+'\n'+''.join(str(c)+' '+str(r)+'\n'for c,r in trace))
        with(folder/'native.out').open('w')as log:r=subprocess.run([str(binary),str(path),str(pp),str(folder)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
        assert r.returncode==0,('bounded new nine-coordinate polynomial source rank stopped',degree,r.returncode)
        history=read_history(folder/'pivot_history.bin',trace,len(columns));free,D,N=normal_form(rows,history);check(columns,rows,free,D,N,trace);F,factors=minor_polynomial(folder/'minor_factors.txt');assert F and F(5)
        assert len(free)==(30 if degree==2 else 47);record={'original_source_count':len(columns),'original_monomial_rows':rows,'source_constant_clearings':scales,'complete_generic_rank':expected,'commutative_coefficient_quotient_dimension':len(free),'normal_form_free_monomials':free,'common_NF_denominator':encode(D),'positive_integer_NF_numerators':[[encode(p)for p in row]for row in N],'all_original_polynomial_source_identities_exact':True,'all_free_basis_images_exact':True,'original_rational_minor_at_tau5_rank':expected,'actual_corrupt_NF_coefficient_rejected':True,'original_selected_minor_witness_up_to_QQ_unit':encode(F),'original_selected_minor_factors':factors,'native_complete_rank_report':json.loads((folder/'native_rank.json').read_text()),'source_input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'pivot_source_keys_and_original_rows':trace};records[str(degree)]=record
        print('EXACT_NEW_NINE_COEFFICIENT_NF',degree,'dimension',len(free),'Ddegree',D.degree(),'rank_minor_factors',[(v['factor'],v['multiplicity'])for v in factors],'seconds',time.monotonic()-begin,flush=True)
    pins=['code/first_I_tau_line_AS_frame.py','code/first_I_nine_graded_normal_forms.py','code/first_I_nine_graded_polynomial_prefix.cpp','code/exact_univariate_polynomial_module_rank.cpp','code/first_I_simple_xy_one_source.py','certificates/first_I_tau_line_H53_three_linears.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'EXACT_GLOBAL_NINE_AS_KERNEL_AND_GENERIC_COEFFICIENT_NORMAL_FORMS_DEGREES2_3','scope':'x=y=1,tau=t^2,phase-adjusted threeL kernel;AS necessity at nonzero tau!=4 by the adopted theorem;coefficient ranks overQQ(tau)','constant_linear_minor':'8/3','constant_pivot_original_indices':[2,5,10],'free_original_phase_indices':FREE,'global_original_threeL_polynomial_matrix':[[encode(p)for p in row]for row in L],'global_kernel_frame':[[encode(p)for p in row]for row in E],'all_parameter_linear_kernel_rank':3,'kernel_frame_has_no_parameter_denominator':True,'two_complete_coefficient_graded_records':records,'fresh_universal_source_sha256':spec['fresh_source_sha256'],'not_noncommutative_algebra_Hilbert_dimensions':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The degree2/3 dimensions30/47 belong to the commutative coefficient ring,not the noncommutative algebra.','Generic coefficient ranks extend as upper bounds to every closed tau.Exact closed rank is asserted only where the displayed original minor is nonzero.','All AS sufficiency and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'new nine-coordinate coefficient quotient replay differs'
