#!/usr/bin/env python3
"""At most three shifts on the SECOND minor,using positive saved kernels.

Different input from the stopped six-shift first-minor zero problem.
Only prescribed divisibility thresholds are sought,not exact valuations.
"""
import argparse,hashlib,itertools,json,math,os,resource,signal,subprocess,time
from flint import fmpq_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from verify_first_I_tau_line_second_minor_jets import compute as replay_first_jets
from verify_first_I_tau_line_determinant_jets import vectors,sparse_mul
from verify_first_I_tau_line_finite_column_jets import column_shift
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_two_minor_short_bounds.json.gz'


def compute(generate=False):
    begin=time.monotonic();signal.alarm(480);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));parent=replay_first_jets(False);signal.alarm(max(1,int(480-time.monotonic()+begin)));work=ROOT/'work/first_I_tau_line_two_minor_short_bounds';work.mkdir(exist_ok=True);old={}if generate else archive(CERT)
    indexed=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');gcd=archive('certificates/first_I_tau_line_two_minor_gcd.json.gz');first=archive('certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz');sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==indexed['fresh_universal_source_sha256'];n=1132
    altpath='research_inputs/first_I_tau_line_alternate_rows_selection.txt';alt=list(map(int,(ROOT/altpath).read_text().split()));piv=list(map(int,(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt').read_text().split()));rows=piv[3::2]+alt[309:];keys=indexed['original_source_columns'];mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)};ri={where[m]:i for i,m in enumerate(rows)}
    w=gcd['second_minor_assignment_witnesses'][0];u,v=w['row_dual'],w['column_dual'];jets={label:[[{}for i in range(n)]for d in range(4)]for label in['zero','four']}
    for j,k in enumerate(keys):
        for r,p in sources[k].items():
            if r not in ri:continue
            i=ri[r];a=u[i]+v[j]
            for d in range(4):
                if a+d>=0 and p[a+d]:jets['zero'][d][i][j]=int(p[a+d])
                c=sum(int(p[e])*math.comb(e,d)*4**(e-d)for e in range(d,p.degree()+1))
                if c:jets['four'][d][i][j]=c
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=work/'kernels'
    if generate:subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_tau_line_jet_kernels.cpp'),'/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0','-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    def native(label,step,M):
        path=work/(label+'_'+str(step)+'.txt');report=path.with_suffix('.json')
        with path.open('w')as f:
            f.write(f'{n} {sum(map(len,M))}\n')
            for i,row in enumerate(M):
                for j,c in sorted(row.items()):f.write(f'{i} {j} {c}\n')
        with path.with_suffix('.out').open('w')as log:r=subprocess.run([str(binary),str(path),str(report)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
        assert r.returncode==0,('bounded second-minor short trace stop',label,step,r.returncode);rec=json.loads(report.read_text());return{key:rec[key]for key in['dimension','rank','free_columns','right_kernel_vectors']}
    traces={};bounds={};thresholds={'zero':22,'four':46}
    for label,M in jets.items():
        stages=[];order=0
        for step in range(4):
            if not generate:record=old['second_minor_two_short_traces'][label]['stages'][step]['kernels']
            elif not step:record={key:parent['three_second_minor_jet_records'][label]['kernels'][key]for key in['dimension','rank','free_columns','right_kernel_vectors']}
            else:record=native(label,step,M[0])
            k=n-record['rank'];assert 0<k<=80;R=vectors(record['right_kernel_vectors'],n).transpose();free=record['free_columns'];assert R.ncols()==len(free)==len(set(free))==k and sparse_mul(M[0],R)==fmpq_mat(n,k)
            assert fmpq_mat([[R[i,j]for j in range(k)]for i in free]).rank()==k
            order+=k;stage={'kernels':record,'jet_coefficient_count':sum(len(row)for A in M for row in A)}
            if order>=thresholds[label]:stage['threshold_reached_without_another_shift']=True;stages.append(stage);break
            assert step<3 and len(M)>1,'three shifts exhausted;do not increase cap';M,scales=column_shift(M,R,free);stage['nonzero_rational_column_units']=scales;stages.append(stage)
        else:raise AssertionError('short trace not completed')
        traces[label]={'stages':stages,'determinant_order_lower_bound':order,'completed_shift_count':len(stages)-1};bounds[label]=order;print('SECOND_MINOR_SHORT_POSITIVE_BOUND',label,'coranks',[n-s['kernels']['rank']for s in stages],'order',order,'seconds',time.monotonic()-begin,flush=True)
    second0=370+bounds['zero'];second4=bounds['four'];common=[min(first['Delta_zero_order_lower_bound'],second0),parent['common_known_zero_orders'][1],min(first['Delta_four_order_lower_bound'],second4)];bound=gcd['modular_gcd_degree_bound_for_char0_gcd']-sum(common);assert 0<=bound<parent['unprocessed_AS_linear_exception_count_upper_bound']
    pins=[altpath,'code/verify_first_I_tau_line_second_minor_jets.py','code/verify_first_I_tau_line_finite_column_jets.py','code/verify_first_I_tau_line_determinant_jets.py','code/first_I_tau_line_jet_kernels.cpp','code/first_I_constant_prefix_reverse.cpp','code/first_I_simple_xy_one_source.py','certificates/first_I_tau_line_second_minor_jets.json.gz','certificates/first_I_tau_line_two_minor_gcd.json.gz','certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz','certificates/first_I_xy_one_tau_line_minor.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'POSITIVE_SECOND_MINOR_SHORT_COLUMN_TRACES_REDUCE_COMMON_SUPPORT','scope':parent['scope'],'second_minor_two_short_traces':traces,'all_three_first_jet_products_independently_replayed':True,'second_minor_zero_four_order_lower_bounds':[second0,second4],'common_known_zero_orders':common,'char0_common_gcd_degree_upper_bound':505,'unprocessed_AS_linear_exception_count_upper_bound':bound,'all_right_kernel_products_and_basis_minors_exact':True,'old_first_minor_zero_six_shift_stop_untouched':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['At most three shifts per second-minor input;the first-minor stopped zero method is not resumed.','Only lower bounds are claimed after reaching thresholds.No exact local-order assertion is made.','Remaining finite values,AS sufficiency,and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'commonorders',common,'remaining',bound,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute(args.generate)
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'second-minor short positive-bound replay mismatch'
