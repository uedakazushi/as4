#!/usr/bin/env python3
"""Positive first jets of the second original minor;no extra old-zero shift."""
import argparse,hashlib,itertools,json,os,resource,signal,subprocess,time
from flint import fmpq_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from verify_first_I_tau_line_degree_bounds import check_assignment
from verify_first_I_tau_line_determinant_jets import check_kernels,sparse_mul
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_second_minor_jets.json.gz'


def compute(generate=False):
    begin=time.monotonic();signal.alarm(360);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_tau_line_second_minor_jets';work.mkdir(exist_ok=True);old={}if generate else archive(CERT)
    parent=archive('certificates/first_I_tau_line_two_minor_gcd.json.gz');indexed=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');first=archive('certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz');sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==indexed['fresh_universal_source_sha256'];n=1132
    selection='research_inputs/first_I_tau_line_alternate_rows_selection.txt';alt=list(map(int,(ROOT/selection).read_text().split()));pivots=list(map(int,(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt').read_text().split()));keys=indexed['original_source_columns'];rows=pivots[3::2]+alt[309:];assert len(set(rows))==n
    mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)};ri={where[m]:i for i,m in enumerate(rows)};columns=[{ri[r]:p for r,p in sources[k].items()if r in ri}for k in keys]
    degrees=[max(p.degree()for p in col.values())for col in columns];cells=[(i,j,next(e for e,c in enumerate(p.coeffs())if c),p.degree())for j,col in enumerate(columns)for i,p in col.items()];w=parent['second_minor_assignment_witnesses'];low,_=check_assignment(w,cells,degrees);assert low==370;u,v=w[0]['row_dual'],w[0]['column_dual'];jets={label:[[{}for i in range(n)]for d in range(2)]for label in['zero','two','four']}
    for j,col in enumerate(columns):
        for i,p in col.items():
            a=u[i]+v[j]
            for d in range(2):
                if a+d>=0 and p[a+d]:jets['zero'][d][i][j]=int(p[a+d])
            for label,x in[('two',2),('four',4)]:
                for d,c in enumerate([p(x),p.derivative()(x)]):
                    if c:jets[label][d][i][j]=int(c)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=work/'kernels'
    if generate:subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_tau_line_jet_kernels.cpp'),'/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0','-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    reports={};orders={};negative=False
    for label,M in jets.items():
        if generate:
            path=work/(label+'.txt');report=path.with_suffix('.json')
            with path.open('w')as f:
                f.write(f'{n} {sum(map(len,M[0]))}\n')
                for i,row in enumerate(M[0]):
                    for j,c in sorted(row.items()):f.write(f'{i} {j} {c}\n')
            with path.with_suffix('.out').open('w')as log:r=subprocess.run([str(binary),str(path),str(report)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
            assert r.returncode==0,('bounded second first-jet stop',label,r.returncode);record=json.loads(report.read_text())
        else:record=old['three_second_minor_jet_records'][label]['kernels']
        L,R=check_kernels(M[0],record);k=R.ncols();H=L*sparse_mul(M[1],R);rank=H.rank();order=2*k-rank;orders[label]=order;reports[label]={'kernels':record,'first_jet_obstruction_matrix':[[str(H[i,j])for j in range(k)]for i in range(k)],'first_jet_obstruction_rank':rank,'determinant_order_lower_bound':order}
        if not negative:
            i,j=next((i,j)for i,row in enumerate(M[0])for j in row);bad=fmpq_mat(R);bad[j,0]+=1;assert sparse_mul(M[0],bad)!=fmpq_mat(n,k);negative=True
        print('SECOND_MINOR_POSITIVE_FIRST_JET',label,'corank',k,'Hrank',rank,'order',order,'seconds',time.monotonic()-begin,flush=True)
    second=[low+orders['zero'],orders['two'],orders['four']];known=[first['Delta_zero_order_lower_bound'],first['Delta_two_order_lower_bound'],first['Delta_four_order_lower_bound']];common=[min(a,b)for a,b in zip(second,known)];bound=parent['modular_gcd_degree_bound_for_char0_gcd']-sum(common);assert 0<=bound<parent['unprocessed_AS_linear_exception_count_upper_bound']
    pins=[selection,'code/first_I_simple_xy_one_source.py','code/verify_first_I_tau_line_degree_bounds.py','code/verify_first_I_tau_line_determinant_jets.py','code/first_I_tau_line_jet_kernels.cpp','code/first_I_constant_prefix_reverse.cpp','certificates/first_I_tau_line_two_minor_gcd.json.gz','certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz','certificates/first_I_xy_one_tau_line_minor.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'POSITIVE_SECOND_ORIGINAL_MINOR_FIRST_JET_COMMON_SUPPORT_BOUND','scope':parent['scope'],'three_second_minor_jet_records':reports,'second_minor_zero_two_four_order_lower_bounds':second,'common_known_zero_orders':common,'char0_common_gcd_degree_upper_bound':505,'unprocessed_AS_linear_exception_count_upper_bound':bound,'all_fresh_original_kernel_products_exact':True,'all_left_right_kernel_independence_exact':True,'actual_corrupt_kernel_rejected':negative,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The second minor is a different closed-polynomial input.The stopped first-minor six-shift zero method is not resumed.','These are positive low-jet bounds,not lifted modular factors.','All remaining coefficient values,AS sufficiency,and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'commonorders',common,'remaining',bound,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute(args.generate)
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'second-original-minor first-jet replay mismatch'
