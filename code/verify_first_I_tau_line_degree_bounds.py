#!/usr/bin/env python3
"""Fresh determinant bounds from sparse assignment duals and QQ leading ranks.

No expansion of the1132 determinant,no RF solve,no modular factor claim.
Every graph inequality and all sparse scalar elimination steps are exact.
"""
import argparse,hashlib,itertools,json,os,resource,signal,subprocess,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_degree_bounds.json.gz'


def check_assignment(w,cells,degrees):
    n=len(degrees);assert len(w)==2;bounds=[]
    for mode,rec in enumerate(w):
        matching,u,v=rec['matching'],rec['row_dual'],rec['column_dual'];assert len(matching)==len(u)==len(v)==n and sorted(matching)==list(range(n))
        costs={(i,j):degrees[j]-hi if mode else lo for i,j,lo,hi in cells}
        assert all(u[i]+v[j]<=cost for(i,j),cost in costs.items()),'assignment dual inequality'
        actual=sum(costs[i,matching[i]]for i in range(n));assert actual==sum(u)+sum(v)==rec['cost'],'assignment primal/dual equality'
        bounds.append(sum(degrees)-actual if mode else actual)
    return bounds


def compute(generate=False):
    begin=time.monotonic();signal.alarm(360);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_tau_line_degree_bounds';work.mkdir(exist_ok=True)
    parent=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==parent['fresh_universal_source_sha256']
    keys=parent['original_source_columns'];rows=parent['original_monomial_rows'];n=len(keys);assert n==len(rows)==1132
    mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)};ri={where[m]:i for i,m in enumerate(rows)}
    columns=[{ri[r]:p for r,p in sources[k].items()if r in ri}for k in keys]
    cells=[(i,j,next(e for e,c in enumerate(p.coeffs())if c),p.degree())for j,col in enumerate(columns)for i,p in col.items()];assert len(cells)<=500000
    degrees=[max(p.degree()for p in col.values())for col in columns];assert sum(degrees)==1804
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
    if generate:
        graph=work/'assignment.txt'
        with graph.open('w')as f:
            f.write(f'{n} {len(cells)}\n')
            for row in cells:f.write(' '.join(map(str,row))+'\n')
        binary=work/'assignment';subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'code/first_I_tau_line_assignment.cpp'),'-o',str(binary)],check=True,timeout=30)
        with(work/'assignment.out').open('w')as log:subprocess.run([str(binary),str(graph),str(work/'assignments.txt')],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=125)
        data=list(map(int,(work/'assignments.txt').read_text().split()));pos=0;w=[]
        for mode in range(2):
            assert data[pos:pos+2]==[mode,n];cost=data[pos+2];pos+=3;table=data[pos:pos+3*n];pos+=3*n
            w.append({'cost':cost,'matching':table[0::3],'row_dual':table[1::3],'column_dual':table[2::3]})
        assert pos==len(data)
    else:w=archive(CERT)['two_exact_assignment_witnesses']
    low,high=check_assignment(w,cells,degrees);assert(low,high)==(359,681)
    bad=json.loads(json.dumps(w));i,j,lo,hi=cells[0];bad[0]['row_dual'][i]=lo-bad[0]['column_dual'][j]+1
    try:check_assignment(bad,cells,degrees)
    except AssertionError:pass
    else:raise AssertionError('corrupt actual graph dual was accepted')
    binary=work/'rank';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_tau_line_integer_leading_rank.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    matrices={};u0,v0=w[0]['row_dual'],w[0]['column_dual'];u1,v1=w[1]['row_dual'],w[1]['column_dual']
    matrices['zero']=[(i,j,int(p[u0[i]+v0[j]]))for j,col in enumerate(columns)for i,p in col.items()if u0[i]+v0[j]>=0 and p[u0[i]+v0[j]]]
    matrices['infinity']=[(i,j,int(p[-u1[i]+degrees[j]-v1[j]]))for j,col in enumerate(columns)for i,p in col.items()if -u1[i]+degrees[j]-v1[j]>=0 and p[-u1[i]+degrees[j]-v1[j]]]
    matrices['four']=[(i,j,int(p(4)))for j,col in enumerate(columns)for i,p in col.items()if p(4)]
    reports={}
    for label,matrix in matrices.items():
        path=work/(label+'.txt');report=work/(label+'_rank.json')
        with path.open('w')as f:
            f.write(f'{n} {len(matrix)}\n')
            for cell in matrix:f.write(' '.join(map(str,cell))+'\n')
        with(work/(label+'.out')).open('w')as log:r=subprocess.run([str(binary),str(path),str(report)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
        assert r.returncode==0,('bounded exact leading rank stopped',label,r.returncode)
        rep=json.loads(report.read_text());assert rep['status']=='EXACT_QQ_INTEGER_RANK_ALL_RESIDUAL_COLUMNS_ZERO'and rep['dimension']==n
        reports[label]={'matrix_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'nonzero_entries':len(matrix),'exact_elimination':rep};print('EXACT_WEIGHTED_RANK',label,rep['rank'],'seconds',time.monotonic()-begin,flush=True)
    order0=low+n-reports['zero']['exact_elimination']['rank'];degree=high-n+reports['infinity']['exact_elimination']['rank'];order4=n-reports['four']['exact_elimination']['rank'];order2=parent['tau2_vanishing_witness']['determinant_zero_order_lower_bound'];bound=degree-order0-order2-order4;assert 0<=bound<1792
    pins=['code/first_I_simple_xy_one_source.py','code/first_I_tau_line_assignment.cpp','code/first_I_tau_line_integer_leading_rank.cpp','code/first_I_constant_prefix_reverse.cpp','certificates/first_I_xy_one_tau_line_minor.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'EXACT_INDEXED_DETERMINANT_WEIGHTED_DEGREE_AND_ZERO_ORDERS','scope':parent['scope'],'two_exact_assignment_witnesses':w,'sparse_edges_checked':len(cells),'raw_degree_upper_bound':1804,'optimal_weighted_degree_upper_bound':high,'optimal_weighted_zero_order_lower_bound':low,'complete_QQ_weighted_leading_ranks':reports,'Delta_degree_upper_bound':degree,'Delta_zero_order_lower_bound':order0,'Delta_four_order_lower_bound':order4,'Delta_two_order_lower_bound':order2,'unprocessed_AS_linear_exception_count_upper_bound':bound,'actual_corrupt_dual_rejected':True,'fresh_universal_source_sha256':spec['fresh_source_sha256'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Delta is the exact same1132 indexed determinant,not a new sampled determinant.','No characteristic-zero factorization is inferred from modular experiments.','The remaining finite values,AS sufficiency at all tau,and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'degree',degree,'orders',order0,order2,order4,'remaining',bound,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute(args.generate)
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'exact determinant degree bound replay differs'
