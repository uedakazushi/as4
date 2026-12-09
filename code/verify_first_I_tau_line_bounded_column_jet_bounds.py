#!/usr/bin/env python3
"""Independent positive replay of bounded column jets;divisibility only.

Six coefficient jets,six shifts per place,600seconds whole,120seconds per
native kernel,2GiB,2m stored coefficients,40000bit coefficients.
"""
import argparse,hashlib,itertools,json,math,os,resource,signal,subprocess,time
from flint import fmpq,fmpq_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from verify_first_I_tau_line_degree_bounds import check_assignment
from verify_first_I_tau_line_determinant_jets import vectors,sparse_mul
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz'


def column_shift(M,R,free):
    n=len(M[0]);k=R.ncols();keep=[j for j in range(n)if j not in set(free)];assert len(keep)==n-k
    positions={j:h for h,j in enumerate(keep)};products=[sparse_mul(A,R)for A in M[1:]];out=[]
    for degree,A in enumerate(M[:-1]):
        N=[{positions[j]:fmpq(c)for j,c in row.items()if j in positions}for row in A];B=products[degree]
        for i in range(n):
            for h in range(k):
                if B[i,h]:N[i][n-k+h]=B[i,h]
        out.append(N)
    # A nonzero rational column scaling is a constant unit in QQ[[s]].
    den=[1]*n;content=[0]*n
    for A in out:
        for row in A:
            for j,c in row.items():den[j]=math.lcm(den[j],int(c.denominator))
    for A in out:
        for row in A:
            for j,c in row.items():content[j]=math.gcd(content[j],int(c*den[j]))
    scales=[fmpq(den[j],content[j]or 1)for j in range(n)]
    for A in out:
        for row in A:
            for j,c in row.items():
                value=c*scales[j];assert value.denominator==1 and abs(int(value)).bit_length()<=40000,'finite scalar gate';row[j]=int(value)
    assert sum(len(row)for A in out for row in A)<=2000000,'two million jet coefficient gate'
    return out,[str(c)for c in scales]


def compute(generate=False):
    begin=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_tau_line_bounded_column_jet_bounds';work.mkdir(exist_ok=True)
    parent=archive('certificates/first_I_tau_line_degree_bounds.json.gz');indexed=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');old={}if generate else archive(CERT)
    sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==parent['fresh_universal_source_sha256'];keys=indexed['original_source_columns'];rows=indexed['original_monomial_rows'];n=1132
    mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)};ri={where[m]:i for i,m in enumerate(rows)};columns=[{ri[r]:p for r,p in sources[k].items()if r in ri}for k in keys]
    cells=[(i,j,next(e for e,c in enumerate(p.coeffs())if c),p.degree())for j,col in enumerate(columns)for i,p in col.items()];degrees=[max(p.degree()for p in col.values())for col in columns];w=parent['two_exact_assignment_witnesses'];low,high=check_assignment(w,cells,degrees);assert(low,high)==(359,681)
    u,v=w[0]['row_dual'],w[0]['column_dual'];up,vp=w[1]['row_dual'],w[1]['column_dual'];jets={name:[[{}for i in range(n)]for d in range(7)]for name in['zero','infinity','two','four']}
    for j,col in enumerate(columns):
        for i,p in col.items():
            a=u[i]+v[j];b=-up[i]+degrees[j]-vp[j]
            for d in range(7):
                if a+d>=0 and p[a+d]:jets['zero'][d][i][j]=int(p[a+d])
                if b-d>=0 and p[b-d]:jets['infinity'][d][i][j]=int(p[b-d])
                for label,x in[('two',2),('four',4)]:
                    c=sum(int(p[e])*math.comb(e,d)*x**(e-d)for e in range(d,p.degree()+1))
                    if c:jets[label][d][i][j]=c
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=work/'kernels'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_tau_line_jet_kernels.cpp'),'/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0','-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    def native(label,step,M):
        path=work/(label+'_'+str(step)+'.txt');report=path.with_suffix('.json')
        with path.open('w')as f:
            f.write(f'{n} {sum(map(len,M))}\n')
            for i,row in enumerate(M):
                for j,c in sorted(row.items()):assert fmpq(c).denominator==1;f.write(f'{i} {j} {int(c)}\n')
        with path.with_suffix('.out').open('w')as log:r=subprocess.run([str(binary),str(path),str(report)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
        assert r.returncode==0,('bounded finite column jet stopped',label,step,r.returncode)
        rec=json.loads(report.read_text());return{k:rec[k]for k in['dimension','rank','free_columns','right_kernel_vectors']}
    records={};orders={};negative=False
    stopped=archive('research_inputs/first_I_tau_line_finite_jets_WIP.json.gz')['six_shift_zero_prefix']['kernel_records']
    for label,M in jets.items():
        stages=[];order=0
        for step in range(7):
            assert time.monotonic()-begin<600 and len(M)>=1
            if generate:
                rec={key:stopped[step][key]for key in['dimension','rank','free_columns','right_kernel_vectors']}if label=='zero'else native(label,step,M[0])
            else:rec=old['four_bounded_column_traces'][label]['stages'][step]['kernels']
            assert rec['dimension']==n;k=n-rec['rank'];assert 0<=k<=80
            stage={'kernels':rec,'jet_coefficient_count':sum(len(row)for A in M for row in A)}
            if not k:
                if not generate:assert native(label,step,M[0])==rec,'final exact full-rank replay'
                stage['final_constant_full_rank']=True;stages.append(stage);break
            R=vectors(rec['right_kernel_vectors'],n).transpose();free=rec['free_columns'];assert R.ncols()==len(free)==len(set(free))==k
            assert sparse_mul(M[0],R)==fmpq_mat(n,k),'fresh actual kernel product'
            assert fmpq_mat([[R[i,j]for j in range(k)]for i in free]).rank()==k,'constant column transform determinant'
            if not negative:
                i,j=next((i,j)for i,row in enumerate(M[0])for j in row);bad=fmpq_mat(R);bad[j,0]+=1;assert sparse_mul(M[0],bad)!=fmpq_mat(n,k);negative=True
            order+=k
            if len(M)==1 or step==6:
                stage['divisibility_only_no_further_shift']=True;stages.append(stage);break
            M,scales=column_shift(M,R,free);stage['nonzero_rational_column_units']=scales;stages.append(stage)
            print('EXACT_COLUMN_JET_SHIFT',label,step,'corank',k,'accumulated',order,'seconds',time.monotonic()-begin,flush=True)
        else:raise AssertionError('finite jet end not reached')
        records[label]={'stages':stages,'determinant_order_lower_bound':order,'order_is_exact':bool(stages[-1].get('final_constant_full_rank'))};orders[label]=order;print('CERTIFIED_COLUMN_JET_LOWER_BOUND',label,order,'seconds',time.monotonic()-begin,flush=True)
    degree=high-orders['infinity'];zero=low+orders['zero'];two,four=orders['two'],orders['four'];bound=degree-zero-two-four;assert 0<=bound<197
    pins=['code/first_I_simple_xy_one_source.py','code/verify_first_I_tau_line_degree_bounds.py','code/verify_first_I_tau_line_determinant_jets.py','code/verify_first_I_tau_line_finite_column_jets.py','research_inputs/first_I_tau_line_finite_jets_WIP.json.gz','code/first_I_tau_line_jet_kernels.cpp','code/first_I_constant_prefix_reverse.cpp','certificates/first_I_tau_line_degree_bounds.json.gz','certificates/first_I_xy_one_tau_line_minor.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'POSITIVE_BOUNDED_QQ_COLUMN_JET_DEGREE_AND_ZERO_ORDER_BOUNDS','scope':parent['scope'],'four_bounded_column_traces':records,'Delta_degree_upper_bound':degree,'Delta_zero_order_lower_bound':zero,'Delta_two_order_lower_bound':two,'Delta_four_order_lower_bound':four,'unprocessed_AS_linear_exception_count_upper_bound':bound,'fresh_universal_source_sha256':spec['fresh_source_sha256'],'actual_corrupt_kernel_column_rejected':negative,'all_kernel_products_and_constant_transform_units_exact':True,'all_completed_full_rank_QQ_replays_exact':True,'stopped_zero_input_replayed_without_native_rerun_or_extra_shift':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['At most six shifts;nonzero final kernels give lower bounds only.The stopped zero input uses saved kernels and no further shift.','All units used to shift columns are nonzero rational constants,not parameter denominators.','Remaining finite values,AS sufficiency at all tau,and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'degree',degree,'orders',zero,two,four,'remaining',bound,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute(args.generate)
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'bounded positive column jet replay mismatch'
