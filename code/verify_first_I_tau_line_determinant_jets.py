#!/usr/bin/env python3
"""Exact low jets of the original determinant,using full rational kernels.

Every kernel,independence,image solve and jet obstruction is directly
multiplied against fresh original coefficients.No modular inference.
"""
import argparse,hashlib,itertools,json,os,resource,signal,subprocess,time
from flint import fmpq,fmpq_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from verify_first_I_tau_line_degree_bounds import check_assignment
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_determinant_jets.json.gz'


def vectors(data,n):
    out=fmpq_mat(len(data),n)
    for j,row in enumerate(data):
        seen=set()
        for i,c in row:assert 0<=i<n and i not in seen and fmpq(c);seen.add(i);out[j,i]=fmpq(c)
    return out


def sparse_mul(M,R):
    n=len(M);assert R.nrows()==n;ans=fmpq_mat(n,R.ncols())
    for low in range(0,n,192):
        block=fmpq_mat([[row.get(j,0)for j in range(n)]for row in M[low:low+192]])*R
        for i in range(block.nrows()):
            for j in range(block.ncols()):ans[low+i,j]=block[i,j]
    return ans


def transpose(M):
    out=[{}for row in M]
    for i,row in enumerate(M):
        for j,c in row.items():out[j][i]=c
    return out


def check_kernels(M,record):
    n=len(M);k=n-record['rank'];assert record['dimension']==n and 0<k<=80
    R=vectors(record['right_kernel_vectors'],n).transpose();L=vectors(record['left_kernel_vectors'],n);assert R.ncols()==L.nrows()==k
    assert sparse_mul(M,R)==fmpq_mat(n,k),'actual right kernel product'
    assert sparse_mul(transpose(M),L.transpose())==fmpq_mat(n,k),'actual left kernel product'
    freec,freer=record['free_columns'],record['free_rows'];assert len(freec)==len(set(freec))==len(freer)==len(set(freer))==k
    assert fmpq_mat([[R[i,j]for j in range(k)]for i in freec]).rank()==k
    assert fmpq_mat([[L[i,j]for j in freer]for i in range(k)]).rank()==k
    return L,R


def compute(generate=False):
    begin=time.monotonic();signal.alarm(360);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_tau_line_determinant_jets';work.mkdir(exist_ok=True)
    parent=archive('certificates/first_I_tau_line_degree_bounds.json.gz');indexed=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');old={}if generate else archive(CERT)
    sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==parent['fresh_universal_source_sha256']==indexed['fresh_universal_source_sha256']
    keys=indexed['original_source_columns'];rows=indexed['original_monomial_rows'];n=len(keys);assert n==len(rows)==1132
    mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)};ri={where[m]:i for i,m in enumerate(rows)};columns=[{ri[r]:p for r,p in sources[k].items()if r in ri}for k in keys]
    cells=[(i,j,next(e for e,c in enumerate(p.coeffs())if c),p.degree())for j,col in enumerate(columns)for i,p in col.items()];degrees=[max(p.degree()for p in col.values())for col in columns];w=parent['two_exact_assignment_witnesses'];low,high=check_assignment(w,cells,degrees);assert(low,high)==(359,681)
    u,v=w[0]['row_dual'],w[0]['column_dual'];up,vp=w[1]['row_dual'],w[1]['column_dual'];jets={name:[[{}for i in range(n)]for d in range(3 if name=='zero'else 2)]for name in['zero','infinity','two','four']}
    for j,col in enumerate(columns):
        for i,p in col.items():
            a=u[i]+v[j];b=-up[i]+degrees[j]-vp[j]
            for d in range(3):
                if a+d>=0 and p[a+d]:jets['zero'][d][i][j]=int(p[a+d])
            for d in range(2):
                if b-d>=0 and p[b-d]:jets['infinity'][d][i][j]=int(p[b-d])
            for label,x in[('two',2),('four',4)]:
                for d,c in enumerate([p(x),p.derivative()(x)]):
                    if c:jets[label][d][i][j]=int(c)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=work/'kernels'
    if generate:subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_tau_line_jet_kernels.cpp'),'/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0','-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    def native(label,rhs=None):
        matrix=work/(label+'.txt');report=work/(label+('_solve'if rhs is not None else '_kernels')+'.json')
        with matrix.open('w')as f:
            M=jets[label][0];f.write(f'{n} {sum(map(len,M))}\n')
            for i,row in enumerate(M):
                for j,c in sorted(row.items()):f.write(f'{i} {j} {c}\n')
        cmd=[str(binary),str(matrix),str(report)]
        if rhs is not None:
            rhsfile=work/'right_hand_side.txt'
            with rhsfile.open('w')as f:
                f.write(f'{n} {rhs.ncols()}\n')
                for j in range(rhs.ncols()):
                    for i in range(n):f.write(str(rhs[i,j])+'\n')
            cmd.append(str(rhsfile))
        with report.with_suffix('.out').open('w')as log:r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
        assert r.returncode==0,('bounded kernel stage stopped',label,r.returncode);return json.loads(report.read_text())
    reports={};values={}
    for label,M in jets.items():
        record=native(label)if generate else old['four_exact_jet_records'][label]['kernels'];L,R=check_kernels(M[0],record);k=R.ncols();H=L*sparse_mul(M[1],R);r=H.rank();order=2*k-r
        jet={'kernels':record,'first_obstruction_rank':r,'first_obstruction_matrix':[[str(H[i,j])for j in range(k)]for i in range(k)],'determinant_order_lower_bound':order}
        if label=='zero'and not r:
            rhs=-sparse_mul(M[1],R)
            if generate:
                extra=native(label,rhs);assert all(extra[key]==record[key]for key in record if key!='particular_solution_vectors');sol=extra['particular_solution_vectors']
            else:sol=old['four_exact_jet_records'][label]['first_order_kernel_lifts']
            X=vectors(sol,n).transpose();assert X.nrows()==n and X.ncols()==k and sparse_mul(M[0],X)==rhs,'exact first-order kernel lift'
            H2=L*(sparse_mul(M[2],R)+sparse_mul(M[1],X));r2=H2.rank();order=3*k-r2
            jet.update(first_order_kernel_lifts=sol,second_obstruction_rank=r2,second_obstruction_matrix=[[str(H2[i,j])for j in range(k)]for i in range(k)],determinant_order_lower_bound=order)
            # A genuine nonzero coefficient of the lifted vector is changed.
            altered=fmpq_mat(X);altered[0,0]+=1
            if sparse_mul(M[0],altered)==rhs:
                i,j=next((i,j)for i,row in enumerate(M[0])for j in row);altered=fmpq_mat(X);altered[j,0]+=1
            assert sparse_mul(M[0],altered)!=rhs,'corrupt actual kernel lift accepted'
        reports[label]=jet;values[label]=order;print('EXACT_DETERMINANT_JET',label,'corank',k,'H1rank',r,'order',order,'seconds',time.monotonic()-begin,flush=True)
    degree=high-values['infinity'];order0=low+values['zero'];order2=values['two'];order4=values['four'];bound=degree-order0-order2-order4;assert bound<197 and bound>=0
    pins=['code/first_I_simple_xy_one_source.py','code/verify_first_I_tau_line_degree_bounds.py','code/first_I_tau_line_jet_kernels.cpp','code/first_I_constant_prefix_reverse.cpp','certificates/first_I_tau_line_degree_bounds.json.gz','certificates/first_I_xy_one_tau_line_minor.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'EXACT_HIGHER_DETERMINANT_JETS_FROM_FULL_RATIONAL_KERNELS','scope':parent['scope'],'four_exact_jet_records':reports,'Delta_degree_upper_bound':degree,'Delta_zero_order_lower_bound':order0,'Delta_two_order_lower_bound':order2,'Delta_four_order_lower_bound':order4,'unprocessed_AS_linear_exception_count_upper_bound':bound,'all_fresh_original_left_right_kernel_products_exact':True,'all_kernel_basis_independence_exact':True,'all_first_order_kernel_lifts_exact':True,'actual_corrupt_kernel_lift_rejected':True,'fresh_universal_source_sha256':spec['fresh_source_sha256'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['No characteristic-zero assertion is obtained by lifting a modular factorization.','The determinant is the original1132 indexed minor,not a jet matrix determinant substituted for it.','All remaining coefficient values,AS sufficiency at all tau,and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'degree',degree,'orders',order0,order2,order4,'remaining',bound,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute(args.generate)
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'higher determinant jet replay mismatch'
