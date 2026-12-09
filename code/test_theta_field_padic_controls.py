#!/usr/bin/env python3
"""All four residual workers, nonconstant ell1, and actual corruptions."""
import json,os,subprocess,random
from fractions import Fraction
from pathlib import Path
from first_I_reflected_regular_points import ROOT

def run(signed128=False,extension=False,fixed256=False,aggregate=False,residual192=False,shared=False,avx2=False,evaluation=False,split=False,batched=False):
    assert not(signed128 and fixed256)and(not aggregate or extension)and(not residual192 or fixed256)
    assert not avx2 or(extension and shared and residual192)
    assert not evaluation or(extension and aggregate and shared and residual192 and not avx2)
    assert not split or evaluation
    assert not batched or split
    scratch=ROOT/('work/first_I_theta_controls'+('_signed128'if signed128 else '')+('_fixed256'if fixed256 else '')+('_fq'if extension else '')+('_aggregate'if aggregate else '')+('_res192'if residual192 else '')+('_shared'if shared else '')+('_avx2'if avx2 else '')+('_evaluation'if evaluation else '')+('_split128'if split else '')+('_batched'if batched else ''));scratch.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy();inc=env.get('AS4_FLINT_INCLUDE','/tmp/as4-singular/usr/include');lib=env.get('AS4_FLINT_LIBRARY','/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0');env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','')
    if residual192:
        test=scratch/'test192';subprocess.run(['g++','-O2','-std=c++17','-I'+env.get('AS4_BOOST_INCLUDE','/tmp/as4-boost/usr/include'),str(ROOT/'code/test_first_I_residual192.cpp'),'-o',str(test)],check=True,timeout=30,env=env);subprocess.run([str(test)],check=True,timeout=10,env=env)
    if batched:
        test=scratch/'test_grouped';subprocess.run(['g++','-O2','-std=c++17','-I'+inc,str(ROOT/'code/test_first_I_grouped_reconstruction.cpp'),lib,'-lgmp','-o',str(test)],check=True,timeout=30,env=env);subprocess.run([str(test)],check=True,timeout=10,env=env)
    if evaluation:
        test=scratch/'test_evaluation';subprocess.run(['g++','-O2','-std=c++17','-pthread','-I'+inc,str(ROOT/'code/test_first_I_fq_evaluation.cpp'),lib,'-lgmp','-o',str(test)],check=True,timeout=30,env=env);subprocess.run([str(test)],check=True,timeout=45,env=env)
    if shared:
        test=scratch/'test_shared';subprocess.run(['g++','-O2','-std=c++17','-I'+inc,str(ROOT/'code/test_first_I_shared_denominator.cpp'),lib,'-lgmp','-o',str(test)],check=True,timeout=30,env=env);subprocess.run([str(test)],check=True,timeout=10,env=env)
    binary=scratch/'solve';subprocess.run(['g++','-O2','-std=c++17','-pthread']+(['-DAS4_THETA_SIGNED128']if signed128 else [])+(['-DAS4_THETA_FIXED256','-I'+env.get('AS4_BOOST_INCLUDE','/tmp/as4-boost/usr/include')]if fixed256 else [])+(['-DAS4_EXTENSION_MATRICES']if extension else [])+(['-DAS4_AGGREGATE_FIELDS']if aggregate else [])+(['-DAS4_THETA_RESIDUAL192']if residual192 else [])+(['-DAS4_SHARED_DENOMINATOR']if shared else [])+(['-DAS4_FQ_AVX2']if avx2 else [])+(['-DAS4_FQ_EVALUATION']if evaluation else [])+(['-DAS4_THETA_SPLIT_ACCUM128']if split else [])+(['-DAS4_THETA_BATCHED_RECONSTRUCTION']if batched else [])+['-I'+inc,str(ROOT/'code/first_I_theta_field_padic.cpp'),lib,'-lgmpxx','-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    outcomes=[];scale=1<<(160 if residual192 else 60 if signed128 else 180 if fixed256 else 300)
    for case in ['positive','outside_selected_row_changed','CRT_changed']+(['source_coefficient_too_wide']if split else []):
        out=scratch/case;out.mkdir(exist_ok=True)
        files={'header.txt':'13 5 4 2 3 5000 32 10 16 2\n','g.txt':'1 0 1\n','ell.txt':'1 -1\n2 2 1\n','rows.txt':'0 1 2 3\n','factors.txt':'1 8 1\n1 5 1\n','crt.txt':'7 4\n7 9\n'}
        files['source.txt']=''.join(f'{row} {i} {j} 1 {v*scale}\n'for i,a in enumerate([2,3,4,6])for row in [i,4]for j,v in [(0,a),(1,1)])
        files['rhs.txt']=(f'1 {scale}\n0\n'*4)+f'1 {4*scale+int(case=="outside_selected_row_changed")}\n0\n'
        if case=='CRT_changed':files['crt.txt']='8 4\n7 9\n'
        if extension:
            # Q(i) remains irreducible modulo7: exercise a real degree2
            # extension matrix, its inverse and compressed convolution.
            files['header.txt']='7 5 4 2 3 5000 32 10 16 1\n';files['factors.txt']='2 1 0 1\n';files['crt.txt']='1 0\n0 1\n'
            if case=='CRT_changed':files['crt.txt']='2 0\n0 1\n'
        if residual192:
            # 140 unknown coefficients activate the reconstruction screen;
            # the full70-column/71-row check must still run afterwards.
            n=70;prime=7 if extension else 13;nf=1 if extension else 2;values=([2,3,4,6]*18)[:n]
            files['header.txt']=f'{prime} {n+1} {n} 2 3 5000 32 10 {4*n} {nf}\n';files['rows.txt']=' '.join(map(str,range(n)))+'\n'
            files['source.txt']=''.join(f'{row} {i} {j} 1 {v*scale}\n'for i,a in enumerate(values)for row in [i,n]for j,v in [(0,a),(1,1)])
            files['rhs.txt']=(f'1 {scale}\n0\n'*n)+f'1 {n*scale+int(case=="outside_selected_row_changed")}\n0\n'
        if shared:
            assert residual192 and extension
            rng=random.Random(194827);den=(1<<(59 if split else 159))+1234567891
            while den%7==0:den+=2
            numerators=[(1<<139)+rng.getrandbits(138)for i in range(n)]
            files['header.txt']=f'7 {n+1} {n} 2 3 5000 256 10 {4*n} 1\n'
            files['source.txt']=''.join(f'{row} {i} {j} 1 {v*den}\n'for i,a in enumerate(values)for row in [i,n]for j,v in [(0,a),(1,1)])
            files['rhs.txt']=''.join(f'1 {m}\n0\n'for m in numerators)
            files['rhs.txt']+=f'1 {sum(numerators)+int(case=="outside_selected_row_changed")}\n0\n'
        if avx2 or evaluation:
            # Phi5 is irreducible mod7. Degree4 makes every SIMD lane real.
            from flint import fmpq_poly
            import math
            G=fmpq_poly([1,1,1,1,1]);x=fmpq_poly([0,1]);common=11*61*205*1111
            for i,m in enumerate(numerators):
                while math.gcd(m,den*common)!=1:m+=1
                numerators[i]=m
            files['header.txt']=f'7 {n+1} {n} 4 5 5000 256 10 {4*n} 1\n';files['g.txt']='1 1 1 1 1\n';files['factors.txt']='4 1 1 1 1 1\n'
            crt=[[int(i==j)for j in range(4)]for i in range(4)]
            if case=='CRT_changed':crt[0][0]=2
            files['crt.txt']='\n'.join(' '.join(map(str,row))for row in crt)+'\n'
            files['rhs.txt']=''.join(f'1 {m}\n0\n'for m in numerators)+f'1 {sum(numerators)+int(case=="outside_selected_row_changed")}\n0\n'
        if case=='source_coefficient_too_wide':
            parts=files['source.txt'].splitlines();fields=parts[0].split();fields[-1]=str(1<<64);parts[0]=' '.join(fields);files['source.txt']='\n'.join(parts)+'\n'
        for name,text in files.items():(out/name).write_text(text)
        proc=subprocess.run([str(binary),str(out)],capture_output=True,text=True,timeout=15,env=env);(out/'run.out').write_text(proc.stdout+proc.stderr)
        if case=='positive':
            assert proc.returncode==0,proc.stdout+proc.stderr
            assert json.loads((out/'native_status.json').read_text())['status']=='EXACT_THETA_PRESENTATION_ALL_ROWS'
            expected=['1','0','7/10','1/10','9/17','2/17','13/37','4/37']
            if residual192:
                expected=[v for i in range(70)for v in expected[2*(i%4):2*(i%4)+2]]
                assert 'RECONSTRUCTION_SAMPLE' in proc.stdout,'wide positive did not exercise screen'
            if shared:
                expected=[str(Fraction(v*m,den*(a*a+1)))for a,m in zip(values,numerators)for v in [2*a+1,a-2]]
                assert 'SHARED_DENOMINATOR_CANDIDATE' in proc.stdout,'shared branch did not reach full original-row replay'
            if avx2 or evaluation:
                expected=[]
                for a,m in zip(values,numerators):
                    h,inv,t=(x+a).xgcd(G);y=(inv/h[0]*(x+2)*m/den)%G
                    expected.extend(str(y[j])for j in range(4))
            assert (out/'coordinates.tsv').read_text().splitlines()==[str(i)+'\t'+v for i,v in enumerate(expected)]
        else:assert proc.returncode!=0 and not(out/'native_status.json').exists()and not(out/'coordinates.tsv').exists()
        outcomes.append({'case':case,'returncode':proc.returncode,'expected_outcome_verified':True})
    report={'status':'PASS_THETA_INTEGER_SLACK_EXACT_POSITIVE_AND_TWO_ACTUAL_CORRUPTIONS','field':'Q(zeta5)'if avx2 or evaluation else'Q(i)','theta':'1/(k+2)','scale':'60bit common source denominator and independent140bit RHS'if split else'160bit common source denominator and independent140bit RHS'if shared else'2^160'if residual192 else'2^60'if signed128 else'2^180'if fixed256 else'2^300','nonempty_selected_row_buckets':4,'records':outcomes}
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--signed128',action='store_true');ap.add_argument('--extension-matrices',action='store_true');ap.add_argument('--fixed256',action='store_true');ap.add_argument('--aggregate-fields',action='store_true');ap.add_argument('--residual192',action='store_true');ap.add_argument('--shared-denominator',action='store_true');ap.add_argument('--avx2',action='store_true');ap.add_argument('--evaluation',action='store_true');ap.add_argument('--split-accum128',action='store_true');ap.add_argument('--batched',action='store_true');args=ap.parse_args();run(args.signed128,args.extension_matrices,args.fixed256,args.aggregate_fields,args.residual192,args.shared_denominator,args.avx2,args.evaluation,args.split_accum128,args.batched)
