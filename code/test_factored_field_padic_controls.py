#!/usr/bin/env python3
"""One exact quadratic-field example and actual outside-minor/CRT corruptions."""
import json,os,subprocess
from pathlib import Path
from first_I_reflected_regular_points import ROOT

def run(scratch,big=False,parallel=False):
    scratch.mkdir(parents=True,exist_ok=True);env=os.environ.copy();inc=env.get('AS4_FLINT_INCLUDE','/tmp/as4-singular/usr/include');lib=env.get('AS4_FLINT_LIBRARY','/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0');env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'solve'
    subprocess.run(['g++','-O2','-std=c++17','-pthread']+(['-DAS4_BIG_RESIDUAL']if big else [])+(['-DAS4_PARALLEL_RESIDUAL']if parallel else [])+['-I'+inc,str(ROOT/'code/first_I_factored_field_padic.cpp'),lib,'-lgmpxx','-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    outcomes=[]
    for case in ['positive','outside_selected_row_changed','CRT_changed']:
        p=scratch/case;p.mkdir(exist_ok=True)
        files={'header.txt':'13 2 1 2 3 5000 16 10 5 2\n','g.txt':'1 0 1\n','rows.txt':'0\n','source.txt':'0 0 0 2\n0 0 1 1\n1 0 0 2\n1 0 1 3\n1 0 2 1\n','rhs.txt':'1 1\n2 1 1\n','factors.txt':'1 8 1\n1 5 1\n','crt.txt':'7 4\n7 9\n'}
        scale=1<<300 if big else 1
        if big:
            files['source.txt']='\n'.join(f'{i} 0 {j} {c*scale}'for i,j,c in [(0,0,2),(0,1,1),(1,0,2),(1,1,3),(1,2,1)])+'\n'
            files['rhs.txt']=f'1 {scale}\n2 {scale} {scale}\n'
        if case=='outside_selected_row_changed':files['rhs.txt']=f'1 {scale}\n2 {scale+1} {scale}\n'
        if parallel:
            # Four nonempty independent row buckets, plus one unselected
            # row. Exercise every worker with nonconstant source columns.
            files['header.txt']='13 5 4 2 3 5000 32 10 16 2\n';files['rows.txt']='0 1 2 3\n'
            files['source.txt']=''.join(f'{row} {i} {j} {v*scale}\n'for i,a in enumerate([2,3,4,6])for row in [i,4]for j,v in [(0,a),(1,1)])
            files['rhs.txt']=(f'1 {scale}\n'*4)+f'1 {4*scale+int(case=="outside_selected_row_changed")}\n'
        if case=='CRT_changed':files['crt.txt']='8 4\n7 9\n'
        for name,text in files.items():(p/name).write_text(text)
        r=subprocess.run([str(binary),str(p)],capture_output=True,text=True,timeout=15,env=env);(p/'run.out').write_text(r.stdout+r.stderr)
        if case=='positive':
            assert r.returncode==0 and (p/'native_status.json').is_file()
            expected=['2/5','-1/5','3/10','-1/10','4/17','-1/17','6/37','-1/37']if parallel else['2/5','-1/5']
            assert (p/'coordinates.tsv').read_text().splitlines()==[str(i)+'\t'+v for i,v in enumerate(expected)]
        else:assert r.returncode!=0 and not(p/'native_status.json').exists()and not(p/'coordinates.tsv').exists()
        outcomes.append({'case':case,'returncode':r.returncode,'expected_outcome_verified':True})
    result={'status':'PASS_FACTORED_FIELD_DIXON_EXACT_POSITIVE_AND_TWO_ACTUAL_CORRUPTIONS','cases':outcomes};(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status']);return result

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--big-residual',action='store_true');ap.add_argument('--parallel-residual',action='store_true');a=ap.parse_args();run(ROOT/('work/first_I_factored_field_padic_controls'+('_big'if a.big_residual else '')+('_parallel'if a.parallel_residual else '')),a.big_residual,a.parallel_residual)
