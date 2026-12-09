#!/usr/bin/env python3
"""Corrected CRT input:bounded GMP Dixon and independent all495-row replay.

The input is the new exact degree2 critical cell,with all710 sources.
Whole720s allows input/control/native-final phases;native eligibility600s,
4096digits,field64,coefficient4096bits and nnz1m gates remain unchanged.
"""
import hashlib,json,os,signal,subprocess,time
from fractions import Fraction
from pathlib import Path
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_pencil_boundary_field import Field
from fixed_certificate_archive import write_new_archive


def controls(binary,folder,env):
    out=[];scale=1<<300
    for case in['positive_nonmonic_zero_theta','outside_original_row_changed']:
        path=folder/case;path.mkdir(parents=True,exist_ok=True)
        files={'header.txt':'13 5 4 2 3 5000 32 10 16 1\n','g.txt':'1 1 2\n','ell.txt':'1 0\n1 1\n','rows.txt':'0 1 2 3\n','factors.txt':'2 7 7 1\n','crt.txt':'1 0\n0 1\n'}
        files['source.txt']=''.join(f'{row} {j} {a} 0 {c*scale}\n'for j,v in enumerate([2,3,4,6])for row in[j,4]for a,c in[(0,v),(1,1)])
        files['rhs.txt']=(f'1 {scale}\n0\n'*4)+f'1 {4*scale+int(case!="positive_nonmonic_zero_theta")}\n0\n'
        for name,text in files.items():(path/name).write_text(text)
        r=subprocess.run([str(binary),str(path)],env=env,capture_output=True,text=True,timeout=15);(path/'run.out').write_text(r.stdout+r.stderr)
        if case=='positive_nonmonic_zero_theta':
            assert r.returncode==0,r.stdout+r.stderr
            expected=[str(Fraction(c,2*v*v-v+1))for v in[2,3,4,6]for c in[2*v-1,-2]]
            assert(path/'coordinates.tsv').read_text().splitlines()==[f'{i}\t{x}'for i,x in enumerate(expected)]
        else:assert r.returncode!=0 and not(path/'native_status.json').exists()and not(path/'coordinates.tsv').exists()
        out.append({'case':case,'actual_returncode':r.returncode,'exact_expected_outcome':True})
    return out


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_critical_Q2_L8_dixon';assert(scratch/'input_v2.json').exists()and not(scratch/'run_report_v2.json').exists(),'new completed input and no repeated native attempt required'
    def expired(a,b):raise TimeoutError('720-second critical Dixon whole stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(720);inp=archive('research_inputs/first_I_critical_Q2_L8_dixon_input_v2.json.gz');native=scratch/'native_v2'
    assert inp['actual_CRT_basis_idempotents_verified']and inp['actual_all495_modular_rows_after_CRT']and inp['actual_CRT_corruption_rejected']
    assert hashlib.sha256((ROOT/'code/first_I_critical_Q2_L8_dixon_repair.py').read_bytes()).hexdigest()==inp['repair_code_sha256']
    for name,d in inp['input_file_sha256'].items():assert hashlib.sha256((native/name).read_bytes()).hexdigest()==d
    env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'solve_v2'
    subprocess.run(['g++','-O2','-std=c++17','-pthread','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_theta_field_padic.cpp'),lib,'-lgmpxx','-lgmp','-o',str(binary)],check=True,env=env,timeout=30)
    check=controls(binary,scratch/'controls_v2',env);print('PASS_CRITICAL_DIXON_ZERO_THETA_NONMONIC_CONTROLS',check,'seconds',time.monotonic()-start,flush=True)
    try:
        with(native/'run.out').open('w')as fp:r=subprocess.run([str(binary),str(native)],env=env,stdout=fp,stderr=subprocess.STDOUT,timeout=min(660,720-(time.monotonic()-start)))
        assert r.returncode==0 and(native/'native_status.json').exists(),'no native all-row success certificate within unchanged bounds'
        status=json.loads((native/'native_status.json').read_text());assert status['status']=='EXACT_THETA_PRESENTATION_ALL_ROWS'and status['rows']==495
        lines=(native/'coordinates.tsv').read_text().splitlines();n=len(inp['selected_source_indices']);assert len(lines)==2*n;weights=[]
        for j in range(n):
            pair=[]
            for a in range(2):index,value=lines[2*j+a].split('\t');assert int(index)==2*j+a;pair.append(fmpq(value))
            weights.append(fmpq_poly(pair))
        F=Field(inp['field_record']);total=[F.zero for i in range(495)]
        for source,w in zip(inp['selected_integer_sources'],weights):
            for row,pair in source.items():total[int(row)]=(total[int(row)]+F.mul(fmpq_poly(pair),w))%F.G
        for row in range(495):assert total[row]==fmpq_poly(inp['integer_target'].get(str(row),[0,0]))%F.G,('independent all495 original field row',row)
        pins=['research_inputs/first_I_critical_Q2_L8_dixon_input_v2.json.gz','code/first_I_theta_field_padic.cpp','code/first_I_critical_Q2_L8_dixon_export.py','code/first_I_critical_Q2_L8_dixon_repair.py','code/first_I_critical_Q2_L8_dixon_run_v2.py']
        report={'status':'EXACT_CRITICAL_Q2_REFLECTED_L8_PA0_ALL495_ROWS_POSITIVE_DISCOVERY','field_record':inp['field_record'],'native_status':status,'controls':check,
          'selected_source_indices':inp['selected_source_indices'],'integer_basis_weights':[list(map(str,w.coeffs()))for w in weights],'independent_all495_row_multiplication':True,
          'input':'research_inputs/first_I_critical_Q2_L8_dixon_input_v2.json.gz','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
        signal.alarm(0);assert time.monotonic()-start<720;(scratch/'run_report_v2.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_critical_Q2_L8_dixon_discovery_v2.json.gz',report)
        print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as e:
        (scratch/'run_report_v2.json').write_text(json.dumps({'status':'BOUNDED_CRITICAL_DIXON_STOP','error':str(e),'controls':check,'seconds':time.monotonic()-start},indent=2)+'\n');raise


if __name__=='__main__':run()
