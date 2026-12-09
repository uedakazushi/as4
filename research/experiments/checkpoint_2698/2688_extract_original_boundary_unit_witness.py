from pathlib import Path
import subprocess,os,json,re,time
start=time.monotonic();s=Path('work/2686_y_original_v11_v9zero.sing').read_text();s=s[:s.index('ideal G=slimgb(J);')];s+='''
ideal K=subst(subst(subst(subst(J,v11,1),v2,1),v7,0),v9,0);
int n=ncols(K);print("ORIGINAL_BOUNDARY_UNIT_INPUT_COUNT");print(n);
ideal One=1;matrix L=lift(K,One);
matrix A=matrix(K);matrix C=A*L;
if(C[1,1]!=1){ERROR("UnitIdentityFailed");}
print("ORIGINAL_BOUNDARY_UNIT_IDENTITY_PASS");
int j;for(j=1;j<=n;j++){print("COEFFICIENT_BEGIN");print(string(L[j,1]));print("COEFFICIENT_END");}
quit;
''';p=Path('work/2688_original_boundary_unit.sing');p.write_text(s);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
a=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],capture_output=True,text=True,env=env,timeout=45);Path('work/2688_original_boundary_unit_raw.txt').write_text(a.stdout+a.stderr);assert a.returncode==0;assert not any(x.lstrip().startswith('?')for x in a.stdout.splitlines());assert 'ORIGINAL_BOUNDARY_UNIT_IDENTITY_PASS'in a.stdout
cs=re.findall(r'COEFFICIENT_BEGIN\s*\n(.*?)\nCOEFFICIENT_END',a.stdout,re.S);Path('work/2688_original_boundary_unit_coefficients.json').write_text(json.dumps({'status':'EXACT_QQ_UNIT_IDENTITY_CAS_FOUND_REPLAY_PENDING','coefficients':cs,'seconds':time.monotonic()-start},indent=2)+'\n');print('BOUNDARY_UNIT_COEFFICIENTS_EXTRACTED',len(cs),[len(x)for x in cs],time.monotonic()-start)
