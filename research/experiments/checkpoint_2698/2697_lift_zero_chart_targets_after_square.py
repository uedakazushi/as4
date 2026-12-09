from pathlib import Path
import subprocess,os,json,re,time
start=time.monotonic();s=Path('work/2624_y_line_conditional_v11zero.sing').read_text();s=s[:s.index('ideal G=slimgb(J);')]+'''
ideal Targets=v0,v7,v5+3*v6,2*v4-v8,v2-v6,2*v6*z-v1-2*v8,v3*z+v6,v1*z-4*v9,v6^2+v1*v9,16*v3*v9^2+16*v9^3-v1*v10^2;
ideal K=subst(subst(subst(J,v11,0),v7,0),t,1);
Targets=subst(Targets,v7,0);
print("ZERO_CHART_SOURCE_COUNT");print(ncols(K));
matrix L=lift(K,Targets);matrix A=matrix(K);matrix C=A*L;matrix B=matrix(Targets);
if(C!=B){ERROR("TargetIdentityFailed");}
print("ALL_ZERO_CHART_TARGET_IDENTITIES_PASS_CONDITIONAL_ON_SOURCE_QUADRICS");
int i,j;for(j=1;j<=ncols(Targets);j++){for(i=1;i<=ncols(K);i++){if(L[i,j]!=0){print("TERM_BEGIN");print(j);print(i);print(string(L[i,j]));print("TERM_END");}}}
quit;
''';p=Path('work/2697_zero_chart_target_lifts.sing');p.write_text(s);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';a=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],capture_output=True,text=True,env=env,timeout=45);Path('work/2697_zero_chart_target_lifts_raw.txt').write_text(a.stdout+a.stderr);assert a.returncode==0;assert not any(x.lstrip().startswith('?')for x in a.stdout.splitlines());assert 'ALL_ZERO_CHART_TARGET_IDENTITIES_PASS'in a.stdout
terms=re.findall(r'TERM_BEGIN\s*\n(\d+)\s*\n(\d+)\s*\n(.*?)\nTERM_END',a.stdout,re.S);Path('work/2697_zero_chart_target_lifts.json').write_text(json.dumps({'status':'CAS_EXACT_ZERO_CHART_IDENTITIES_REPLAY_PENDING','terms':[[int(j)-1,int(i)-1,co]for j,i,co in terms],'source_count':int(re.search(r'ZERO_CHART_SOURCE_COUNT\s*\n(\d+)',a.stdout)[1]),'seconds':time.monotonic()-start},separators=(',',':'))+'\n');print('ZERO_CHART_TARGET_COEFFICIENTS_EXTRACTED',len(terms),len(a.stdout),time.monotonic()-start)
