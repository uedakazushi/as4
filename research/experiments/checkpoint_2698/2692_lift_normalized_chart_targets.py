from pathlib import Path
import subprocess,os,json,re,time
start=time.monotonic();s=Path('work/2691_y_line_conditional_v11normalized.sing').read_text();a=s.index('ideal G=slimgb(J);');head=s[:a];b=s.index('ideal T=',a);e=s.index(';',b);targetline=s[b:e+1];s=head+targetline+'''
ideal K=subst(subst(J,v11,1),t,1);
ideal Targets=subst(subst(T,v11,1),t,1);
print("NORMALIZED_CHART_SOURCE_COUNT");print(ncols(K));
matrix L=lift(K,Targets);matrix A=matrix(K);matrix C=A*L;matrix B=matrix(Targets);
if(C!=B){ERROR("TargetIdentityFailed");}
print("ALL_NORMALIZED_CHART_TARGET_IDENTITIES_PASS_CONDITIONAL_ON_SOURCE_QUADRICS");
int i,j;for(j=1;j<=ncols(Targets);j++){for(i=1;i<=ncols(K);i++){if(L[i,j]!=0){print("TERM_BEGIN");print(j);print(i);print(string(L[i,j]));print("TERM_END");}}}
quit;
''';p=Path('work/2692_normalized_chart_target_lifts.sing');p.write_text(s);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';a=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],capture_output=True,text=True,env=env,timeout=60);Path('work/2692_normalized_chart_target_lifts_raw.txt').write_text(a.stdout+a.stderr);assert a.returncode==0;assert not any(x.lstrip().startswith('?')for x in a.stdout.splitlines());assert 'ALL_NORMALIZED_CHART_TARGET_IDENTITIES_PASS'in a.stdout
terms=re.findall(r'TERM_BEGIN\s*\n(\d+)\s*\n(\d+)\s*\n(.*?)\nTERM_END',a.stdout,re.S);Path('work/2692_normalized_chart_target_lifts.json').write_text(json.dumps({'status':'CAS_EXACT_TARGET_IDENTITIES_REPLAY_PENDING_QUADRICS_NECESSITY_PENDING','terms':[[int(j)-1,int(i)-1,co]for j,i,co in terms],'source_count':int(re.search(r'NORMALIZED_CHART_SOURCE_COUNT\s*\n(\d+)',a.stdout)[1]),'seconds':time.monotonic()-start},separators=(',',':'))+'\n');print('NORMALIZED_CHART_TARGET_COEFFICIENTS_EXTRACTED',len(terms),len(a.stdout),time.monotonic()-start)
