from pathlib import Path
import os,subprocess,time,json,sys
mode=sys.argv[1]if len(sys.argv)>1 else'original';assert mode in ['original','conditional'];st=time.monotonic()
if mode=='original':
 s=Path('work/3975_original_Pone.sing').read_text();s=s[:s.index('print("ORIGINAL_PONE_LIFT_BEGIN");')];s+='print("PONE_STD_BEGIN");\nideal G=std(I);\nprint("PONE_STD_RETURNED");\nprint("PONE_DIM="+string(dim(G)));\nprint("PONE_LENGTH="+string(vdim(G)));\nideal B=kbase(G);\nint i;\nfor(i=1;i<=size(B);i++){write("work/3976_original_basis.txt",string(B[i]));}\nprint("PONE_STD_DONE");\nquit;\n'
else:
 q=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text();q=q[:q.index('# v4 is')];exec(compile(q,'fresh_GF_conditional_sources','exec'));pp=pf(tuple(range(6)));border=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];sources=Q+border+[pp-1];s='ring r=1009,('+','.join('u'+str(j)for j in range(9))+'),dp;\nshort=0;\noption(redSB);\nideal I='+','.join(str(a)for a in sources)+';\nprint("PONE_STD_BEGIN");\nideal G=std(I);\nprint("PONE_STD_RETURNED");\nprint("PONE_DIM="+string(dim(G)));\nprint("PONE_LENGTH="+string(vdim(G)));\nideal B=kbase(G);\nint i,j;\nfor(i=1;i<=size(B);i++){write("work/3976_conditional_basis.txt",string(B[i]));}\nprint("PONE_LIFT_BEGIN");\nmatrix T=lift(I,G);\nprint("PONE_LIFT_RETURNED");\nmatrix check=matrix(I)*T-matrix(G);\nif(size(ideal(check))!=0){print("ERROR_LIFT");quit;}\nfor(i=1;i<=nrows(T);i++){for(j=1;j<=ncols(T);j++){if(T[i,j]!=0){write("work/3976_conditional_lift.txt",string(i)+"|"+string(j)+"|"+string(T[i,j]));}}}\nprint("PONE_STD_DONE");\nquit;\n'
stem='work/3976_'+mode;Path(stem+'.sing').write_text(s);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
with Path(stem+'_output.txt').open('w')as f:
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',stem+'.sing'],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=60);status='FINISHED'
 except subprocess.TimeoutExpired:status='TIMEOUT'
out=Path(stem+'_output.txt').read_text();rep={'scope':'GF discovery ONLY','status':status,'seconds':time.monotonic()-st,'output':out};Path(stem+'_report.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep,flush=True)
