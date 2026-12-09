from pathlib import Path
import sys,json,os,subprocess,time,resource
st=time.monotonic();prime=int(sys.argv[1]);d=json.load(open('work/5374_Sunit_alternate_marked_branch.json'));vars=['z','t']+list(d['variables']);sources=[q for q in d['sources']if q!='0']+['z*('+d['P']+')-1','t*('+d['Hcubic']+')-1'];base=Path('work/5375_alternate_Hcubic_unit_'+str(prime));base.with_suffix('.json').write_text(json.dumps({'variables':vars,'sources':sources,'original_phi_no_Gamma':True},indent=2)+'\n')
s='ring rr='+str(prime)+',('+','.join(vars)+'),dp;\nshort=0;\noption(redSB);\nideal II='+',\n'.join(sources)+';\nprint("ALTERNATE_BRANCH_UNIT_BEGIN");\nmatrix TT=lift(II,ideal(1));\npoly answer=0;\nfor(int row=1;row<=ncols(II);row++){answer=answer+II[row]*TT[row,1];}\nif(answer==1){print("PASS_ALTERNATE_HCUBIC_UNIT");for(int row=1;row<=nrows(TT);row++){print("COEF "+string(row)+" "+string(TT[row,1]));}}else{print("NOT_UNIT");}\nquit;\n';base.with_suffix('.sing').write_text(s)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('ALT_UNIT_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:250],r.stderr[-200:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('ALT_UNIT_TIMEOUT35',prime,time.monotonic()-st,flush=True)
