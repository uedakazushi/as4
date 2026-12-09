from pathlib import Path
import os,sys,subprocess,resource,time,json
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));prime=int(sys.argv[1]);name=sys.argv[2];base=Path('work/5196_Sunit_lift_'+str(prime)+'_'+name)
target='A-2*H*y+4*H^2+2*D'if name=='easy'else '('+data['P']+')*(D+H*C)'
script='ring rr='+str(prime)+',('+','.join(data['variables'])+'),dp;\nshort=0;\nideal II='+',\n'.join(data['sources'])+';\npoly target='+target+';\nprint("LIFT_BEGIN");\nmatrix TT=lift(II,ideal(target));\npoly check=0;\nfor(int ll=1;ll<=ncols(II);ll++){check=check+II[ll]*TT[ll,1];}\nif(check==target){print("PASS_EXACT_SUNIT_TARGET_LIFT");for(int kk=1;kk<=nrows(TT);kk++){print("COEF "+string(kk)+" "+string(TT[kk,1]));}}else{print("TARGET_LIFT_FAILED");}\nquit;\n'
base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('SUNIT_TARGET_LIFT_EXIT',prime,name,r.returncode,time.monotonic()-st,r.stdout[:250],r.stderr[-300:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('SUNIT_TARGET_LIFT_TIMEOUT45',prime,name,time.monotonic()-st,flush=True)
