from pathlib import Path
import json,sys,os,time,subprocess,resource
st=time.monotonic();prime=int(sys.argv[1]);data=json.load(open('work/5193_Sunit_original_setup.json'));base=Path('work/5231_Sunit_A_unit_'+str(prime));target='A-2*H*y+4*H^2+2*D'
script='ring rr='+str(prime)+',(z,'+','.join(data['variables'])+'),dp;\nshort=0;\nideal II='+',\n'.join(data['sources'])+',z*('+target+')-1;\nprint("RABINOWITSCH_UNIT_LIFT_BEGIN");\nmatrix TT=lift(II,ideal(1));\npoly check=0;\nfor(int row=1;row<=ncols(II);row++){check=check+II[row]*TT[row,1];}\nif(check==1){print("PASS_SUNIT_A_RABINOWITSCH_UNIT");for(int row=1;row<=nrows(TT);row++){print("COEF "+string(row)+" "+string(TT[row,1]));}}else{print("UNIT_FAILED");}\nquit;\n'
base.with_suffix('.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('RABINOWITSCH_UNIT_LIFT_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:450],r.stderr[-250:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('RABINOWITSCH_UNIT_LIFT_TIMEOUT45',prime,time.monotonic()-st,flush=True)
