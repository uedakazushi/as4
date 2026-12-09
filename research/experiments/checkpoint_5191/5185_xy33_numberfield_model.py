from pathlib import Path
import os,subprocess,resource,time
st=time.monotonic();raw=Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP.in').read_text().splitlines();ps='\n'.join(raw[2:]).split(',');assert len(ps)==32
base=Path('work/5185_xy33_numberfield_model');script='''ring rr=(0,aa),(z,A,B,C,D,j,p,f),dp;
minpoly=aa^6-382*aa^3+35937;
short=0;
number x=aa;
number y=(-aa^5+382*aa^2)/1089;
number H=(y^2-7*x)/(x^2-7*y);
number vD=1/(2*(H+y));
number vC=-1/(2*H*(H+y));
number sq=H/(16*(H+y)^2);
ideal JJ=A-2*vD,B-2*vC,C-vC,D-vD,j-f/H^2,p-2*f/H,f^2-sq;
ideal GG=std(JJ);
'''+ 'ideal II='+',\n'.join(ps[:30])+',z*('+ps[-1]+')-1;\npoly PP='+ps[-1]+';\npoly pm=reduce(PP,GG);\nprint("P_MODEL "+string(pm));\nideal MODEL=JJ,z*pm-1;\nideal MG=std(MODEL);\nprint("ALL_SOURCE_MODEL_REMAINDERS");\nprint(reduce(II,MG));\nprint("MODEL_FRESH_EQUATIONS "+string(size(JJ)));\nprint("LIFT_BEGIN");\nmatrix TT=lift(II,JJ);\nfor(int cc=1;cc<=ncols(TT);cc++){poly check=0;for(int ll=1;ll<=ncols(II);ll++){check=check+II[ll]*TT[ll,cc];}if(check==JJ[cc]){print("TARGET_PASS "+string(cc));for(int kk=1;kk<=nrows(TT);kk++){print("COEF "+string(cc)+" "+string(kk)+" "+string(TT[kk,cc]));}}else{print("TARGET_FAIL "+string(cc));}}\nquit;\n'
base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('XY33_MODEL_LIFT_EXIT',r.returncode,time.monotonic()-st,r.stdout[:1400],r.stderr[-400:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('XY33_MODEL_LIFT_TIMEOUT45',time.monotonic()-st,flush=True)
