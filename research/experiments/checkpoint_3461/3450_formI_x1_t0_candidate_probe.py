from pathlib import Path
import sys,json,time,os,subprocess,sympy as s
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
st=time.monotonic();data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in data['charts']if r['chart']=='v_zero');x,y=s.symbols('x y',real=True);N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y}).subs({x:1,y:0})for c in row]for row in rec['polynomial_kernel']]);nn=native_pfaffians(N,(),());P=nn['SS'];pf=[p for ix,p in nn['sources']if tuple(ix[:6])==tuple(range(6))];prime=32003
def ser(p):
 return '+'.join('('+str(int(c.numerator)*pow(int(c.denominator),-1,prime)%prime)+')'+''.join('*v'+str(i)+('^'+str(int(e))if e!=1 else'')for i,e in enumerate(m)if e)for m,c in p.to_dict().items())or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';records=[];print('FRESH_FORMI_X1_T0_ORIGINAL_PF_READY',sum(len(p.to_dict())for p in pf),len(P.to_dict()),time.monotonic()-st,flush=True)
for chart in ['one','zero']:
 code='ring R=32003,(hh,'+','.join('v'+str(i)for i in range(12))+'),dp;short=0;option(redSB);ideal I='+','.join(ser(p)for p in pf)+',hh*('+ser(P)+')-1,v11'+('-1'if chart=='one'else'')+';ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}int j;if(size(G)<200){for(j=1;j<=ncols(G);j++){print("GB "+string(G[j]));}}quit;\n';name='work/3450_formI_x1_t0_GF_'+chart;Path(name+'.sing').write_text(code);print('START',chart,time.monotonic()-st,flush=True)
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=20)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');records.append({'chart':chart,'status':'TIMEOUT20_NO_CONCLUSION'});print('TIMEOUT',chart,flush=True)
 else:Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);records.append({'chart':chart,'status':'GF_DISCOVERY_ONLY_NOT_QQ_OR_AS_PROOF','returncode':r.returncode,'summary':r.stdout[:2000]});print('RESULT',chart,r.stdout[:1600],time.monotonic()-st,flush=True)
Path('work/3450_formI_x1_t0_candidate_probe.json').write_text(json.dumps({'status':'FIRST_FORM_CORRECTION_DISCOVERY_NOT_CLASSIFICATION','projection':'b²+c²+a² (t0,x1,y0)','prime':prime,'records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
