from pathlib import Path
import json,time,subprocess,os
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_all_closed_three_linear_necessities.py').read_text();s=s[:s.index('work=ROOT')];exec(compile(s,'fresh_axis_descent','exec'));started=time.monotonic();env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';records=[]
for label,value in [('minus343_over8',fmpq(-343,8)),('minus125_over6',fmpq(-125,6)),('minus125_over16',fmpq(-125,16)),('minus27_over4',fmpq(-27,4)),('Phi3',None)]:
 for chart in ['v11_one','v11_zero_v4_one']:
  if chart!='v11_one'and label not in ['Phi3','minus27_over4']:continue
  nv=[4*q*u[5]-6*u[7],u[1],-8*q*u[5]+8*u[7]+6*u[9],u[3],one if chart!='v11_one'else u[4],u[5],u[6],u[7],u[8],u[9],(4*q+3)*u[5]-4*u[7]-2*u[9],one if chart=='v11_one'else zero];qq=q if value is None else nc.constant(value);eq=[f.compose(*nv,qq)for f in F];sat=PP.compose(*nv,qq);names=['u5','u7','u9','u1','u3','u6','u8'];names+=['u4']if chart=='v11_one'else[];names+=['zp'];coeff='(0,q)'if value is None else'0';lines=['ring r='+coeff+',('+','.join(names)+'),dp;','short=0;','option(redSB);']
  if value is None:lines+=['minpoly=q^3+(151/4)*q^2+(1561/4)*q+704969/576;']
  lines+=['ideal I='+','.join(str(f)for f in eq if f)+',zp*('+str(sat)+')-1;','ideal G=std(I);','print("EXACT_FIBER_DIM="+string(dim(G)));','print("EXACT_FIBER_LENGTH="+string(vdim(G)));','if(dim(G)==0){LIB "primdec.lib"; ideal R=std(radical(G));print("EXACT_FIBER_GEOMETRIC_POINTS="+string(vdim(R)));}','print("EXACT_FIBER_DONE");','quit;'];stem='work/3882_'+label+'_'+chart;Path(stem+'.sing').write_text('\n'.join(lines)+'\n');t=time.monotonic()
  try:
   run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',stem+'.sing'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=50);out=run.stdout;status='STRICT_PASS'if run.returncode==0 and'?'not in out and'error'not in out.lower()and'EXACT_FIBER_DONE'in out else'REJECTED_CAS_OUTPUT'
  except subprocess.TimeoutExpired as e:out=(e.stdout or b'').decode()if isinstance(e.stdout,bytes)else(e.stdout or'');status='TIMEOUT'
  Path(stem+'.txt').write_text(out);record={'label':label,'chart':chart,'status':status,'seconds':time.monotonic()-t,'output':out};records.append(record);Path('work/3882_closed_axis_fiber_probes.json').write_text(json.dumps(records,indent=2)+'\n');print('CLOSED_FIBER',label,chart,status,record['seconds'],out[-400:],flush=True)
