from pathlib import Path
import json,time,os,subprocess
import sympy as s
from flint import fmpq
import sys
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());d=next(r for r in data['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);ell=s.symbols('ell',real=True);N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y,'u':u,'w':w}).subs({x:1,y:ell,u:0,w:0})for c in row]for row in d['polynomial_kernel']]);nn=native_pfaffians(N,(ell,),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];pf15=[p for ix,p in nn['sources']if tuple(ix[:6])==tuple(range(6))];assert len(pf15)==15
print('GENERIC_FORMIII_ORIGINAL_KERNEL_NATIVE_PF_READY',time.monotonic()-start,flush=True)
def ser(p,prime):
 terms=[]
 for m,c in p.to_dict().items():
  coeff=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if prime else c
  if not coeff:continue
  terms.append('('+str(coeff)+')'+''.join('*v'+str(j)+('^'+str(int(m[j]))if m[j]!=1 else'')for j in range(12)if m[j])+('*ell'+('^'+str(int(m[12]))if m[12]!=1 else'')if m[12]else''))
 return '+'.join(terms)or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
for prime,limit in [(32003,20),(0,60)]:
 for chart in ['v10_one','v10_zero']:
  code='ring R=('+str(prime)+',ell),(hh,'+','.join('v'+str(i)for i in range(12))+'),dp;short=0;option(redSB);ideal I='+','.join(ser(p,prime)for p in pf15)+',hh*('+ser(P,prime)+')-1,'+('v10-1'if chart=='v10_one'else'v10')+';ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}int j;for(j=1;j<=ncols(G);j++){print("GB "+string(G[j]));}quit;\n';name='work/3294_'+str(prime)+'_'+chart;Path(name+'.sing').write_text(code)
  try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=limit)
  except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');rec={'characteristic':prime,'chart':chart,'status':'TIMEOUT_NO_CONCLUSION','limit':limit}
  else:Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);rec={'characteristic':prime,'chart':chart,'status':'CAS_COMPLETED_NOT_ALL_CLOSED_PROOF','returncode':out.returncode,'output_bytes':len(out.stdout),'summary':[l for l in out.stdout.splitlines()if l.startswith(('DIM ','SIZE ','VDIM '))],'errors':[l[:180]for l in out.stdout.splitlines()if l.lstrip().startswith('?')]};assert not rec['errors'];print('GB_PREFIX',out.stdout[:900],flush=True)
  reports.append(rec);Path('work/3294_formIII_generic_field_GB.json').write_text(json.dumps({'status':'GENERIC_COEFFICIENT_FIELD_DISCOVERY_NOT_CLOSED_COVERAGE','results':reports,'seconds':time.monotonic()-start},indent=2)+'\n');print('GENERIC_FORMIII_FIELD_GB',rec,time.monotonic()-start,flush=True)
