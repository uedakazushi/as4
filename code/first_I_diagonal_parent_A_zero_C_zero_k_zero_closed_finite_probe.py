"""Finite discovery only on the exact f/g closed curves, actual Q/Pf/P/beta."""
import json,os,subprocess,resource,time,math
from pathlib import Path
from flint import fmpq
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();q=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_original_Q_four.json'));p=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_P_source.json'));prime=1009;unit=469;assert unit*unit%prime==prime-1;records=[]
 def runpoint(u,n,tag):
  def val(q):q=fmpq(q);return int(q.numerator)*pow(int(q.denominator)%prime,-1,prime)%prime
  def ev(c):
   def pol(rows):return sum(val(v)*pow(n,m[0],prime)*pow(u,m[1],prime)for m,v in rows)%prime
   return pol(c['real'])*pow(pol(c['den']),-1,prime)%prime
  def text(row):return '+'.join(str(c)+'*'+'*'.join('z'+str(i)+'^'+str(d)for i,d in enumerate(m)if d)if any(m)else str(c)for m,c in row if c)or'0'
  mons=q['actual_phase2_monomials'];Q=[text([(m,ev(c))for m,c in zip(mons,row)])for row in q['actual_original15Q']]
  def pp(row):return text([(m,sum(val(v)*pow(n,a,prime)*pow(u,b,prime)for a,b,v in co)%prime)for m,co in row])
  Pf=list(map(pp,p['actual_Pf15']));P=pp(p['actual_mainP']);B=text([(tuple(int(i==j)for i in range(4)),ev(c))for j,c in enumerate(q['actual_beta_coordinate_on_four_source'])]);script='ring R='+str(prime)+',(z0,z1,z2,z3,V),dp;short=0;ideal I='+','.join(Q+Pf+['('+B+')-1','V*('+P+')-1'])+';ideal G=std(I);print("CLOSED_PROBE_BASIS");G;print("CLOSED_PROBE_DONE");quit;\n';path=ROOT/f'work/parent_A_zero_C_zero_k_zero_{tag}_probe.sing';path.write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/tmp/as4-singular/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD')
  def limit():resource.setrlimit(resource.RLIMIT_AS,(1792*1024**2,1792*1024**2))
  try:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','-q',str(path)],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120,preexec_fn=limit);out=r.stdout.decode();code=r.returncode
  except subprocess.TimeoutExpired as e:out=(e.stdout or b'').decode()+'\nSTOP120\n';code='TIMEOUT'
  path.with_suffix('.out').write_text(out);rec={'tag':tag,'u':u,'n':n,'exit':code,'output':out};records.append(rec);print('C0_K0_CLOSED_FINITE',tag,'n',n,'u',u,'output',out[:1000],flush=True)
 for u in(3,5):
  runpoint(u,-2*pow(u*(u*u+1)%prime,-1,prime)%prime,'f_u'+str(u))
  for sign in(1,-1):runpoint(u,sign*unit*pow(u,-1,prime)%prime,('gp'if sign==1 else'gm')+'_u'+str(u))
 out={'status':'FINITE_FIELD_DISCOVERY_ONLY_NO_CHAR0_EXCLUSION','records':records,'seconds':time.monotonic()-st};(ROOT/'work/parent_A_zero_C_zero_k_zero_closed_finite_probe.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':run()
