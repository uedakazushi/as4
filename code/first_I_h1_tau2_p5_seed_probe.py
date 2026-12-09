import sys,signal,resource,itertools,json,time
from pathlib import Path
sys.path.insert(0,'code')
from first_I_tau_line_h1_quadratic_tensor import construct
from first_I_simple_tau3_arithmetic_Koszul_seeds import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from finite_left_Koszul_filtration_search import search
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();B,F,T,I,s,u,z,C,W,R=construct();p=5;FF=PrimeField(5);out=[]
for im,k in itertools.product([2,3],[2,3]):
 def base(c):
  def ev(q):return sum(int(a.numerator)*pow(int(a.denominator),-1,p)*pow(2,int(m[0]),p)for m,a in q.to_dict().items())%p
  den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,p)%p
 tensor=[[(base(c.a)+k*base(c.b))%p for c in row]for row in W];folder=Path(f'work/first_I_h1_tau2_p5_i{im}_k{k}');folder.mkdir(exist_ok=True)
 try:
  basis,NF,mu,checks=apolar(FF,tensor);filtration=search(FF,basis,mu,folder)
  colons=check_filtration(FF,basis,NF,mu,filtration)if filtration['status']=='POSITIVE_FINITE_F9_KOSZUL_FILTRATION_DISCOVERY'else[]
  r={'prime':5,'T':2,'i':im,'k':k,'tensor':tensor,'apolar_checks':checks,'filtration':filtration,'full_colons':colons};out.append(r);print('T2_P5_SOURCE',im,k,filtration['status'],len(colons),flush=True)
 except AssertionError as e:
  r={'prime':5,'T':2,'i':im,'k':k,'status':'NO_AS_SEED','failure':repr(e)};out.append(r);print(r,flush=True)
 (folder/'report.json').write_text(json.dumps(r,indent=2)+'\n')
Path('work/first_I_h1_tau2_p5_seeds.json').write_text(json.dumps({'records':out,'seconds':time.monotonic()-start},indent=2)+'\n')
