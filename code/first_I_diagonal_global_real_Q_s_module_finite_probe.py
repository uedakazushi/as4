"""One-variable finite polynomial module probe; no charzero claim.
Only finite polynomial elementary row operations,120s/600s/2GiB.
"""
import json,resource,signal,time
from flint import fmpq,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT

def run(sv=2,mode="all"):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/global_real_Q_weighted_s_transposed_source.json'));p=1009;z=nmod_poly([],p);one=nmod_poly([1],p);r=nmod_poly([0,1],p)
 def ev(c):q=fmpq(c);return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
 def dec(row):return{m:nmod_poly([sum(ev(c)*pow(sv,b,p)for aa,b,c in co if aa==a)%p for a in range(max((aa for aa,b,c in co),default=-1)+1)],p)for m,co in row if co}
 cols=[dec(row)for row in src['actual_columns']];tg=[dec(row)for row in src['actual_targets_P_ell_m']];basis={};operations=0;maxdegree=0
 if mode!='all':
  qq=[[int(cols[15*i].get(j,z)(2))for j in range(70)]for i in range(30)];priority=sorted(range(30),key=lambda i:(src['quadric_r_degree_profile'][i],i));chosen=set()
  for order in [priority,list(reversed(priority))]:
   RR,rk=nmod_mat([qq[i]for i in order],p).transpose().rref();chosen.update(order[next(j for j in range(30)if RR[i,j])]for i in range(rk))
  
  if mode.startswith('q'):chosen=set(map(int,mode[1:].split(',')))
  print('FINITE_MODULE_Q_UNION',sorted(chosen),flush=True);cols=[cols[15*i+j]for i in sorted(chosen)for j in range(15)]+cols[450:]
 def lead(row):return max(((q.degree(),j)for j,q in row.items()if q),default=(-1,-1))
 for i,col in enumerate(cols):
  row=dict(col)
  while row:
   degree,j=lead(row)
   if degree<0:break
   maxdegree=max(maxdegree,degree);assert maxdegree<=100
   if j not in basis:basis[j]=row;break
   old=basis[j];d=old[j].degree()
   if degree<d:basis[j]=row;row=old;degree,d=d,degree;old=basis[j]
   coeff=int(row[j][degree])*pow(int(old[j][d]),-1,p)%p;mult=(coeff*one).left_shift(degree-d)
   for k,q in old.items():
    row[k]=row.get(k,z)-mult*q
    if not row[k]:del row[k]
   operations+=1;assert operations<=1000000
  if i%100==0:print('FINITE_R_MODULE_PROGRESS',i,'rank',len(basis),'operations',operations,'seconds',time.monotonic()-st,flush=True)
 def reduce(row):
  row=dict(row)
  while row:
   degree,j=lead(row)
   if degree<0:return{}
   if j not in basis or degree<basis[j][j].degree():return row
   old=basis[j];d=old[j].degree();mult=(int(row[j][degree])*pow(int(old[j][d]),-1,p)%p*one).left_shift(degree-d)
   for k,q in old.items():
    row[k]=row.get(k,z)-mult*q
    if not row[k]:del row[k]
  return{}
 # The Popov reduction above is a finite Groebner basis over the one-variable ring.
 factors=[('one',one),('G',(sv*r-1)),('units',r*(r-1)*(r+1)*(sv*sv*r-1)*(sv*sv*r+3)),('G_units',(sv*r-1)*r*(r-1)*(r+1)*(sv*sv*r-1)*(sv*sv*r+3))];reports=[]
 for name,U in factors:
  for power in range(1,7):
   rem=[reduce({j:q*U**power for j,q in row.items()})for row in tg];ok=[not row for row in rem];reports.append([name,power,ok]);print('FINITE_MODULE_TARGET',name,power,ok,'seconds',time.monotonic()-st,flush=True)
   if all(ok):break
 out={'status':'FINITE_r_MODULE_PROBE_ONLY','s':sv,'p':p,'rank':len(basis),'pivot_degree_profile':sorted([[j,row[j].degree()]for j,row in basis.items()]),'operations':operations,'maximum_degree':maxdegree,'target_tests':reports,'seconds':time.monotonic()-st};(ROOT/f'work/global_real_Q_transposed_s_module_{mode}_s{sv}_finite_probe.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);return out
if __name__=='__main__':
 import sys
 run(mode=sys.argv[1]if len(sys.argv)>1 else'all')
