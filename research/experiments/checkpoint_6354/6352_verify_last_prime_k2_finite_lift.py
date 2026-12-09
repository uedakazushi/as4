from pathlib import Path
import json,struct,time
from flint import nmod_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prime=1000000579;field=fmpq_mpoly_ctx.get(('tau',));lines=Path('work/6327_k2_modular_lift/prime_1000000579.coefficients.txt').read_text().splitlines();ns,nt,exponent=map(int,lines[0].split());assert (ns,nt)==(848,3)and len(lines)==1+ns*nt
def parse(text):
 p=fmpq_mpoly(text,field);dd={int(e[0]):c for e,c in p.to_dict().items()};assert all(c.denominator==1 for c in dd.values());return nmod_poly([int(dd.get(j,0))%prime for j in range(max(dd,default=-1)+1)],prime)
N=[[parse(lines[1+t*ns+j])for j in range(ns)]for t in range(nt)];raw=Path('work/6326_k2_primitive_univariate_source.bin').read_bytes();magic,_,n,tt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and(n,tt)==(ns,nt);pos=16;cols=[];keys=[];rows=set();powers={}
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={};keys.append(key)
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;a,b=e&255,(e>>8)&255;assert e>>16==0
   if a not in powers:powers[a]=pow(2,a,prime)
   dd[b]=(dd.get(b,0)+co*powers[a])%prime
  p=nmod_poly([dd.get(b,0)for b in range(max(dd,default=-1)+1)],prime)
  if p:col[row]=p;rows.add(row)
 cols.append(col)
assert pos==len(raw);zero=nmod_poly([],prime);tau=nmod_poly([0,1],prime);cover=6*tau*(tau-2)*(tau-4)*(9-2*tau);reports=[]
for t in range(nt):
 lhs={}
 for j,c in enumerate(N[t]):
  if c:
   for row,p in cols[j].items():lhs[row]=lhs.get(row,zero)+c*p
 rhs={r:cover**exponent*p for r,p in cols[ns+t].items()};bad=[]
 for row in sorted(rows):
  if lhs.get(row,zero)!=rhs.get(row,zero):bad.append(row)
 report={'target_key':keys[ns+t],'nonzero_source_coefficients':sum(bool(p)for p in N[t]),'max_coefficient_tau_degree':max((p.degree()for p in N[t]),default=-1),'all_word_rows':len(rows),'failed_rows':len(bad),'first_failed_rows':bad[:5]};reports.append(report);print(report,'seconds',time.monotonic()-st,flush=True)
out={'status':'PASS_INDEPENDENT_ALL_ROWS_GF_TAU_POLYNOMIAL_LIFT'if all(not r['failed_rows']for r in reports)else'FAIL_INDEPENDENT_GF_POLYNOMIAL_LIFT_REQUIRES_INVESTIGATION','prime':prime,'k':'2','cover_exponent':exponent,'reports':reports,'scope':'EntireτpolynomialidentitybutonlyFINITEcharacteristicandfixedκ2. Nochar0necessity/κsurface/ASclassificationclaimed.','seconds':time.monotonic()-st};Path('work/6352_independent_last_prime_k2_GF_lift_check.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True)
