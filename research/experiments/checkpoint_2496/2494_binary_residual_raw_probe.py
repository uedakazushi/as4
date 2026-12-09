"""Exact maximal-minor norm gcd for the original generic residual rank9 matrix."""
import sys,json,gzip,runpy,itertools,time,random
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_poly,nmod_mat
start_raw=time.monotonic();family=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
for name in ['t','B','H','F','mu','muH','r','lambdaF','N','PAIRS','function','old','new','f','M','g','S']:globals()[name]=family[name]
data=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz').read_bytes()));Fs={j:function('v'+str(j),old['v'+str(j)])for j in [0,4,7]};Gs={j:function('v'+str(j)+'Z',new['v'+str(j)+'Z'])for j in [3,5,6,10]}
def add(a,b):
 out=dict(a)
 for mon,c in b.items():
  co=out.get(mon,F.zero)+c
  if co:out[mon]=co
  elif mon in out:del out[mon]
 return out
def scale(a,c):
 out={}
 for m,v in a.items():
  co=v*c
  if co:out[m]=co
 return out
def mul(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   mon=tuple(x+y for x,y in zip(ma,mb));co=out.get(mon,F.zero)+ca*cb
   if co:out[mon]=co
   elif mon in out:del out[mon]
 return out
def pfaffians(C,nvars):
 zz=(0,)*nvars
 @lru_cache(None)
 def pf(ix):
  if not ix:return{zz:F.one}
  if len(ix)==2:return C[ix[0]][ix[1]]
  out={}
  for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),F(-1 if j%2==0 else 1)))
  return out
 return pf
def matrix(values):
 C=[[{}for j in range(12)]for i in range(12)]
 for row,(i,j)in zip(N,PAIRS):
  out={}
  for k,co in enumerate(row):
   if co:out=add(out,scale(values[k],F(B(co))))
  C[i][j]=out;C[j][i]=scale(out,-F.one)
 return C
zz=(0,0);values={1:{zz:(F.one-r)/4},2:{zz:lambdaF},8:{zz:(F.one+3*r)/8},9:{zz:mu},11:{(1,0):F.one}}
values.update({j:{(1,0):c}for j,c in Fs.items()});values.update({j:{(0,1):c}for j,c in Gs.items()})
pf2=pfaffians(matrix(values),2);P2=pf2(tuple(range(6)))
residual=[mul(P2,{(1,1):F.one,zz:-F.one}),mul(P2,{(3,0):F.one,zz:-f})]
maxdeg=max(sum(m)for q in residual for m in q);two=[]
for ix in itertools.combinations(range(12),8):
 q=pf2(ix)
 if not q:continue
 deg=max(map(sum,q));char=next(iter((a+2*b)%3 for a,b in q));assert all((a+2*b)%3==char for a,b in q)
 for a in range(maxdeg-deg+1):
  for b in range(maxdeg-deg-a+1):
   if(char+a+2*b)%3==0:two.append({(i+a,j+b):c for(i,j),c in q.items()})
mon2=sorted({m for q in two+residual for m in q});assert len(mon2)==10
functional={}
for a,b in mon2:assert(a-b)%3==0;functional[(a,b)]=f**((a-b)//3)
assert all(functional.values())
for h,q in enumerate(two+residual):
 assert not sum((c*functional[m]for m,c in q.items()),F.zero),('ExactLaurentEvaluation',h)
prime,em,mm,rm=data['residual_embedding'];at=3;assert s.isprime(prime)
def sampleB(c):
 assert not c.imag
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(at,int(m[0]),prime)for m,a in poly.to_dict().items())%prime
 den=ev(c.den);assert den;return ev(c.real)*pow(den,-1,prime)%prime
def sampleH(c):return(sampleB(c.a)+em*sampleB(c.b))%prime
def sampleF(c):return(sampleH(c.a)+rm*sampleH(c.b))%prime
assert em*em%prime==sampleB(H.square)and rm*rm%prime==sampleH(F.square)and sampleH(muH)==mm
_,rank=nmod_mat([[sampleF(q.get(m,F.zero))for m in mon2]for q in two],prime).rref();assert rank==9
TT=t*t;low_expr=t*(TT-1)*(TT-2)*(TT-4)*(4*TT-7)*(TT-7)*(TT*TT-25*TT+36)*(625*TT*TT-3074*TT+7921)*(TT*TT-8*TT+25)*(TT*TT-4*TT+9)*(TT*TT-20*TT+28)
def upoly(poly):
 dd=poly.to_dict();size=max((int(m[0])for m in dd),default=0)+1;out=[fmpq(0)]*size
 for m,c in dd.items():out[int(m[0])]=c
 return fmpq_poly(out)
LOW=upoly(B(low_expr).real)
def monic(poly):return poly/poly[poly.degree()]if poly else poly
def strip_low(poly):
 while poly and poly.degree()>0:
  common=poly.gcd(LOW)
  if common.degree()==0:break
  quotient,remainder=divmod(poly,common);assert not remainder;poly=quotient
 return monic(poly)
def enc(poly):return[str(poly[j])for j in range(poly.degree()+1)]if poly else[]
def norm_polynomial(co):
 for step in range(2):co=co.norm()
 assert co
 if co.imag:num=upoly(co.real*co.real+co.imag*co.imag);den=upoly(co.den*co.den)
 else:num=upoly(co.real);den=upoly(co.den)
 common=num.gcd(den);num,rn=divmod(num,common);den,rd=divmod(den,common);assert not rn and not rd
 assert strip_low(den).degree()==0,('UnexpectedNormDenominator',den.degree())
 return monic(num),monic(den)
def determinant(mm):
 size=len(mm);left=[list(row)for row in mm];det=F.one
 for col in range(size):
  choice=next((j for j in range(col,size)if left[j][col]and left[j][col].norm()),None)
  if choice is None:return F.zero
  if choice!=col:left[col],left[choice]=left[choice],left[col];det=-det
  pivot=left[col][col];det*=pivot
  for row in range(col+1,size):
   if not left[row][col]:continue
   co=left[row][col]/pivot;left[row][col]=F.zero
   for j in range(col+1,size):left[row][j]-=co*left[col][j]
 return det

Pphi=sum((c*f**((a-b)//3)for(a,b),c in P2.items()),F.zero);assert Pphi*f==family['P'].co[0]
raw_rows=[[q.get(m,F.zero)for m in mon2]for q in two];mod_rows=[[sampleF(co)for co in row]for row in raw_rows];ncols=10;expected_rank=9
print('RAW_RESIDUAL_MATRIX_READY',len(raw_rows),ncols,'SECONDS',time.monotonic()-start_raw,flush=True)
records=[];running=None;seen=set();rng=random.Random(24940000)
for trial in range(8):
 row_order=list(range(len(raw_rows)));col_order=list(range(ncols))
 if trial:rng.shuffle(row_order);rng.shuffle(col_order)
 sample_matrix=nmod_mat([[mod_rows[i][j]for j in col_order]for i in row_order],prime);rr,rank0=sample_matrix.rref();cc=[next(j for j in range(rr.ncols())if rr[k,j])for k in range(rank0)];rt,rank1=sample_matrix.transpose().rref();rri=[next(j for j in range(rt.ncols())if rt[k,j])for k in range(rank1)];assert rank0==rank1==expected_rank;selected_rows=[row_order[j]for j in rri];selected_cols=[col_order[j]for j in cc];key=(tuple(sorted(selected_rows)),tuple(sorted(selected_cols)))
 if key in seen:continue
 seen.add(key);minor=[[raw_rows[i][j]for j in selected_cols]for i in selected_rows];print('RAW_RESIDUAL_DETERMINANT_START',trial,selected_rows,selected_cols,'SECONDS',time.monotonic()-start_raw,flush=True);det=determinant(minor)
 if not det:continue
 print('RAW_RESIDUAL_NORM_START',trial,'SECONDS',time.monotonic()-start_raw,flush=True);num,den=norm_polynomial(det);extra=strip_low(num);running=extra if running is None else monic(running.gcd(extra));records.append({'trial':trial,'rows':selected_rows,'columns':selected_cols,'norm_numerator':enc(num),'norm_denominator':enc(den),'extra_norm':enc(extra),'running_extra_gcd':enc(running)})
 report={'scope':'Exact originalresidual genericrank9 lowercertificate offLOW; fullclosedclassificationnotyetintegrated','status':'PASS_LOWER_RANK_OFF_LOW'if running.degree()==0 else'PARTIAL','source_rows':len(raw_rows),'monomials':mon2,'trials':records,'Pphi_times_f_equals_original_scaled_P':True,'seconds':time.monotonic()-start_raw};dest=Path('work/2494_binary_residual_raw_norm_gcd.json.gz');tmp=dest.with_suffix('.tmp');tmp.write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));tmp.replace(dest);print('RAW_RESIDUAL_NORM_GCD',trial,'NUMDEG',num.degree(),'EXTRADEG',extra.degree(),'GCDDEG',running.degree(),'SECONDS',time.monotonic()-start_raw,flush=True)
 if running.degree()==0:break
print('RAW_RESIDUAL_PROBE_FINISHED','GCDDEG',None if running is None else running.degree(),'SECONDS',time.monotonic()-start_raw,flush=True)
