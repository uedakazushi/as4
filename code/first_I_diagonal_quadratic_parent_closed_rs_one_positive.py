"""At rs=1, exact quadratic-field positive beta*P*E/M identities.

No remaining r parameter; every original phase coefficient and both field
components are retained. Finite indices discover a QQ square solve only;
full exact source multiplication is the proof.2m cells/40000bit/1mproducts,
120s stages/600s/2GiB,original source degrees<=100.
"""
import argparse,base64,gc,gzip,hashlib,itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mat,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
SOURCE='certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz'

def run(case='t2_25over6',r_power=-1):
 assert r_power in[-1,0];st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));c1=-98 if case=='t2_25over6'else 6;gold=archive(SOURCE);src=gold['fresh_full495Pf_via_actual_unit_kernel'];p=1009;sv=next(s for s in range(p)if(s*s+c1*s+1)%p==0);m4=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)];m5=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),5)];m5idx={m:j for j,m in enumerate(m5)};powers={0:(1,0),1:(0,1),-1:(-c1,-1)}
 if any(not(ROOT/rec['path']).exists()for rec in src['row_files']):
  cache=archive('research_inputs/first_I_diagonal_general_quadratic_parent_rs_verified495_Pf_rows.json.gz');assert cache['source_certificate_sha256']==hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()
  for i,rec in enumerate(src['row_files']):
   raw=base64.b64decode(cache['rows'][i]['gzip_base64']);assert hashlib.sha256(raw).hexdigest()==rec['sha256'];path=ROOT/rec['path'];path.parent.mkdir(exist_ok=True,parents=True)
   if path.exists():assert path.read_bytes()==raw
   else:path.write_bytes(raw)
  del cache;gc.collect()
 for j in range(2,101):a,b=powers[j-1];powers[j]=(-b,a-c1*b)
 for j in range(-2,-101,-1):a,b=powers[j+1];powers[j]=(-c1*a+b,-a)
 products=0;maxbits=0
 def bound(pair):
  nonlocal maxbits
  for c in pair:maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
  return pair
 def add(a,b):return bound((a[0]+b[0],a[1]+b[1]))
 def mul(a,b):
  nonlocal products
  products+=3;assert products<=1000000;c,d=a;e,f=b;p0=c*e;p1=d*f;p2=(c+d)*(e+f);return bound((p0-p1,p2-p0-(c1+1)*p1))
 def reduce(co):
  a,b=fmpq(0),fmpq(0)
  for rdeg,sdeg,c in co:
   assert 0<=rdeg<=100 and 0<=sdeg<=100;c=fmpq(c);pa,pb=powers[sdeg+r_power*rdeg];a+=c*pa;b+=c*pb
  return bound((a,b))
 def ev(v):return(int(v[0].numerator)%p*pow(int(v[0].denominator)%p,-1,p)+sv*int(v[1].numerator)%p*pow(int(v[1].denominator)%p,-1,p))%p
 rows=[];finite=[]
 for i,rec in enumerate(src['row_files']):
  signal.alarm(120);raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];row={tuple(m):reduce(co)for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']};rows.append(row);finite.append([ev(row.get(m,(fmpq(0),fmpq(0))))for m in m4])
 targets=[{tuple(m):reduce(co)for m,co in src['actual_unit_normalized_original_P_L_targets'][h]}for h in[0,2]];variables=[[i,k]for k in[6,5,4,3,2,1,0]for i in range(495)];A=[]
 for i,k in variables:
  row=[0]*len(m5)
  for m,v in zip(m4,finite[i]):row[m5idx[tuple(a+int(j==k)for j,a in enumerate(m))]]=v
  A.append(row)
 assert len(A)*len(m5)<=2000000;signal.alarm(120);R,rk=nmod_mat(A,p).transpose().rref();chosen=[next(j for j in range(len(A))if R[i,j])for i in range(rk)];basis=[A[j]for j in chosen];targetfinite=[]
 for tar in targets:
  tf=[0]*len(m5)
  for m,v in tar.items():tf[m5idx[tuple(a+int(j==6)for j,a in enumerate(m))]]=ev(v)
  targetfinite.append(tf)
 aug=[nmod_mat(basis+[tar],p).rank()for tar in targetfinite];print('FINITE_RS_ONE_BETA_MEMBERSHIP',case,'rank',rk,'aug',aug,'seconds',time.monotonic()-st,flush=True);assert aug==[rk,rk]
 B,rk2=nmod_mat(basis,p).rref();eq=[next(j for j in range(len(m5))if B[i,j])for i in range(rk2)];assert rk2==rk and(2*rk)**2<=2000000;variables=[variables[j]for j in chosen]
 def source(i,k,m):
  if not m[k]:return(fmpq(0),fmpq(0))
  return rows[i].get(tuple(a-int(j==k)for j,a in enumerate(m)),(fmpq(0),fmpq(0)))
 def target(h,m):
  if not m[6]:return(fmpq(0),fmpq(0))
  return targets[h].get(tuple(a-int(j==6)for j,a in enumerate(m)),(fmpq(0),fmpq(0)))
 AA=[];TT=[]
 for ej in eq:
  row0=[];row1=[]
  for i,k in variables:
   a,b=source(i,k,m5[ej]);row0.extend([a,-b]);row1.extend([b,a-c1*b])
  AA.extend([row0,row1]);t=[target(h,m5[ej])for h in range(2)];TT.extend([[v[0]for v in t],[v[1]for v in t]])
 signal.alarm(120);X=fmpq_mat(AA).solve(fmpq_mat(TT));weights=[]
 for j,var in enumerate(variables):weights.append([[X[2*j,h],X[2*j+1,h]]for h in range(2)])
 for row in weights:
  for pair in row:bound(pair)
 print('EXACT_RS_ONE_QQ_SOLVED',case,'N',2*rk,'bits',maxbits,'seconds',time.monotonic()-st,flush=True)
 for h in range(2):
  signal.alarm(120)
  for m in m5:
   value=(fmpq(0),fmpq(0))
   for j,(i,k)in enumerate(variables):
    pair=source(i,k,m)
    if any(pair)and any(weights[j][h]):value=add(value,mul(pair,weights[j][h]))
   assert value==target(h,m),('allphaseidentityfail',h,m)
  print('EXACT_RS_ONE_ALL462_PHASE_BOTH_FIELD_COMPONENTS_PASS',h,'products',products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_ORIGINAL_BETA_PL_E_M_AT_EXPLICIT_R_POWER_ALL_PHASE_BOTH_FIELD_COEFFICIENTS','case':case,'minimal_polynomial':[1,c1,1],'r_power_of_s':r_power,'specialization':('r=s^(-1)=-c1-s;thus n+t-1=0'if r_power==-1 else'r=1;thus n-t-1=0'),'source_certificate':SOURCE,'source_certificate_sha256':hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest(),'source_variables':variables,'positive_scalar_weights':[[[str(c)for c in pair]for pair in row]for row in weights],'actual_QQ_square_dimension':2*rk,'actual_matrix_cells':(2*rk)**2,'all_two_times462_phase_both_field_coefficients_exact':True,'native_field_products':products,'maximum_coefficient_bits':maxbits,'source_rows_sha256':{str(i):src['row_files'][i]['sha256']for i in sorted({i for i,k in variables})},'logical_conclusion':'AS gives P!=0 and originalnilpairing beta=baseunit*z6!=0 by160;hence E=M=0 at the displayed r specialization.ThreeL follows from160;no constructed membership assumption.','seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);print('PASS_RS_ONE_CLOSED_POSITIVE_IDENTITIES',case,'products',products,'bits',maxbits,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--case',default='t2_25over6');ap.add_argument('--save-to');ap.add_argument('--r-power',type=int,default=-1);a=ap.parse_args();out=run(a.case,a.r_power)
 if a.save_to:write_new_archive(ROOT/a.save_to,out)
