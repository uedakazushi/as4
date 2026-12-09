"""Independent fresh exact165 verification through a base-unit C congruence.

Every old normalized row and its restored original factor ledger must match
immutable bytes. Original discovery costs remain in preserved WIP archives.
No larger degree/product/time/memory budget is used.
"""
import functools,gzip,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();base_seconds=0;signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_C_L_polynomial_source.json'));ctx=fmpq_mpoly_ctx.get(('r','s'));r,ss=ctx.gens();zero,one=ctx.constant(0),ctx.constant(1);products=0;maxdegree=[0,0];units=[r,ss,ss-1,ss+1,r*r*ss-1,r*r*ss+1,r*r*ss+3];labels=list(itertools.combinations([i for i in range(12)if i!=10],8));m1=[tuple(int(i==j)for i in range(7))for j in range(7)];m4=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)]
 def dec(c):assert not c['imag']and c['den']==[[[0,0],'1']];return ctx.from_dict({tuple(m):fmpq(v)for m,v in c['real']})
 C=[[{m:dec(c)for m,c in zip(m1,co)if dec(c)}for co in row]for row in s['actual_polynomial_C']];L=[{m:dec(c)for m,c in zip(m1,row)if dec(c)}for row in s['actual_polynomial_original_L_components']];p=1009
 # Independent faster derivation: divide actual C by a base-unit diagonal
 # congruence before Pf recursion. Restore every original row's factor ledger.
 row_unit_weights=[[0]*7 for _ in range(12)]
 for i,v in enumerate([1,0,0,0,0,0,0,0,1,1,1,2]):row_unit_weights[i][1]=v
 for i,v in enumerate([1,1,2,2,3,2,2,0,0,0,0,0]):row_unit_weights[i][2]=v
 row_unit_weights[3][4]=1
 diagonal=[ss**w[1]*(ss-1)**w[2]*(r*r*ss-1)**w[4]for w in row_unit_weights]
 for i,j in itertools.product(range(12),repeat=2):
  factor=diagonal[i]*diagonal[j]
  for m,c in list(C[i][j].items()):
   q,rem=divmod(c,factor);assert not rem;products+=1;assert products<=1000000;assert q*factor==c;C[i][j][m]=q
 def restore_powers(powers,label):return[e+sum(row_unit_weights[i][j]for i in label)for j,e in enumerate(powers)]
 def ev(c):return sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,m[0],p)*pow(3,m[1],p)for m,v in c.to_dict().items())%p
 CF=[[{m:ev(c)for m,c in co.items()if ev(c)}for co in row]for row in C]
 def fm(a,b):
  out={}
  for m,c in a.items():
   for nn,d in b.items():mm=tuple(a+b for a,b in zip(m,nn));out[mm]=(out.get(mm,0)+c*d)%p
  return{m:c for m,c in out.items()if c}
 @functools.cache
 def fp(ix):
  if not ix:return{(0,)*7:1}
  out={}
  for j in range(1,len(ix)):
   for m,c in fm(CF[ix[0]][ix[j]],fp(ix[1:j]+ix[j+1:])).items():out[m]=(out.get(m,0)+(-1)**(j+1)*c)%p
  return{m:c for m,c in out.items()if c}
 A=[[fp(lab).get(m,0)for m in m4]for lab in labels];rank=nmod_mat(A,p).rank();PF=fp(tuple(range(6)));aug=[nmod_mat(A+[[fm(PF,{m:ev(c)for m,c in row.items()if ev(c)}).get(m,0)for m in m4]],p).rank()for row in L];print('FINITE_GENERAL_QUADRATIC_RS_PF_TARGET_RANKS',rank,aug,'seconds',time.monotonic()-st,flush=True)
 def bound(c):
  data=c.to_dict();assert len(data)<=100000
  for j,d in enumerate(c.degrees()):maxdegree[j]=max(maxdegree[j],d);assert d<=24000
  assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in data.values());return c
 def pmul(a,b):
  nonlocal products
  out={}
  for m,c in a.items():
   for nn,d in b.items():products+=1;assert products<=1000000;mm=tuple(a+b for a,b in zip(m,nn));out[mm]=bound(out.get(mm,zero)+bound(c*d))
  return{m:c for m,c in out.items()if c}
 memo={}
 def pf(ix):
  if ix in memo:return memo[ix]
  if not ix:return{(0,)*7:one}
  out={}
  for j in range(1,len(ix)):
   for m,c in pmul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])).items():out[m]=bound(out.get(m,zero)+(-1)**(j+1)*c)
  out={m:c for m,c in out.items()if c}
  if len(ix)<8:memo[ix]=out
  return out
 def normalize(row):
  gcd=zero
  for c in row.values():gcd=gcd.gcd(c)
  scale=one;powers=[]
  for f in units:
   e=0
   while gcd:
    q,rem=divmod(gcd,f)
    if rem:break
    gcd=q;scale*=f;e+=1
   powers.append(e)
  return{m:c//scale for m,c in row.items()},powers
 def pack(row):return[[list(m),[[int(a),int(b),str(v)]for(a,b),v in sorted(c.to_dict().items())]]for m,c in sorted(row.items())]
 directory=ROOT/'work/general_quadratic_rs_original_Pf_rows';directory.mkdir(exist_ok=True);out={'status':'PARTIAL_STREAMED_GENERAL_QUADRATIC_RS_ACTUAL_PF_SOURCE','parameters':['r','s'],'working_base':'r*s*(s-1)*(s+1)*(r2s-1)*(r2s+1)*(r2s+3)unit;completed158n1branchwillbeGlued','structural_working_unit_factor_order':['r','s','s-1','s+1','r2s-1','r2s+1','r2s+3'],'original_Pf_labels':[list(lab)for lab in labels],'actual_C_baseunit_diagonal_congruence_row_factor_powers':row_unit_weights,'all_actual_C_entry_congruence_division_identities_exact':True,'row_files':[],'actual_unit_normalized_original_P_L_targets':[],'actual_target_unit_factor_powers':[]};path=ROOT/'work/first_I_diagonal_quadratic_parent_r_s_unit_congruence_streamed_Pf_E_O_M_source.json'
 def snapshot():out.update(native_products=products,native_max_degree=list(map(int,maxdegree)),seconds=base_seconds+time.monotonic()-st);path.write_text(json.dumps(out,indent=2)+'\n')
 snapshot()
 try:
  for j,lab in enumerate(labels):
   signal.alarm(120);row,powers=normalize(pf(lab));powers=restore_powers(powers,lab);data={'actual_original_Pf_label':list(lab),'actual_unit_normalized_phase_coefficients':pack(row),'actual_unit_factor_powers':powers};raw=gzip.compress((json.dumps(data,separators=(',',':'))+'\n').encode(),mtime=0);rowpath=directory/f'row{j:03d}.json.gz';
   if rowpath.exists():assert rowpath.read_bytes()==raw
   else:rowpath.write_bytes(raw)
   out['row_files'].append({'path':str(rowpath.relative_to(ROOT)),'sha256':hashlib.sha256(raw).hexdigest()});snapshot();assert base_seconds+time.monotonic()-st<600
   if j%8==7:print('GENERAL_QUADRATIC_RS_ACTUAL_PF',j+1,'of165','products',products,'seconds',time.monotonic()-st,flush=True)
  P=pf(tuple(range(6)))
  for row in L:
   signal.alarm(120);target,powers=normalize(pmul(P,row));out['actual_unit_normalized_original_P_L_targets'].append(pack(target));out['actual_target_unit_factor_powers'].append(restore_powers(powers,tuple(range(6))));assert base_seconds+time.monotonic()-st<600
  out['status']='EXACT_ALL165_ORIGINAL_QUADRATIC_PARENT_RS_PF_AND_E_O_M_VIA_UNIT_CONGRUENCE'
 finally:signal.alarm(0);snapshot()
 print(out['status'],'seconds',time.monotonic()-st,'products',products,'degrees',maxdegree,flush=True);return out

if __name__=='__main__':run()
