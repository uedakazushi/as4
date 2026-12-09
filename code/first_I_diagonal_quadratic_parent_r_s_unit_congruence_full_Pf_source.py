"""Fresh full495 chain with a base-unit C congruence in the direct165 prefix.

All original normalized immutable rows and ledgers must compare bytewise.
All330 new rows follow from actual original-C unit kernel contraction.
Native counts/time carry the whole fresh chain;1m/600s/2GiB,eachrow120s.
Historical stoppeddiscovery counts remain preserved,not reused as fresh work.
"""
import functools,gzip,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_unit_congruence_streamed_Pf_E_O_M_source.json'));a=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_source.json'));ctx=fmpq_mpoly_ctx.get(('r','s'));r,ss=ctx.gens();zero,one=ctx.constant(0),ctx.constant(1);base_products=int(s['native_products']);products=base_products;base_seconds=s['seconds'];maxdegree=[0,0];units=[r,ss,ss-1,ss+1,r*r*ss-1,r*r*ss+1,r*r*ss+3]
 def bound(c):
  data=c.to_dict();assert len(data)<=100000
  for j,d in enumerate(c.degrees()):maxdegree[j]=max(maxdegree[j],int(d));assert d<=24000
  assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in data.values());return c
 def times(c,d):
  nonlocal products
  products+=1;assert products<=1000000;return bound(c*d)
 encpoly=lambda row:ctx.from_dict({tuple(m):fmpq(v)for m,v in row});pol=lambda co:ctx.from_dict({(aa,bb):fmpq(v)for aa,bb,v in co});gv=a['actual_parent_common_kernel_g_div_i'];assert all(not c['imag']for c in gv);g11=gv[10];ratios=[];E=one
 for c in gv:
  num=times(encpoly(c['real']),encpoly(g11['den']));den=times(encpoly(c['den']),encpoly(g11['real']));g=num.gcd(den);num,den=num//g,den//g;ratios.append((num,den));E=times(E,den//E.gcd(den))
 V=[times(num,E//den)for num,den in ratios];assert V[10]==E;factors=[(str(f/f.leading_coefficient()),int(e))for f,e in E.factor()[1]];assert{f for f,e in factors}<={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 1','r^2*s + 3'};m1=[tuple(int(i==j)for i in range(7))for j in range(7)];CC=[[{m:encpoly(c['real'])for m,c in zip(m1,co)if c['real']}for co in row]for row in json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_C_L_polynomial_source.json'))['actual_polynomial_C']]
 for i,h in itertools.product(range(12),range(7)):assert not sum((times(row.get(m1[h],zero),v)for row,v in zip(CC[i],V)if row.get(m1[h],zero)and v),zero)
 F=[];scales=[];oldlabels=[]
 for rec in s['row_files']:
  raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];row=json.loads(gzip.decompress(raw));F.append({tuple(m):pol(c)for m,c in row['actual_unit_normalized_phase_coefficients']});scale=one
  for f,e in zip(units,row['actual_unit_factor_powers']):scale=times(scale,f**e)
  scales.append(scale);oldlabels.append(tuple(row['actual_original_Pf_label']))
 lookup={lab:i for i,lab in enumerate(oldlabels)};alllabels=oldlabels+[tuple(sorted(I+(10,)))for I in itertools.combinations([i for i in range(12)if i!=10],7)];directory=ROOT/'work/general_quadratic_rs_kernel_derived_Pf_rows';directory.mkdir(exist_ok=True);out={'status':'PARTIAL_ACTUAL_KERNEL_DERIVED_FULL495_PF_SOURCE','working_base':s['working_base'],'actual_unit_kernel_vector':[str(v)for v in V],'actual_kernel_pivot10_component_unit_E':str(E),'actual_E_baseunit_factors':factors,'all84_actual_CV_coefficients_exact_zero':True,'base_prefix_native_products':base_products,'original_Pf_labels':[list(lab)for lab in alllabels],'row_files':s['row_files'][:],'actual_unit_normalized_original_P_L_targets':s['actual_unit_normalized_original_P_L_targets'],'actual_target_unit_factor_powers':s['actual_target_unit_factor_powers'],'derivation':'Exterior contraction i_V(C^4)=0;newrow is E times actualoriginalPf before recordedworkingunitnormalization. Onlyone freshdirect8Pf audit is claimed,not330directcomputations.'};path=ROOT/'work/first_I_diagonal_quadratic_parent_r_s_unit_congruence_full_Pf_source.json'
 def normalize(row):
  g=zero
  for c in row.values():g=g.gcd(c)
  scale=one;powers=[]
  for f in units:
   e=0
   while g:
    q,rem=divmod(g,f)
    if rem:break
    g=q;scale=times(scale,f);e+=1
   powers.append(e)
  return{m:c//scale for m,c in row.items()},powers
 pack=lambda row:[[list(m),[[int(aa),int(bb),str(v)]for(aa,bb),v in sorted(c.to_dict().items())]]for m,c in sorted(row.items())]
 def snapshot(force=False):
  out.update(native_products=products,native_extension_products=products-base_products,native_max_degree=maxdegree,seconds=base_seconds+time.monotonic()-st)
  if force or (len(out['row_files'])-165)%16==0:path.write_text(json.dumps(out,indent=2)+'\n')

 def pmul(f,g):
  result={}
  for m,c in f.items():
   for nn,d in g.items():mm=tuple(a+b for a,b in zip(m,nn));result[mm]=bound(result.get(mm,zero)+times(c,d))
  return{m:c for m,c in result.items()if c}
 @functools.cache
 def directpf(ix):
  if not ix:return{(0,)*7:one}
  result={}
  for j in range(1,len(ix)):
   for m,c in pmul(CC[ix[0]][ix[j]],directpf(ix[1:j]+ix[j+1:])).items():result[m]=bound(result.get(m,zero)+(-1)**(j+1)*c)
  return{m:c for m,c in result.items()if c}
 snapshot()
 try:
  for k,I in enumerate(itertools.combinations([i for i in range(12)if i!=10],7)):
   signal.alarm(120);row={};terms=[]
   for j in [i for i in range(12)if i!=10]:
    if j in I or not V[j]:continue
    lab=tuple(sorted(I+(j,)));index=lookup[lab];sign=-1 if (sum(i<j for i in I)-sum(i<10 for i in I)+1)%2 else 1;co=times(V[j],scales[index])*sign;terms.append([index,j,sign])
    for m,c in F[index].items():row[m]=bound(row.get(m,zero)+times(co,c))
   row={m:c for m,c in row.items()if c}
   if k==0:
    audit={m:times(E,c)for m,c in directpf(tuple(sorted(I+(10,)))).items()};assert row==audit;out['fresh_actual_first_8Pf_all_coefficients_exact']=True
   row,powers=normalize(row);data={'actual_original_Pf_label':list(tuple(sorted(I+(10,)))),'actual_unit_normalized_phase_coefficients':pack(row),'actual_unit_factor_powers':powers,'actual_exterior_kernel_combination_old_Pf_index_kernel_component_sign':terms,'actual_original_Pf_baseunit_multiplier_E':str(E)};raw=gzip.compress((json.dumps(data,separators=(',',':'))+'\n').encode(),mtime=0);rp=directory/f'row{k:03d}.json.gz'
   if rp.exists():assert rp.read_bytes()==raw
   else:rp.write_bytes(raw)
   out['row_files'].append({'path':str(rp.relative_to(ROOT)),'sha256':hashlib.sha256(raw).hexdigest()});snapshot();assert base_seconds+time.monotonic()-st<600
   if k%16==15:print('GENERAL_QUADRATIC_RS_CONGRUENCE_KERNEL_DERIVED_PF',k+1,'of330','products_total',products,'seconds_total',base_seconds+time.monotonic()-st,flush=True)
  out['status']='EXACT_ALL495_ACTUAL_ORIGINAL_PF_VIA_165_AND_UNIT_KERNEL_EXTERIOR_IDENTITY'
 finally:signal.alarm(0);snapshot(True)
 print(out['status'],'products_total',products,'seconds_total',base_seconds+time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
