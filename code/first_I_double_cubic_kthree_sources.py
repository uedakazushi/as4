"""Fresh fixed-kappa3 original polynomial matrices, with no discovery code."""
from pathlib import Path
import struct,json,gzip,hashlib
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly

def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def write_raw_records(destination,keys,columns,ns):
 rows=set().union(*(set(c)for c in columns));nt=len(keys)-ns
 with open(destination,'wb')as f:
  f.write(struct.pack('<IIII',0x4153344C,ns,len(rows),nt));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<I',0))
  for c in columns:
   f.write(struct.pack('<I',len(c)))
   for word,d in sorted(c.items()):
    f.write(struct.pack('<QI',word,len(d)))
    for e,z in sorted(d.items(),reverse=True):
     assert 0<=e<256 and z;b=str(int(z)).encode();f.write(struct.pack('<II',e,len(b))+b)
 return {'sources':ns,'targets':nt,'all_word_rows':len(rows),'matrix_sha256':sha(destination),'source_keys':keys[:ns],'target_keys':keys[ns:]}

def specialize_original_L_root(source,destination):
 data=Path(source).read_bytes();magic,reserved,ns,nt=struct.unpack_from('<IIII',data);assert(magic,reserved,ns,nt)==(0x4153344B,0,848,3);at=16;keys=[];cols=[];three=[3**i for i in range(256)]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',data,at);at+=8;assert key not in keys;keys.append(key);c={}
  for _ in range(nr):
   word,nn=struct.unpack_from('<QI',data,at);at+=12;d={}
   for _ in range(nn):
    e,n=struct.unpack_from('<II',data,at);at+=8;z=int(data[at:at+n]);at+=n;assert e<65536;ex=e>>8;d[ex]=d.get(ex,0)+z*three[e&255]
   d={e:z for e,z in d.items()if z}
   if d:assert word not in c;c[word]=d
  cols.append(c)
 assert at==len(data)and keys[ns:]==[6000,6001,6002]
 return write_raw_records(destination,keys,cols,ns)

def build_original_B_matrix(source_json,L_phase_json,nine_json,six_json,B_json,normalizers_json,legacy_json,actual_form_ratios_json,destination):
 source=json.load(open(source_json));nine=json.load(open(nine_json));six=json.load(open(six_json));Bdata=json.load(open(B_json));norms=json.load(open(normalizers_json));legacy=json.load(open(legacy_json));ratios=json.load(open(actual_form_ratios_json));Ldata=json.load(open(L_phase_json))
 zc=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));zc3=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('s',));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));w3=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('s',));W=w3.gens()[:9];s=w3.gen(9);zero=w3.constant(0);pc=fmpq_mpoly_ctx.get(('k','tau'))
 def spec(text,old,new,n):
  d={}
  for e,c in fmpq_mpoly(text,old).to_dict().items():
   ex=tuple(e[:n])+(int(e[n+1]),);d[ex]=d.get(ex,0)+c*3**int(e[n])
  return new.from_dict(d)
 def scalar(text,ctx,n):
  d={}
  for e,c in fmpq_mpoly(text,pc).to_dict().items():
   ex=(0,)*n+(int(e[1]),);d[ex]=d.get(ex,0)+c*3**int(e[0])
  return ctx.from_dict(d)
 images=[spec(x,wc,w3,9)for x in nine['restricted12top_scaled']]
 def pull(text):return spec(text,zc,zc3,12).compose(*(images+[s]))
 def canonical(p):
  if not p:return p,0,'0'
  e=min(int(x[9])for x in p.monoms());q=w3.from_dict({tuple(x[:9])+(int(x[9])-e,):c for x,c in p.to_dict().items()});lead=q.leading_coefficient();return q/lead,e,str(lead)
 Q=[spec(x,wc,w3,9)for x in nine['quadrics']];P=spec(nine['P'],wc,w3,9);bindings=[]
 for label,raw,old in [('P',source['P'],P)]+[(str(i),x,q)for i,(x,q)in enumerate(zip(source['quadrics'],Q))]:
  a,ae,aq=canonical(pull(raw));b,be,bq=canonical(old);assert a==b,('ORIGINAL_Q_P_BINDING',label);bindings.append({'form':label,'fresh_tau_unit_power':ae,'old_tau_unit_power':be,'fresh_QQ_scalar':aq,'old_QQ_scalar':bq})
 L=[[scalar(x,w3,9)for x in r['descended_L_coefficients']]for r in Ldata['reports']];assert len(L)==3
 assert all(not sum((a*b for a,b in zip(row,images)),zero)for row in L)
 frame=list(images);frame[0]=images[0]+2*images[7];assert all(frame[j]==3*W[i]for i,j in enumerate(nine['free']))
 M=[list(row)for row in L]
 for row in M:row[7]-=2*row[0]
 A=[[row[j]for j in[7,2,10]]for row in M];det=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);assert det and det.total_degree()==0
 vc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));v3=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('s',));V=v3.gens()[:6];G6=[spec(x,vc,v3,6)for x in six['images']];assert all(G6[j]==3*V[i]for i,j in enumerate(six['free_indices']));Bv=[[scalar(x,v3,6)for x in row]for row in Bdata['B_rows']];assert all(not sum((a*b for a,b in zip(row,G6)),v3.constant(0))for row in Bv)
 for i,row in enumerate(Bv):
  for j,col in enumerate(Bdata['pivot_columns']):
   if i==j:assert row[col]and row[col].total_degree()==0
   else:assert not row[col]
 oldratio={r['key']:r for r in ratios['records']};forms={};key=0
 for q in Q:
  for i in range(9):
   for j in range(i,9):
    p=q*W[i]*W[j];rr=oldratio[key];assert p or rr.get('both_zero');forms[key]=p*(fmpq(rr['actual_to_old_original_form_QQ_unit'])if p else 1);key+=1
 assert key==675 and len(norms)==495
 for j,(raw,norm)in enumerate(zip(source['original_all495_Pf8'],norms)):
  p=pull(raw)
  if p:
   assert not norm.get('zero_source_not_divided');a,b=norm['k_tau_unit_powers_divided'];p*=fmpq(norm['QQscale'])/3**int(a)
   if b:
    assert all(e[9]>=b for e in p.monoms());p=w3.from_dict({tuple(e[:9])+(int(e[9])-int(b),):c for e,c in p.to_dict().items()})
  forms[20000+j]=p
 assert len(legacy['records'])==33
 for r in legacy['records']:
  p=forms[r['original_Pf_key']]
  if r.get('both_zero'):assert not p
  else:
   assert r['unit_factor_powers']==[0]*6;p*=fmpq(r['numerator_QQ'])/fmpq(r['denominator_QQ'])
  forms[r['legacy_source_key']]=p
 for i,row in enumerate(Bdata['B_rows']):
  b=sum((scalar(x,w3,9)*W[j]for j,x in enumerate(row)),zero);p=P*b;rr=oldratio[8000+i];assert p or rr.get('both_zero');forms[8000+i]=p*(fmpq(rr['actual_to_old_original_form_QQ_unit'])if p else 1)
 keys=list(range(708))+list(range(20000,20495))+[8000,8001,8002];assert set(forms)==set(keys);columns=[]
 for key in keys:
  c={}
  for e,z in forms[key].to_dict().items():
   assert sum(e[:9])==4 and z.denominator==1;word=sum(int(x)<<(4*i)for i,x in enumerate(e[:9]));power=int(e[9]);assert power not in c.get(word,{});c.setdefault(word,{})[power]=int(z)
  columns.append(c)
 result=write_raw_records(destination,keys,columns,1203);result.update(original_Q_P_bindings=bindings,original_L_unit_pivot_determinant=str(det),G9_full_original_L_kernel_by_constant_unit_pivots=True,G6_full_B_kernel_by_constant_unit_pivots=True,all495_Pf_normalizations_only_QQ_and_tau_units=True,all33_legacy_Pf_QQ_unit_multiples_of_fresh_original_Pf=True,all675_Q_sources_and_three_PB_targets_original_QQ_unit_binding=True)
 return result
