from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,struct,math,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
import sys
start=time.monotonic();K=int(sys.argv[6]);assert K!=0;sourcepath,Lpath,inputpath,destination,reportprefix=map(Path,sys.argv[1:6]);frozen=json.load(open(inputpath));Ldata=json.load(open(Lpath));source=json.load(open(sourcepath));sourcehash=hashlib.sha256(json.dumps({k:v for k,v in source.items()if k!='seconds'},sort_keys=True,separators=(',',':')).encode()).hexdigest();assert sourcehash==frozen['original_source_canonical_sha256'];root={'hydrated_source_sha256':{sourcepath.name:hashlib.file_digest(open(sourcepath,'rb'),'sha256').hexdigest()},'all_three_original_PL_residual_target_bindings':Ldata['reports']};assert source['no_construction_L_assumed']and source['removed_only_QQ_constants_and_k_tau_unit_powers']
archives={x['scratch_name']:x for x in frozen['archive_sources']}
def load(name):
 record=archives[name];data=(inputpath.parent.parent/record['archive']).read_bytes();data=gzip.decompress(data)if record['gzip']else data;assert hashlib.sha256(data).hexdigest()==record['uncompressed_sha256'];return json.loads(data)
nine=load('5889_double_surface_conditional_model.json');six=load('5906_conditional_six_free_model.json');Bdata=load('6594_original_nine_flat_B_targets.json');assert six==json.load(gzip.open(inputpath.parent.parent/frozen['flat_six_frozen_model_archive'],'rt'))
zc=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));z5=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('s',));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));w5=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('s',));vc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));v5=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('s',));pc=fmpq_mpoly_ctx.get(('k','tau'));W=w5.gens()[:9];s=w5.gen(9);zero=w5.constant(0)
def spec(text,old,new,n):
 d={}
 for e,c in fmpq_mpoly(text,old).to_dict().items():
  key=tuple(e[:n])+(int(e[n+1]),);d[key]=d.get(key,0)+c*K**int(e[n])
 return new.from_dict(d)
def scalar(text,ctx,n):
 d={}
 for e,c in fmpq_mpoly(text,pc).to_dict().items():
  key=(0,)*n+(int(e[1]),);d[key]=d.get(key,0)+c*K**int(e[0])
 return ctx.from_dict(d)
images=[spec(x,wc,w5,9)for x in nine['restricted12top_scaled']]
def pull(text):return spec(text,zc,z5,12).compose(*(images+[s]))
L=[[scalar(x,w5,9)for x in row['descended_L_coefficients']]for row in root['all_three_original_PL_residual_target_bindings']];assert all(not sum((a*b for a,b in zip(row,images)),zero)for row in L);frame=images.copy();frame[0]=images[0]+2*images[7];assert all(frame[j]==K*W[i]for i,j in enumerate(nine['free']));M=[row.copy()for row in L]
for row in M:row[7]-=2*row[0]
A=[[row[j]for j in[7,2,10]]for row in M];det=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);assert det==w5.constant(32*K**3)
V=v5.gens()[:6];G6=[spec(x,vc,v5,6)for x in six['images']];assert all(G6[j]==K*V[i]for i,j in enumerate(six['free_indices']));B=[[scalar(x,w5,9)for x in row]for row in Bdata['B_rows']];assert len(B)==3 and Bdata['pivot_columns']==[2,4,5]
# Evaluate the three B rows on the six-model in its own polynomial context.
Bv=[[scalar(x,v5,6)for x in row]for row in Bdata['B_rows']];assert all(not sum((a*b for a,b in zip(row,G6)),v5.constant(0))for row in Bv)
for i,row in enumerate(B):
 for j,col in enumerate(Bdata['pivot_columns']):assert row[col]==w5.constant([12*K,12*K,24*K][i])if i==j else not row[col]
Q=[pull(x)for x in source['quadrics']];P=pull(source['P']);oldQ=[spec(x,wc,w5,9)for x in nine['quadrics']];oldP=spec(nine['P'],wc,w5,9);bindings=[]
def canonical(p):
 if not p:return p,0,Fraction(0)
 power=min(int(e[9])for e in p.monoms());q=w5.from_dict({tuple(e[:9])+(int(e[9])-power,):c for e,c in p.to_dict().items()});lead=q.leading_coefficient();return q/lead,power,Fraction(str(lead))
for label,fresh,old in [('P',P,oldP)]+[(str(i),q,o)for i,(q,o)in enumerate(zip(Q,oldQ))]:
 a,ae,aq=canonical(fresh);b,be,bq=canonical(old);assert a==b,('FRESH_ORIGINAL_Q_P_MISMATCH',label);bindings.append({'form':label,'both_zero':not bool(a),'fresh_tau_power':ae,'old_tau_power':be,'fresh_QQ_leading':str(aq),'old_QQ_leading':str(bq)})
path=destination;normalizers=[];allwords=set();columns=0;rawhash=hashlib.sha256()
with open(path,'wb')as out:
 def write(data):out.write(data);rawhash.update(data)
 write(struct.pack('<IIII',0x4153344B,0,1170,3))
 def emit(key,form,role,origin):
  global columns
  data=form.to_dict();D=math.lcm(*(int(c.denominator)for c in data.values()));G=math.gcd(*(abs(int(c*D))for c in data.values()))if data else 1;power=min(int(e[9])for e in data)if data else 0;records={}
  for e,c in data.items():
   assert sum(e[:9])==4;word=sum(int(x)<<(4*i)for i,x in enumerate(e[:9]));degree=int(e[9])-power;assert 0<=degree<256;records.setdefault(word,{})[degree]=int(c*D)//G;allwords.add(word)
  write(struct.pack('<II',key,len(records)))
  for word,terms in sorted(records.items()):
   write(struct.pack('<QI',word,len(terms)))
   for degree,n in sorted(terms.items()):text=str(n).encode();write(struct.pack('<II',degree<<8,len(text))+text)
  normalizers.append({'key':key,'role':role,'origin':origin,'zero_source_or_target':not bool(data),'QQ_multiplier_to_fresh_original_form':str(Fraction(D,G)),'tau_power_divided':power,'nonzero_word_rows':len(records)});columns+=1
 key=0
 for qi,q in enumerate(Q):
  for i in range(9):
   for j in range(i,9):emit(key,q*W[i]*W[j],'source',{'kind':'fresh_original_Q_times_quadratic_monomial','Q_index':qi,'w_pair':[i,j]});key+=1
 assert key==675
 for j,pf in enumerate(source['original_all495_Pf8']):
  emit(20000+j,pull(pf),'source',{'kind':'fresh_original_Pf8','original_index':j})
  if(j+1)%100==0:print('KFIVE_ORIGINAL_NINE_FRESH_PF',j+1,flush=True)
 for i,row in enumerate(B):emit(8000+i,P*sum((c*w for c,w in zip(row,W)),zero),'target',{'kind':'fresh_original_selected_P_times_fixed_B','B_index':i})
assert columns==1173;words=sorted(allwords);Path(str(reportprefix)+'_words.txt').write_text(str(len(words))+'\n'+'\n'.join(map(str,words))+'\n');Path(str(reportprefix)+'_normalizers.json').write_text(json.dumps(normalizers,indent=2)+'\n');report=dict(status='FRESH_FIXED_SIGNED_KAPPA_ORIGINAL_NINE_Q15_ALL495PF_AND_THREE_PB_SOURCE_MATRIX_NO_B_NECESSITY_YET',specialization_kappa=K,source_count=1170,target_count=3,rows=len(words),target_keys=[8000,8001,8002],source_root_path=str(path),source_root_raw_sha256=rawhash.hexdigest(),source_root_raw_bytes=path.stat().st_size,original_source_json_sha256=root['hydrated_source_sha256'][sourcepath.name],original_source_does_not_assume_L=True,original_L_now_available_from='CONDITIONAL source construction: L definitions supplied; original L necessity requires independent proof',G9_original_L_kernel_all27_components_zero=True,G9_free_coordinates_scaled_by_kappa=True,G9_full_L_kernel_pivot_determinant=str(32*K**3),G6_full_B_kernel_pivot_diagonal=[12*K,12*K,24*K],G6_B_all18components_zero=True,same_G6_as_frozen_closed_flat_six_parent=True,source_and_target_normalizers_only_nonzero_QQ_and_tau_units=True,fresh_original_Q_P_bindings=bindings,legacy33_duplicate_Pf_not_needed=True,seconds=time.monotonic()-start,scope='Fresh original Q/P/Pf construction in the supplied L kernel; original L necessity is a separate proof stage; B necessity and flat-six containment are not assumed or proved by source generation. Every PB target must independently be shown in the source span before AS exclusion.');Path(str(reportprefix)+'_binding.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['rows'],report['source_root_raw_bytes'],report['seconds'],flush=True)
