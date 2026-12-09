from pathlib import Path
import struct,json,hashlib,time,sys
from flint import nmod_mat
st=time.monotonic();src,out=sys.argv[1:3];p=1000000007;x=17
b=Path(src).read_bytes();magic,zero,ns,nt=struct.unpack_from('<IIII',b);assert magic in [0x4153344D,0x4153344B] and zero==0;at=16;cols=[];keys=[];values=[];cost=[]
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',b,at);at+=8;col=[];ev={};degree=0;terms=0
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',b,at);at+=12;poly=[];v=0
  for _ in range(nn):
   if magic==0x4153344D:a,c,nc=struct.unpack_from('<III',b,at);at+=12
   else:ex,nc=struct.unpack_from('<II',b,at);at+=8;assert ex>>16==0;a,c=ex&255,ex>>8
   s=b[at:at+nc];at+=nc;assert c==0 and a<256
   poly.append((a,s));v=(v+int(s)*pow(x,a,p))%p;degree=max(degree,a);terms+=1
  col.append((row,poly));ev[row]=v
 cols.append(col);keys.append(key);values.append(ev);cost.append((degree,terms,nr,key))
assert at==len(b);del b
rows=sorted(set().union(*(set(c)for c in values)));order=sorted(range(ns),key=lambda j:(cost[j][0]//8,(keys[j]*2654435761)%4294967296,cost[j]));mat=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],p)
rr,rank=mat.rref();selected=[]
for i in range(rank):
 pivot=next(j for j in range(ns)if rr[i,j]);selected.append(order[pivot])
tr=nmod_mat([[values[j].get(r,0)for r in rows]for j in selected],p);rt,rank2=tr.rref();assert rank2==rank
minor=[rows[next(j for j in range(len(rows))if rt[i,j])]for i in range(rank)]
square=nmod_mat([[values[j].get(r,0)for j in selected]for r in minor],p);rhs=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in minor],p);solution=square.inv()*rhs
full=nmod_mat([[values[j].get(r,0)for j in selected]for r in rows],p);targets=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in rows],p);assert full*solution==targets,'FINITE_ACTUAL_ALL_ROW_MEMBERSHIP_REJECTS_THIS_FRAME'
allcols=selected+list(range(ns,ns+nt));allrows=sorted(set(r for j in allcols for r,_ in cols[j]));assert set(minor)<=set(allrows)
with open(out+'.bin','wb')as f:
 f.write(struct.pack('<IIII',0x41533447,rank,len(allrows),nt));f.write(struct.pack('<'+'I'*len(allcols),*(keys[j]for j in allcols)));f.write(struct.pack('<'+'Q'*rank,*minor))
 for j in allcols:
  f.write(struct.pack('<I',len(cols[j])))
  for r,poly in cols[j]:
   f.write(struct.pack('<QI',r,len(poly)))
   for a,s in poly:f.write(struct.pack('<II',a,len(s)));f.write(s)
report={'status':'UNTRUSTED_FINITE_GUIDED_ACTUAL_SOURCE_SUBSET_AND_WORD_MINOR_NOT_MEMBERSHIP_PROOF','input':src,'input_sha256':hashlib.sha256(Path(src).read_bytes()).hexdigest(),'source_count':ns,'selected_count':rank,'finite_prime':p,'serialized_k_original_tau':x,'selected_source_keys':[keys[j]for j in selected],'minor_word_rows':minor,'all_actual_word_rows_retained':allrows,'target_keys':keys[ns:],'output_sha256':hashlib.sha256(Path(out+'.bin').read_bytes()).hexdigest(),'seconds':time.monotonic()-st}
Path(out+'.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if not isinstance(v,list)},flush=True)
