from pathlib import Path
import struct,json,time,math,gzip
from flint import fmpq,fmpq_mat
st=time.monotonic();data=Path('work/5858_double_surface_basis300.bin').read_bytes();pos=0
def ui():
 global pos
 v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v
assert ui()==0x41533447;n,nrows,nt=ui(),ui(),ui();keys=[ui()for i in range(n+nt)];minor=list(struct.unpack_from('<'+'Q'*n,data,pos));pos+=8*n;cols=[];rowkeys=set();cache={}
for j in range(n+nt):
 col={};count=ui()
 for i in range(count):
  row=struct.unpack_from('<Q',data,pos)[0];pos+=8;terms=ui();value=0
  for z in range(terms):
   packed=ui();length=ui();co=int(data[pos:pos+length]);pos+=length
   if packed not in cache:cache[packed]=10**(packed&255)*32**((packed>>8)&255)*9**((packed>>16)&255)
   value+=co*cache[packed]
  col[row]=value;rowkeys.add(row)
 cols.append(col)
assert pos==len(data)and len(rowkeys)==nrows==494;rowkeys=sorted(rowkeys);gcds=[math.gcd(*d.values())for d in cols];cols=[{k:v//g for k,v in d.items()}for d,g in zip(cols,gcds)];print('EXACT_QQ_SNAPSHOT_COEFFICIENTS_EVALUATED',time.monotonic()-st,flush=True);A=fmpq_mat([[c.get(r,0)for c in cols[:n]]for r in minor]);B=fmpq_mat([[c.get(r,0)for c in cols[n:]]for r in minor]);Y=A.solve(B);AA=fmpq_mat([[c.get(r,0)for c in cols[:n]]for r in rowkeys]);BB=fmpq_mat([[c.get(r,0)for c in cols[n:]]for r in rowkeys]);assert AA*Y==BB
out={'status':'PASS_EXACT_QQ_SNAPSHOT_DOUBLE_SURFACE_K2_TAU9_TWO_ORIGINAL_PL_TARGETS_ALL494_ROWS','k':2,'tau':9,'source_keys':keys[:n],'target_keys':keys[n:],'source_and_target_column_contents':list(map(str,gcds)),'normalized_Y':[[str(Y[i,j])for j in range(nt)]for i in range(n)],'all494_exact_QQ_rows_checked':True,'generic_two_variable_identity_proved':False,'seconds':time.monotonic()-st};p=Path('work/5868_double_surface_exact_QQ_snapshot.json.gz')
with gzip.GzipFile(str(p),'wb',mtime=0)as f:f.write(json.dumps(out,separators=(',',':')).encode())
print(out['status'],out['seconds'],'bytes',p.stat().st_size,flush=True)
