from pathlib import Path
import struct,json,sys,time
st=time.monotonic();data=Path('work/5954_eight_Q_all540_two_PL.bin').read_bytes();pos=0

def ui():
 global pos
 x=struct.unpack_from('<I',data,pos)[0];pos+=4;return x

def uq():
 global pos
 x=struct.unpack_from('<Q',data,pos)[0];pos+=8;return x
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();assert(ns,nt)==(540,2);cols=[]
for j in range(ns+nt):
 ui();col={}
 for i in range(ui()):
  row=uq()
  for k in range(ui()):
   ex=ui();n=ui();c=int(data[pos:pos+n]);pos+=n;col[row,ex&255,(ex>>8)&255]=c
 cols.append(col)
assert pos==len(data);dk,dt,ek,et,q=map(int,sys.argv[1:]);ym=[(a,b)for b in range(dt+1)for a in range(dk+1)];em=[(a,b)for b in range(et+1)for a in range(ek+1)];nsrc=ns*len(ym);rows={}
for j,col in enumerate(cols[:ns]):
 for h,(a,b)in enumerate(ym):
  for(r,x,y),co in col.items():rows.setdefault((r,x+a,y+b),{})[j*len(ym)+h]=co
for h,(a,b)in enumerate(em):
 for(r,x,y),co in cols[ns+q].items():rows.setdefault((r,x+a,y+b),{})[nsrc+h]=-co
out=Path('work/5962_eight_ansatz_'+'_'.join(sys.argv[1:])+'.bin');prime=1000000007;order=sorted(rows.items(),key=lambda item:(len(item[1]),-item[0][2],-item[0][1],item[0][0]))
with out.open('wb')as f:
 f.write(struct.pack('<IIIII',0x4153414E,nsrc+len(em),nsrc,len(rows),prime))
 for key,row in order:
  f.write(struct.pack('<I',len(row)))
  for col,co in sorted(row.items()):f.write(struct.pack('<II',col,co%prime))
report={'status':'BOUNDED_MODULAR_EIGHT_Q_ANSATZ_INPUT_ONLY','source_matrix':'work/5954_eight_Q_all540_two_PL.bin','source_count':540,'source_coefficient_monomials':ym,'target_multiplier_monomials':em,'target':q,'unknowns':nsrc+len(em),'constraints':len(rows),'nonzero_entries':sum(map(len,rows.values())),'bytes':out.stat().st_size,'seconds':time.monotonic()-st};out.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
