from pathlib import Path
import json,struct,hashlib,time
from flint import fmpz_poly
st=time.monotonic();info=json.load(open('work/6327_k2_reconstruction_report.json'));power=info['cover_exponent'];assert power>=0
raw=Path('work/6326_k2_primitive_univariate_source.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;keys=[];cols=[];rows=set();tau=fmpz_poly([0,1]);cover=6*tau*(tau-2)*(tau-4)*(9-2*tau)
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8;keys.append(key);col={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;assert ex&255==0 and ex>>16==0;dd[ex>>8]=co
  p=fmpz_poly([dd.get(e,0)for e in range(max(dd,default=-1)+1)])
  if j>=ns:p*=cover**power
  if p:col[row]=p;rows.add(row)
 cols.append(col)
assert pos==len(raw)
def write(path,columns):
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344C,ns,len(rows),nt));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<I',0))
  for col in columns:
   f.write(struct.pack('<I',len(col)))
   for word,p in sorted(col.items()):
    terms=[(e,int(c))for e,c in enumerate(p)if c];f.write(struct.pack('<QI',word,len(terms)))
    for e,c in terms:
     assert e<256;value=str(c).encode();f.write(struct.pack('<II',e<<8,len(value)));f.write(value)
good=Path('work/6329_k2_integer_identity_source.bin');write(good,cols)
badcols=list(cols);badcols[ns]=dict(cols[ns]);badword=min(badcols[ns]);badcols[ns][badword]=badcols[ns][badword]+1;bad=Path('work/6329_k2_integer_identity_source_mutated.bin');write(bad,badcols)
report={'status':'INTEGER_IDENTITY_INPUT_AND_ACTUAL_TARGET_MUTATION_PREPARED_NOT_VERIFIED','sources':ns,'targets':nt,'rows':len(rows),'minor_rows':0,'cover_exponent':power,'primitive_parent_sha256':hashlib.sha256(raw).hexdigest(),'good_binary_sha256':hashlib.sha256(good.read_bytes()).hexdigest(),'negative_binary_sha256':hashlib.sha256(bad.read_bytes()).hexdigest(),'mutated_target_key':keys[ns],'mutated_word_row':badword,'mutation':'add integer 1 to the constant tau coefficient of one actual target row, no source/proposal change','seconds':time.monotonic()-st};Path('work/6329_k2_integer_identity_input.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
