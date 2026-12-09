from pathlib import Path
import json,struct,hashlib,sys,time
st=time.monotonic();builder,metadata,prefix=sys.argv[1:4];nsource,ncoords=map(int,sys.argv[4:6]);ns={'__name__':'fresh_original_source_prefix'};text=Path(builder).read_text();exec(compile(text.split('prime=1000000007')[0],'fresh_original_source_prefix','exec'),ns);C,rows=ns['C'],ns['rows'];proposal=json.load(open(metadata));combinations=proposal['actual_source_combinations'];free=proposal['free_Pw_indices'];dep=proposal['dependent_Pw_indices'];minor=proposal['minor_rows'];n=len(combinations)+len(free)
assert len(C)==nsource+ncoords and free==sorted(set(free))and dep==[j for j in range(ncoords)if j not in free]and len(minor)==len(set(minor))==n and set(minor)<=set(rows)
newcols=[]
for combination in combinations:
 assert combination and len({v['original_source_index']for v in combination})==len(combination);col={}
 for v in combination:
  j,c=v['original_source_index'],v['integer_coefficient'];assert isinstance(j,int)and 0<=j<nsource and isinstance(c,int)and c
  for r,dd in C[j].items():
   target=col.setdefault(r,{})
   for e,a in dd.items():target[e]=target.get(e,0)+c*a
 col={r:{e:c for e,c in dd.items()if c}for r,dd in col.items()};newcols.append({r:dd for r,dd in col.items()if dd})
selected=newcols+[C[nsource+j]for j in free]+[C[nsource+j]for j in dep];keys=list(range(4000,4000+len(combinations)))+[3000+j for j in free]+[3000+j for j in dep];out=Path(prefix+'.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,n,len(rows),len(dep)));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*n,*minor))
 for col in selected:
  f.write(struct.pack('<I',len(col)))
  for row,dd in sorted(col.items()):
   ts=sorted(dd.items());f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
sha=hashlib.sha256(out.read_bytes()).hexdigest();assert sha==proposal['binary_sha256'],'FRESH_SOURCE_COMBINATION_BINARY_BINDING_FAILED'
meta={'status':'PASS_FRESH_EXACT_CONSTANT_INTEGER_ORIGINAL_SOURCE_COMBINATION_FRAME_REBUILT_ONLY_NOT_MEMBERSHIP','binary_sha256':sha,'source_count':nsource,'variable_count':ncoords,'combined_basis_size':n,'all_rows':len(rows),'free_Pw_indices':free,'dependent_Pw_indices':dep,'actual_source_combinations':combinations,'minor_rows':minor,'seconds':time.monotonic()-st};Path(prefix+'.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta['status'],sha,'seconds',meta['seconds'],flush=True)
