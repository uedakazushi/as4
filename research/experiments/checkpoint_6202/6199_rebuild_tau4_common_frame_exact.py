from pathlib import Path
import json,time,struct,hashlib
st=time.monotonic();ns={'__name__':'tau4_source_prefix'}
text=Path('work/6190_tau4_univariate_combined_matrix.py').read_text();exec(compile(text.split('prime=1000000007')[0],'fresh_tau4_all_source_prefix','exec'),ns)
C,rows=ns['C'],ns['rows'];proposal=json.load(open('work/6195_tau4_common_frame.json'));combinations=proposal['actual_source_combinations'];free=proposal['free_Pw_indices'];dep=proposal['dependent_Pw_indices'];minor=proposal['minor_rows'];assert len(combinations)==1078 and len(free)==len(set(free))==4 and dep==[j for j in range(12)if j not in free]and len(minor)==len(set(minor))==1082
newcols=[]
for combination in combinations:
 assert combination and len({v['original_source_index']for v in combination})==len(combination);col={}
 for v in combination:
  j,scalar=v['original_source_index'],v['integer_coefficient'];assert isinstance(j,int)and 0<=j<1665 and isinstance(scalar,int)and scalar
  for r,dd in C[j].items():
   target=col.setdefault(r,{})
   for e,c in dd.items():target[e]=target.get(e,0)+scalar*c
 col={r:{e:c for e,c in dd.items()if c}for r,dd in col.items()};newcols.append({r:dd for r,dd in col.items()if dd})
selected=newcols+[C[1665+j]for j in free]+[C[1665+j]for j in dep];keys=list(range(4000,5078))+[3000+j for j in free]+[3000+j for j in dep];out=Path('work/6199_tau4_rebuilt_common_frame.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,1082,len(rows),len(dep)));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
 for col in selected:
  f.write(struct.pack('<I',len(col)))
  for r,dd in sorted(col.items()):
   ts=sorted(dd.items());f.write(struct.pack('<QI',r,len(ts)))
   for e,c in ts:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
sha=hashlib.sha256(out.read_bytes()).hexdigest();assert sha==proposal['binary_sha256']
meta={'status':'FRESH_EXACT_CONSTANT_INTEGER_COMBINATIONS_OF_ORIGINAL_SOURCES_COMMON_TAU4_FRAME_INPUT_ONLY','actual_source_combinations':combinations,'free_Pw_indices':free,'dependent_Pw_indices':dep,'combined_basis_size':1082,'all_rows':len(rows),'minor_rows':minor,'binary_sha256':sha,'binary_bytes':out.stat().st_size,'seconds':time.monotonic()-st,'scope':'No finite rank state imported. Combos/minor are untrusted fixed input; all source polynomials freshly regenerated; requireall1360nativeintegeridentities.'}
Path('work/6199_tau4_rebuilt_common_frame.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta['status'],sha,'seconds',meta['seconds'],flush=True)
