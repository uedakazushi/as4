"""Literal equality of all serialized coefficients; hashes are metadata only."""
from pathlib import Path
import gzip,struct,json,time,hashlib
st=time.monotonic()
def compare_or_load(path,expected=None):
 raw=gzip.decompress(Path(path).read_bytes());magic,unused,ns,nt=struct.unpack_from('<IIII',raw);assert (magic,unused,ns,nt)==(0x41533458,0,110,0);pos=16;terms=0;columns={};seen=set()
 for j in range(ns):
  key,n=struct.unpack_from('<II',raw,pos);pos+=8;assert key not in seen;seen.add(key);rows={};seen_rows=set()
  if expected is not None:assert key in expected and len(expected[key])==n
  for i in range(n):
   start=pos;row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;assert row not in seen_rows;seen_rows.add(row)
   for k in range(nn):
    length=struct.unpack_from('<I',raw,pos+12)[0];pos+=16+length;assert pos<=len(raw);terms+=1
   literal=raw[start:pos]
   if expected is None:rows[row]=literal
   else:assert expected[key].pop(row)==literal,('EXACT_INTEGER_COEFFICIENT_MISMATCH',key,row)
  if expected is None:columns[key]=rows
  else:assert not expected.pop(key)
 assert pos==len(raw) and terms==4256248
 if expected is not None:assert not expected
 return columns,{'columns':ns,'integer_terms':terms,'raw_bytes':len(raw),'gzip_sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest()}
a='work/4827_tzero_duplicate_aware_rank_stage9_state.bin.gz';b='work/4831_exact_prefix67_replayed_state.bin.gz';columns,ra=compare_or_load(a);unused,rb=compare_or_load(b,columns);assert (ra['columns'],ra['integer_terms'],ra['raw_bytes'])==(rb['columns'],rb['integer_terms'],rb['raw_bytes'])
record={'status':'PASS_LITERAL_ALL4256248_INTEGER_COEFFICIENT_BOUNDARY_EQUALITY_NO_HASH_INFERENCE','all_integer_coefficients_equal':True,'method':'Exact bytes of every canonical polynomial exponent/coefficient row compared, disregarding column/row iteration order; gzip CRC and full file boundaries checked. No hash equality used to infer coefficient equality.','search_state':a,'independent_prefix_output_used_directly_as_suffix_input':b,'search_record':ra,'prefix_record':rb,'canonical_matrix':json.load(open('work/4842_prefix67_independent_replay_equivalence.json'))['canonical_matrix'],'seconds':time.monotonic()-st};Path('work/4853_prefix67_literal_coefficient_boundary_verified.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],record['seconds'],flush=True)
