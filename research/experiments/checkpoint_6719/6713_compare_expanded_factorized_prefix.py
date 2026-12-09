"""All-column characteristic-zero comparison of two different algorithms."""
from pathlib import Path
from fractions import Fraction
import hashlib,json,struct,time
started=time.monotonic();oldprefix='work/6699_global_L_after_constant_shears_unit_prefix';newprefix='work/6712_factorized_prescribed_nine'
def read_canonical_column_hashes(path):
 data=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B;at=16;hashes=[];signs=[];keys=[];rows=[];canonical_records=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',data,at);at+=8;h=hashlib.sha256();record=bytearray()
  def feed(bs):h.update(bs);record.extend(bs)
  feed(struct.pack('<II',key,nr));sign=None;previous=-1;terms=0
  for _ in range(nr):
   word,nn=struct.unpack_from('<QI',data,at);at+=12;assert word>previous;previous=word;feed(struct.pack('<QI',word,nn));terms+=nn
   for _ in range(nn):
    e,nc=struct.unpack_from('<II',data,at);at+=8;c=int(data[at:at+nc]);at+=nc;assert c
    if sign is None:sign=1 if c>0 else-1
    bs=str(sign*c).encode();feed(struct.pack('<II',e,len(bs)));feed(bs)
  canonical_records.append(bytes(record));hashes.append(h.hexdigest());signs.append(sign or 1);keys.append(key);rows.append(nr)
 assert at==len(data);return {'sources':ns,'targets':nt,'keys':keys,'canonical_records':canonical_records,'column_hashes':hashes,'column_signs':signs,'column_rows':rows,'input_sha256':hashlib.sha256(data).hexdigest()}
old=read_canonical_column_hashes(oldprefix+'_residual.bin');new=read_canonical_column_hashes(newprefix+'_residual.bin')
assert(old['sources'],old['targets'],old['keys'],old['column_rows'])==(new['sources'],new['targets'],new['keys'],new['column_rows'])
assert old['canonical_records']==new['canonical_records'],'EXACT_CANONICAL_BYTE_ARRAY_MISMATCH'
bad=[k for k,a,b in zip(old['keys'],old['column_hashes'],new['column_hashes'])if a!=b];assert not bad,('EXACT_ALL_COEFFICIENT_COLUMN_MISMATCHES',bad[:20])
assert all(s==1 for s in new['column_signs'])
om=json.load(open(oldprefix+'_report.json'));nm=json.load(open(newprefix+'_report.json'));assert om['unit_factors']==nm['unit_factors']and om['unit_pivots']==nm['unit_pivots']==9
for i,(a,b)in enumerate(zip(om['target_unit_scales'],nm['target_unit_scales'])):
 sign=old['column_signs'][old['sources']+i];assert a['key']==b['key']and a['factor_powers']==b['factor_powers']and Fraction(a['QQscalar'])*sign==Fraction(b['QQscalar']),('TARGET_EXACT_UNIT_MULTIPLIER_MISMATCH',a['key'])
# Corrupt an ACTUAL existing nonpivot target-row coefficient while all source
# columns and all other target coefficients stay fixed, then reject the result.
raw=Path(newprefix+'_residual.bin').read_bytes();_,ns,nt=struct.unpack_from('<III',raw,4);at=16;source_end=None;changed=None;newrecords=[]
for j in range(ns+nt):
 if j==ns:source_end=at
 key,nr=struct.unpack_from('<II',raw,at);at+=8
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',raw,at);at+=12
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',raw,at);at+=8;begin=at;c=int(raw[at:at+nc]);at+=nc
   if changed is None and j==ns:
    # Keep the leading sign fixed, so sign normalization cannot hide corruption.
    replacement=str(c+(1 if c>0 else-1)).encode();changed=(begin-4,at,struct.pack('<I',len(replacement))+replacement,key,word,e)
assert at==len(raw)and changed is not None;begin,end,replacement,key,word,e=changed;negative=raw[:begin]+replacement+raw[end:];assert negative[:source_end]==raw[:source_end]
out=Path('work/6713_actual_target_row_negative.bin');out.write_bytes(negative);neg=read_canonical_column_hashes(out);assert neg['canonical_records'][:ns]==new['canonical_records'][:ns]and neg['canonical_records'][ns]!=old['canonical_records'][ns]
r={'status':'PASS_CHAR0_ALL_COLUMNS_ALL_COEFFICIENTS_EXPANDED_AND_FACTORIZED_NINE_PIVOT_GAUSSIAN_REPLAYS_IDENTICAL_UP_TO_CANONICAL_COLUMN_SIGNS','old_raw_sha256':old['input_sha256'],'new_raw_sha256':new['input_sha256'],'all_source_and_target_columns_compared':len(old['keys']),'sources':old['sources'],'targets':old['targets'],'all_canonical_column_bytes_compared_directly_not_only_hashes':True,'all_three_target_unit_multipliers_exact':True,'unit_pivots':9,'actual_target_coefficient_negative':{'key':key,'word_row':word,'packed_parameter_exponent':e,'all_source_bytes_unchanged':True,'all_other_target_terms_unchanged':True,'same_canonical_checker_rejects_changed_target_column':True},'old_runtime_seconds':om['seconds'],'new_runtime_seconds':nm['seconds'],'new_load_seconds':nm['load_seconds'],'new_arithmetic_seconds':nm['arithmetic_seconds'],'compact_bytes':Path(newprefix+'_factorized.bin').stat().st_size,'expanded_bytes':Path(newprefix+'_residual.bin').stat().st_size,'seconds':time.monotonic()-started,'scope':'Two exact source/target elimination implementations agree on all coefficients. No target vanishing or global necessity claimed.'}
Path('work/6713_factorized_expanded_exact_comparison.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['all_source_and_target_columns_compared'],r['seconds'],flush=True)
