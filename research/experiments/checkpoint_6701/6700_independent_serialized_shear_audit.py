"""Check actual serialized column identities, unchanged records and a real negative."""
from pathlib import Path
import hashlib,json,struct,sys,time
from flint import fmpq_mpoly_ctx
start=time.monotonic();original,transformed,selection,outprefix=sys.argv[1:];choices=json.load(open(selection))['candidates'];wanted={k for r in choices for k in[r['destination_key'],r['other_key']]};dest={r['destination_key']for r in choices}
def read(path):
 data=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B;at=16;records=[];keys=[];cols={}
 for j in range(ns+nt):
  begin=at;key,nr=struct.unpack_from('<II',data,at);at+=8;col={};take=key in wanted
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',data,at);at+=12;dd={}
   for _ in range(nn):
    e,nc=struct.unpack_from('<II',data,at);at+=8
    if take:dd[(e&255,e>>8)]=int(data[at:at+nc])
    at+=nc
   if take:col[row]=dd
  keys.append(key);records.append(hashlib.sha256(data[begin:at]).hexdigest())
  if take:cols[key]=col
 assert at==len(data);return ns,nt,keys,records,cols,hashlib.sha256(data).hexdigest()
ns,nt,keys,oldrecords,A,oldhash=read(original);ns2,nt2,keys2,newrecords,B,newhash=read(transformed);assert(ns,nt,keys)==(ns2,nt2,keys2)
assert all(a==b for key,a,b in zip(keys,oldrecords,newrecords)if key not in dest)
ctx=fmpq_mpoly_ctx.get(('k','tau'))
def badrow(row,target):
 a,b=row['destination_key'],row['other_key'];alpha,beta=int(row['alpha']),int(row['beta'])
 for w in sorted(set(A[a])|set(A[b])|set(target)):
  if ctx.from_dict(target.get(w,{}))!=alpha*ctx.from_dict(A[a].get(w,{}))+beta*ctx.from_dict(A[b].get(w,{})):return w
 return None
for r in choices:assert badrow(r,B[r['destination_key']])is None,('SERIALIZED_ACTUAL_COLUMN_IDENTITY_FAILED',r['destination_key'])
r=choices[0];mutant={w:dict(dd)for w,dd in B[r['destination_key']].items()};word=next(w for w in sorted(mutant)if w!=r['row']);mutant[word][(0,0)]=mutant[word].get((0,0),0)+1
assert badrow(r,mutant)==word
report={'status':'PASS_ACTUAL_SERIALIZED_ALL_COLUMN_IDENTITIES_UNCHANGED_SOURCE_AND_TARGET_RECORDS_AND_REAL_NONPIVOT_NEGATIVE','source_sha256':oldhash,'transformed_sha256':newhash,'constant_QQ_source_column_changes_checked':len(choices),'source_columns':ns,'targets':nt,'all_unmodified_source_record_hashes_equal':True,'all_target_record_hashes_equal':oldrecords[ns:]==newrecords[ns:],'new_column_negative':{'actual_source_key':r['destination_key'],'actual_nonpivot_word_row':word,'constant_coefficient_plus_one':True,'same_original_columns_and_shear_coefficients':True,'rejected_at_exact_mutated_row':True},'seconds':time.monotonic()-start,'scope':'Only supplied residual source-basis equivalence, no fresh original binding or global necessity.'}
Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['constant_QQ_source_column_changes_checked'],report['seconds'],flush=True)
