"""Exact QQ preconditioning; changed columns checked independently with FLINT.
All other source and target records are retained byte for byte.
"""
from pathlib import Path
import hashlib,json,math,struct,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();path=Path(sys.argv[1]);selection=Path(sys.argv[2]);prefix=sys.argv[3];choice=json.load(open(selection))['candidates'];assert choice
destkeys={r['destination_key']for r in choice};allkeys=[k for r in choice for k in[r['destination_key'],r['other_key']]];assert len(allkeys)==len(set(allkeys))
data=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B;at=16;records=[];columns={};keys=[]
for j in range(ns+nt):
 begin=at;key,nr=struct.unpack_from('<II',data,at);at+=8;take=key in allkeys;col={}
 if take:assert j<ns
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,at);at+=12;dd={}
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',data,at);at+=8
   if take:dd[e]=int(data[at:at+nc])
   at+=nc
  if take:col[row]=dd
 records.append(data[begin:at]);keys.append(key)
 if take:columns[key]=col
assert at==len(data)and set(columns)==set(allkeys)
ctx=fmpq_mpoly_ctx.get(('k','tau'));k,tau=ctx.gens();factors=[k,tau,tau-2,tau-4,k*k-k*tau+2*k+1,k-1,k+1,(k+5)*tau-6*k+6,(5*k+1)*tau+6*k-6]
def poly(dd):return ctx.from_dict({(e&255,e>>8):c for e,c in dd.items()})
def independent_bad_row(new,A,B,alpha,beta):
 for row in sorted(set(new)|set(A)|set(B)):
  if poly(new.get(row,{}))!=alpha*poly(A.get(row,{}))+beta*poly(B.get(row,{})):return row
 return None
changed={};proofs=[];det=1
for r in choice:
 a,b=r['destination_key'],r['other_key'];alpha,beta=int(r['alpha']),int(r['beta']);assert alpha and beta;det*=alpha;A,B=columns[a],columns[b];new={}
 for row in set(A)|set(B):
  dd={e:alpha*c for e,c in A.get(row,{}).items()}
  for e,c in B.get(row,{}).items():dd[e]=dd.get(e,0)+beta*c
  dd={e:c for e,c in dd.items()if c}
  if dd:new[row]=dd
 assert independent_bad_row(new,A,B,alpha,beta)is None,('ALL_ROW_EXACT_COLUMN_SHEAR_REJECT',a,b)
 pivot=poly(new[r['row']]);assert pivot==fmpq_mpoly(r['unit_new_entry'],ctx)and pivot
 rem=pivot
 for factor in factors:
  while not rem.is_constant():
   g=rem.gcd(factor)
   if g.is_constant():break
   rem//=g
 assert rem and rem.is_constant(),('NEW_ENTRY_NOT_EXPLICIT_KNOWN_UNIT',a,b)
 changed[a]=new;proofs.append({'destination_key':a,'other_key':b,'alpha':alpha,'beta':beta,'all_word_rows_verified_with_independent_FLINT_polynomials':len(set(A)|set(B)),'new_unit_pivot_row':r['row'],'new_unit_pivot':str(pivot),'QQ_constant_after_known_factor_stripping':str(rem)})
assert det
def serialize(key,col):
 out=bytearray(struct.pack('<II',key,len(col)))
 for row,dd in sorted(col.items()):
  out.extend(struct.pack('<QI',row,len(dd)))
  for e,c in sorted(dd.items(),reverse=True):
   assert e>>16==0;bs=str(c).encode();out.extend(struct.pack('<II',e,len(bs)));out.extend(bs)
 return out
out=Path(prefix+'_source.bin')
with out.open('wb')as f:
 f.write(data[:16])
 for key,record in zip(keys,records):f.write(serialize(key,changed[key])if key in changed else record)
# A real existing nonpivot row of one changed source column is corrupted.
first=choice[0];a,b=first['destination_key'],first['other_key'];negative={w:dict(dd)for w,dd in changed[a].items()};badrow=next(w for w in sorted(negative)if w!=first['row']);negative[badrow][0]=negative[badrow].get(0,0)+1
if not negative[badrow][0]:del negative[badrow][0]
detected=independent_bad_row(negative,columns[a],columns[b],int(first['alpha']),int(first['beta']));assert detected==badrow
r={'status':'PASS_ALL_WORD_ROW_EXACT_QQ_COLUMN_SHEARS_WITH_INDEPENDENT_FLINT_CHECK_AND_ACTUAL_NONPIVOT_ROW_NEGATIVE','source_path':str(path),'source_sha256':hashlib.sha256(data).hexdigest(),'selection_sha256':hashlib.sha256(selection.read_bytes()).hexdigest(),'sources':ns,'targets':nt,'changed_source_columns':len(changed),'all_other_source_records_byte_unchanged':True,'all_target_records_byte_unchanged':True,'source_change_determinant_nonzero_QQ_constant':str(det),'source_span_preserved_at_every_coefficient_point':True,'known_unit_pivot_checks':proofs,'actual_negative':{'source_key':a,'nonpivot_word_row':badrow,'new_entry_constant_coefficient_plus_one':True,'same_original_A_B_and_QQ_scalars':True,'all_row_identity_checker_rejected_at_exact_changed_row':True},'output_path':str(out),'output_bytes':out.stat().st_size,'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'seconds':time.monotonic()-started,'scope':'Exact change of the supplied residual source basis only. Fresh original residual binding and target vanishing/global original L necessity are not proved.'}
Path(prefix+'_report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],len(changed),'columns',sum(p['all_word_rows_verified_with_independent_FLINT_polynomials']for p in proofs),'rows',out.stat().st_size,r['seconds'],flush=True)
