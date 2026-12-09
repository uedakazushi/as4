"""Actual original twelve-coordinate H source, with no construction L assumed.
All column normalizations are QQ/k units and powers of k+5; no x/y division.
This constructs sources, not a necessity proof or AS classification.
"""
from pathlib import Path
import hashlib,itertools,json,math,struct,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic()
base=Path('work/6622_fresh_original_nine_B_H/work')
sourcepath=base/'6428_fresh_two_parameter_original_source.json'
linepath=base/'6428_fresh_descended_original_L.json'
source=json.load(open(sourcepath));lines=json.load(open(linepath))
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'))
Z=ctx.gens()[:12];pc=fmpq_mpoly_ctx.get(('k','tau'))
x=fmpq_poly([0,1]);A=x+5;B=6*(x-1)
assert A.gcd(B).degree()==0 and source['no_construction_L_assumed']
powersA=[A**i for i in range(30)];powersB=[B**i for i in range(30)];powersX=[x**i for i in range(100)]
cache={};norms=[]
def restrict(p,key):
 terms=p.to_dict();mt=max((int(e[13])for e in terms),default=0)
 col={}
 for e,c in terms.items():
  assert sum(e[:12]) in [2,4]
  a,b=int(e[12]),int(e[13]);ck=(a,b,mt)
  if ck not in cache:cache[ck]=powersX[a]*powersB[b]*powersA[mt-b]
  word=sum(int(v)<<(4*j)for j,v in enumerate(e[:12]))
  col[word]=col.get(word,fmpq_poly([]))+c*cache[ck]
 col={w:p for w,p in col.items()if p}
 if not col:norms.append({'key':key,'zero_on_H_without_division':True});return {}
 den=math.lcm(*(int(c.denominator)for p in col.values()for c in p))
 content=math.gcd(*(abs(int(c*den))for p in col.values()for c in p))
 shift=min(i for p in col.values()for i,c in enumerate(p)if c)
 out={w:{i-shift:int(c*den)//content for i,c in enumerate(p)if c}for w,p in col.items()}
 assert all(0<=e<256 for dd in out.values()for e in dd)
 norms.append({'key':key,'QQscale':str(fmpq(den,content)),'k_power_divided':shift,'k_plus_five_power_multiplied':mt})
 return out
out=Path('work/6635_original_twelve_H_PL_source.bin');rowset=set();counts=[]
def emit(f,key,col,mon=0):
 f.write(struct.pack('<II',key,len(col)))
 for word,dd in sorted(col.items()):
  # Packed exponents add without a carry since total word degree <=4.
  word+=mon;rowset.add(word)
  f.write(struct.pack('<QI',word,len(dd)))
  for e,c in sorted(dd.items()):
   bs=str(c).encode();f.write(struct.pack('<II',e,len(bs)));f.write(bs)
 counts.append(len(col))
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,1665,3))
 mons=[(1<<(4*i))+(1<<(4*j))for i,j in itertools.combinations_with_replacement(range(12),2)]
 assert len(mons)==78
 for i,text in enumerate(source['quadrics']):
  col=restrict(fmpq_mpoly(text,ctx),'Q'+str(i))
  for j,mon in enumerate(mons):emit(f,78*i+j,col,mon)
 print('H_ORIGINAL_TWELVE_Q15_TIMES78',time.monotonic()-started,flush=True)
 for i,text in enumerate(source['original_all495_Pf8']):
  emit(f,1170+i,restrict(fmpq_mpoly(text,ctx),1170+i))
  if i%100==0:print('H_ORIGINAL_TWELVE_PF',i,time.monotonic()-started,flush=True)
 P=fmpq_mpoly(source['P'],ctx)
 for i,r in enumerate(lines['reports']):
  L=sum((fmpq_mpoly(c,pc).compose(*ctx.gens()[12:])*z for c,z in zip(r['descended_L_coefficients'],Z)),ctx.constant(0))
  assert L and len(r['descended_L_coefficients'])==12
  emit(f,8000+i,restrict(P*L,8000+i))
assert len(counts)==1668
report={'status':'EXACT_ORIGINAL_TWELVE_H_1665_SOURCE_THREE_PL_CONSTRUCTION_ONLY_NOT_NECESSITY','source_path':str(sourcepath),'source_sha256':hashlib.sha256(sourcepath.read_bytes()).hexdigest(),'original_L_path':str(linepath),'original_L_sha256':hashlib.sha256(linepath.read_bytes()).hexdigest(),'no_construction_L_assumed':True,'no_k_plus_two_or_two_k_plus_one_inverted':True,'H_numerator_denominator_coprime':True,'sources':1665,'targets':3,'all_word_rows':len(rowset),'Q_monomial_source_key_convention':'78*Qindex + combinations_with_replacement(range(12),2) index','original_Pf_key_convention':'1170 + original Pf index','all_column_unit_normalizers':norms,'target_keys':[8000,8001,8002],'nonzero_source_count':sum(bool(c)for c in counts[:1665]),'target_row_counts':counts[1665:],'output_bytes':out.stat().st_size,'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'seconds':time.monotonic()-started,'scope':'Source only. Needs exact known-unit prefix replay, all-word-row integer identities, actual closed coefficient denominator cover and negative controls before original L necessity.'}
Path('work/6635_original_twelve_H_PL_source.json').write_text(json.dumps(report,indent=2)+'\n')
print(report['status'],report['all_word_rows'],report['output_bytes'],report['seconds'],flush=True)
