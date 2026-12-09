from pathlib import Path
from fractions import Fraction
import struct,json,re,math,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();meta=json.load(open('work/6457_fixed_tau3_QQ_kernel_lifts.json'));sourcekeys=meta['actual_source_keys'];free=meta['free_Pw_keys_LEFT_NONVANISHING'];dependent=meta['dependent_Pw_keys'];rank=len(sourcekeys);n=rank+len(free);assert rank==154 and len(free)==6 and len(dependent)==3
raw=Path(meta['source_binary']).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and nt==9;at=16;C={}
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,at);at+=8;col={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',raw,at);at+=12;assert nn==1;ex,l=struct.unpack_from('<II',raw,at);at+=8;assert ex==0;col[row]=int(raw[at:at+l]);at+=l
 C[key]=col
assert at==len(raw);solutions=[]
for line in Path('work/6457_fixed_tau3_actual_small_frame_proposal.txt').read_text().splitlines():
 m=re.fullmatch(r'\((-?\d+)\)/\((\d+)\);',line);assert m;solutions.append(Fraction(int(m[1]),int(m[2])))
assert len(solutions)==3*n
scales={u['key']:Fraction(u['QQscalar'])for u in json.load(open('work/6456_fixed_k2_tau3_prescribed_prefix_report.json'))['target_unit_scales']}
norms={u['key']:int(u['positive_integer_divisor'])for u in json.load(open('work/6456_fixed_k2_tau3_source_report.json'))['all_nonzero_integer_normalizers']};assert len({norms[k]for k in range(2000,2009)})==1
ctx=fmpq_mpoly_ctx.get(('k','tau'));forms=json.load(open('work/6348_conditional_additional_L_input.json'))['forms'];newtargets=[];coefficients=[];reports=[]
for i,form in enumerate(forms):
 c=[Fraction(str(sum(v*2**int(e[0])*3**int(e[1])for e,v in fmpq_mpoly(s,ctx).to_dict().items())))for s in form['linear_coefficients']];weights={2000+j:c[j]/scales[2000+j]for j in range(9)}
 for q,key in enumerate(free):assert weights[key]+sum(weights[d]*solutions[h*n+rank+q]for h,d in enumerate(dependent))==0,'FREE_PW_COLUMNS_DO_NOT_CANCEL'
 target={}
 for key,w in weights.items():
  for row,v in C[key].items():target[row]=target.get(row,Fraction(0))+w*v
 target={r:v for r,v in target.items()if v};assert target
 clear=math.lcm(*(v.denominator for v in target.values()));ints={r:int(v*clear)for r,v in target.items()};content=math.gcd(*(abs(v)for v in ints.values()));scale=Fraction(clear,content);newtargets.append({r:v//content for r,v in ints.items()});coefficients.append([scale*sum(weights[d]*solutions[h*n+j]for h,d in enumerate(dependent))for j in range(rank)])
 reports.append({'target_key':6003+i,'original_additional_A_coefficients_at_k2_tau3':list(map(str,c)),'residual_Pw_combination_coefficients':{str(k):str(w)for k,w in weights.items()},'divided_common_input_P_integer_content':norms[2000],'new_target_QQscale':str(scale),'all_free_Pw_coefficients_cancel_exactly':True})
rows=sorted(set().union(*(set(C[k])for k in sourcekeys),*(set(c)for c in newtargets)));rr,rk=nmod_mat([[C[k].get(r,0)for r in rows]for k in sourcekeys],1000000007).rref();assert rk==rank;minor=[rows[next(j for j in range(len(rows))if rr[i,j])]for i in range(rank)];out='work/6459_fixed_tau3_direct_A_actual_frame';keys=sourcekeys+[6003,6004,6005];cols=[C[k]for k in sourcekeys]+newtargets
with open(out+'.bin','wb')as f:
 f.write(struct.pack('<IIII',0x41533447,rank,len(rows),3));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*rank,*minor))
 for col in cols:
  f.write(struct.pack('<I',len(col)))
  for row,c in sorted(col.items()):s=str(c).encode();f.write(struct.pack('<QI',row,1));f.write(struct.pack('<II',0,len(s)));f.write(s)
with open(out+'_proposal.txt','w')as f:
 for co in coefficients:
  for q in co:f.write('('+str(q.numerator)+')/('+str(q.denominator)+');\n')
r={'status':'EXACT_FIXED_KAPPA2_TAU3_THREE_PA_RESIDUAL_IDENTITIES_FROM_NINE_PW_WITH_ALL_FREE_COLUMNS_CANCELLED_PENDING_NATIVE_ALL_ROWS','source_count':rank,'all_word_rows':len(rows),'no_free_Pw_left_as_source':True,'actual_source_keys':sourcekeys,'minor_word_rows':minor,'reports':reports,'actual_frame_sha256':hashlib.sha256(Path(out+'.bin').read_bytes()).hexdigest(),'scope':'Each residual target is recorded nonzeroQQ times original P*Aj modulo actual source ideal; allsourcebinding/prefix and real negative still needed.','seconds':time.monotonic()-st};Path('work/6459_fixed_tau3_direct_A_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
