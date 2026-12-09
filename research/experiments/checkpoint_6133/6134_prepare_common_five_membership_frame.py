from pathlib import Path
import json,struct,time,hashlib,math
from flint import fmpz_poly,nmod_mat
start=time.monotonic();source=Path('work/6108_prepare_global_five_closed_membership.py').read_text();ns={'__name__':'common_five_frame_builder'};exec(compile(source.split('prime=1009;k=')[0],'6108_exact_univariate_input_prefix','exec'),ns)
C,rows,keys,M=ns['combined'],ns['rows'],ns['keys'],ns['M'];original=json.load(open('work/6108_global_five_basis456.json'));old=original['source_indices'];controls=[(1013,580),(1019,511)];vectors=[];nulls=[]
for prime,at in controls:
 V=[[int(col.get(r,fmpz_poly([]))(at))%prime for r in rows]for col in C];vectors.append(V)
 A=nmod_mat([[V[j][i]for j in old]for i in range(495)],prime);R,rank=A.rref();assert rank==455
 piv=[next(j for j in range(456)if R[i,j])for i in range(rank)];free=next(j for j in range(456)if j not in piv);v=[0]*456;v[free]=1
 for i,j in enumerate(piv):v[j]=(-int(R[i,free]))%prime
 nulls.append(v)
intersection=[j for j in range(456)if nulls[0][j]and nulls[1][j]];assert intersection,'NEED_TWO_COLUMN_EXCHANGE_NOT_ONE'
omit=intersection[-1];base=[j for i,j in enumerate(old)if i!=omit];candidates=[j for j in range(708)if j not in old];outside=[]
for (prime,at),V in zip(controls,vectors):
 R,rank=nmod_mat([V[j]for j in base],prime).rref();assert rank==455
 piv=[next(j for j in range(495)if R[i,j])for i in range(rank)];free=[j for j in range(495)if j not in piv]
 WP=nmod_mat([[V[j][p]for p in piv]for j in candidates],prime);RF=nmod_mat([[R[i,f]for f in free]for i in range(455)],prime);WF=nmod_mat([[V[j][f]for f in free]for j in candidates],prime);res=WF-WP*RF
 outside.append({candidates[i]for i in range(len(candidates))if any(res[i,j]for j in range(len(free)))})
possible=outside[0]&outside[1];assert possible,'NEED_TWO_NEW_COLUMNS_NOT_ONE'
add=min(possible,key=lambda j:(max(p.degree()for p in C[j].values()),sum(p.length()for p in C[j].values()),len(C[j]),j));chosen=base+[add]
R,rank=nmod_mat([vectors[0][j]for j in chosen],controls[0][0]).rref();assert rank==456;mi=[next(j for j in range(495)if R[i,j])for i in range(456)];minor=[rows[i]for i in mi]
for (prime,at),V in zip(controls,vectors):assert nmod_mat([[V[j][i]for i in mi]for j in chosen],prime).rank()==456,'NEED_ROW_BASIS_EXCHANGE'
out=Path('work/6134_common_five_basis456.bin');outkeys=[keys[j]for j in chosen]+list(range(3000,3005))
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,456,495,5));f.write(struct.pack('<'+'I'*461,*outkeys));f.write(struct.pack('<'+'Q'*456,*minor))
 for j in chosen+list(range(708,713)):
  col=C[j];f.write(struct.pack('<I',len(col)))
  for r,p in sorted(col.items()):
   dd=[(e,int(c))for e,c in enumerate(p.coeffs())if c];assert max(e for e,c in dd)<256;f.write(struct.pack('<QI',r,len(dd)))
   for e,c in dd:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
report={'status':'EXACT_ONE_COLUMN_EXCHANGE_COMMON_FIVE_FRAME_AT_BOTH_SHARED_FACTOR_ROOTS_NOT_MEMBERSHIP_PROOF','source_count':456,'all_rows':495,'target_count':5,'common_k_clearer':M,'source_indices':chosen,'source_keys':[keys[j]for j in chosen],'minor_rows':minor,'column_keys':outkeys,'controls':controls,'omitted_source_index':old[omit],'added_source_index':add,'omitted_source_key':keys[old[omit]],'added_source_key':keys[add],'selected_square_rank_at_both_controls':456,'selected_normalizers':[ns['normalizers'][j]for j in chosen+list(range(708,713))],'output_bytes':out.stat().st_size,'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'seconds':time.monotonic()-start,'scope':'ONE source replacement repairs both F10 andF18 finiteprime degeneracies. Only selection/input exact substitution; need all2280QQ(k)proposals and nativeall495x5 integer identities, then gcdcover. No extra Pf or source assumptions introduced.'}
Path('work/6134_common_five_basis456.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'omit',report['omitted_source_key'],'add',report['added_source_key'],'bytes',report['output_bytes'],'seconds',report['seconds'],flush=True)
