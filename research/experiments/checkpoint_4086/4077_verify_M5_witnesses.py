from pathlib import Path
import json,struct,sys,time,gzip,hashlib
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();weight=int(sys.argv[1]);meta=json.load(open('work/4074_M5_plane_quad_witness_bases.json'));rec=next(r for r in meta['records']if r['weight']==weight);path=Path('work/4074_weight'+str(weight)+'_M5_witness.bin');f=path.open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,n,nrows,nt=[rd()for _ in range(4)];assert magic==0x41533557 and n==421 and nt==11;keys=[rd()for _ in range(n)];tids=[rd()for _ in range(nt)];rows=[struct.unpack('<Q',f.read(8))[0]for _ in range(n)];cols=[]
for j in range(n+nt):
 dd={}
 for k in range(rd()):
  row,nc=struct.unpack('<QI',f.read(12));dd[row]=fmpq_poly(list(struct.unpack('<'+'q'*nc,f.read(8*nc))))
 cols.append(dd)
assert not f.read();C=fmpq_mpoly_ctx.get(('t',))
def parse(ss):
 q=fmpq_mpoly(ss,C)
 if not q:return fmpq_poly([])
 dd=q.to_dict();return fmpq_poly([dd.get((j,),0)for j in range(int(q.degrees()[0])+1)])
functions=[]
for ss in Path('work/4075_weight'+str(weight)+'_M5_witness_coefficients.txt').read_text().splitlines():
 ss=ss.strip().rstrip(';')
 if ')/('in ss:
  aa,bb=ss.split(')/(',1);nn,dd=parse(aa[1:]),parse(bb[:-1])
 else:nn,dd=parse(ss),fmpq_poly([1])
 assert dd;functions.append((nn,dd))
assert len(functions)==n*nt;records=[]
for j,ti in enumerate(tids):
 cc=functions[n*j:n*(j+1)];D=fmpq_poly([1])
 for nn,dd in cc:D*=dd//D.gcd(dd)
 D/=D[D.degree()];cleared=[nn*(D//dd)for nn,dd in cc];acc={}
 for col,mul in zip(cols[:n],cleared):
  for row,poly in col.items():acc[row]=acc.get(row,fmpq_poly([]))+mul*poly
 for row,poly in cols[n+j].items():acc[row]=acc.get(row,fmpq_poly([]))-D*poly
 assert all(not poly for poly in acc.values()),'RECONSTRUCTED_M5_WITNESS_REJECTED'
 facs=[str(q)for q,e in D.factor()[1]];records.append({'target_index':ti,'common_denominator_coefficients':[str(c)for c in D.coeffs()],'cleared_source_numerator_coefficients':[[str(c)for c in q.coeffs()]for q in cleared],'all_rows_checked':len(acc),'denominator_degree':int(D.degree()),'denominator_factors':facs});print('PASS_QQ_T_M5_BINARY_ALL_ROWS',weight,ti,'degreeD',D.degree(),'factors',facs,'seconds',time.monotonic()-st,flush=True)
# Independently rebuild the original N, global block map, Q15 and Pf495 from permanent inputs.
namespace={};prefix=Path('work/4074_prepare_M5_plane_quad_witnesses.py').read_text().split('bases=[group')[0];exec(compile(prefix,'fresh_original_M5_witness_sources','exec'),namespace);fresh_group=namespace['group'];U=namespace['u'];Q=namespace['Q'];pf=namespace['pf'];P=namespace['P'];union=namespace['union'];mons3=namespace['itertools'].combinations_with_replacement(range(9),3);mons3=list(mons3);pfsets=list(namespace['itertools'].combinations(range(12),8))
for j,key in enumerate(keys):
 if key<2475:
  qi,mi=divmod(key,165);poly=Q[qi]
  for k in mons3[mi]:poly=poly*U[k]
 else:
  pi,k=divmod(key-2475,9);poly=pf(pfsets[pi])*U[k]
 dd,scale=fresh_group(poly);actual={r:fmpq_poly(cs)for r,cs in dd.items()};assert actual==cols[j] and scale==rec['source_scales'][j]
for j,ti in enumerate(tids):
 dd,scale=fresh_group(P*union[ti]);assert{r:fmpq_poly(cs)for r,cs in dd.items()}==cols[n+j]and scale==rec['target_scales'][j]
print('PASS_FRESH_ORIGINAL_N_Q_PF_ALL_SOURCE_AND_TARGET_COLUMNS',weight,time.monotonic()-st,flush=True)
literal={'status':'PASS_LITERAL_FRESH_ORIGINAL_QQ_T_M5_MEMBERSHIP','scope':'All33 modelquad necessities after3L, each witness scaled originalsource column LCM; this block covers11targets. No AS proof by itself.','weight':weight,'source_basis_keys':keys,'source_scales':rec['source_scales'],'target_scales':rec['target_scales'],'records':records,'basis_metadata_sha256':hashlib.sha256(Path('work/4074_M5_plane_quad_witness_bases.json').read_bytes()).hexdigest(),'seconds':time.monotonic()-st};Path('work/4077_weight'+str(weight)+'_M5_literal.json.gz').write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),mtime=0));Path('work/4077_weight'+str(weight)+'_M5_verified.json').write_text(json.dumps({'status':literal['status'],'weight':weight,'target_count':nt,'fresh_source_columns_checked':n,'seconds':literal['seconds'],'denominator_factor_sets':[r['denominator_factors']for r in records]},indent=2)+'\n')
