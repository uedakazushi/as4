from pathlib import Path
import struct,json,time,sys,gzip
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();weight=int(sys.argv[1]);B=json.loads(Path('work/4003_t_axis_witness_bases.json').read_text());rec=next(r for r in B['records']if r['weight']==weight);f=Path('work/3968_t_axis_M4_ZZ.bin').open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,_,ns,nt=[rd()for _ in range(4)];assert magic==0x4153345A;cols={}
for j in range(ns+nt):
 key,n=rd(),rd();dd={}
 for k in range(n):
  row,nn=struct.unpack('<QI',f.read(12));dd[row]=fmpq_poly(list(struct.unpack('<'+'q'*nn,f.read(8*nn))))
 cols[key]=dd
C=fmpq_mpoly_ctx.get(('t',))
def parse(s):
 p=fmpq_mpoly(s,C)
 if not p:return fmpq_poly([])
 d=p.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max(e[0]for e in d)+1)])
cc=[]
for s in Path('work/4004_weight'+str(weight)+'_witness_coefficients.txt').read_text().splitlines():
 s=s.strip().rstrip(';')
 if ')/('in s:
  a,b=s.split(')/(',1);n=parse(a[1:]);d=parse(b[:-1])
 else:n=parse(s);d=fmpq_poly([1])
 assert d;cc.append((n,d))
assert len(cc)==len(rec['source_basis_keys']);D=fmpq_poly([1])
for n,d in cc:D=D*(d//D.gcd(d))
D=D/D[D.degree()];print('WITNESS_COMMON_DENOMINATOR',weight,D.degree(),'seconds',time.monotonic()-st,flush=True);acc={}
for key,(n,d)in zip(rec['source_basis_keys'],cc):
 q,r=divmod(D,d);assert not r;mul=n*q
 for row,poly in cols[key].items():acc[row]=acc.get(row,fmpq_poly([]))+mul*poly
for row,poly in cols[ns+rec['target_L_index']].items():acc[row]=acc.get(row,fmpq_poly([]))-D*poly
assert all(not p for p in acc.values()),'QQ_T_LITERAL_WITNESS_REJECTED';rep={'status':'PASS_ALL_EXACT_QQ_T_ORIGINAL_SCALED_SOURCE_WITNESS_COEFFICIENTS','weight':weight,'target_L_index':rec['target_L_index'],'number_of_literal_source_coefficients':len(cc),'common_denominator_degree':D.degree(),'all_V_monomial_rows_checked':len(acc),'seconds':time.monotonic()-st};Path('work/4005_weight'+str(weight)+'_witness_verified.json').write_text(json.dumps(rep,indent=2)+'\n');Path('work/4005_weight'+str(weight)+'_witness_literal.json.gz').write_bytes(gzip.compress(json.dumps({'source_basis_keys':rec['source_basis_keys'],'target_L_index':rec['target_L_index'],'common_denominator_coefficients':[str(D[i])for i in range(D.degree()+1)],'cleared_source_numerator_coefficients':[[str((n*(D//d))[i])for i in range((n*(D//d)).degree()+1)]for n,d in cc],'scope':'Weights for the integer-LCM-scaled original sources; exact QQ source reconstruction with individual LCM factors still required independently.'},separators=(',',':')).encode(),mtime=0));print(rep,flush=True)
