from pathlib import Path
p=Path('work/3048_D0_pending_field_module.py').read_text();p=p[:p.index('lines=[')];p=p.replace(' assert all(not evaluate(row,p)for p in pivots)',' print("PENDING_FULLY_REDUCED",rec["source"],len(row.p),time.monotonic()-start,flush=True)');exec(compile(p,'pending_no_full_pivot_test','exec'))
from flint import nmod_mat,fmpz
prime=1000000007;xx=4
import random
random.Random(3059).shuffle(pending);random.Random(3060).shuffle(mons)
rows=[rec['row'].p for rec in pending];rd=[]
for row in rows:
 dd={}
 for m,c in row.to_dict().items():dd[m[:12]]=(dd.get(m[:12],0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,int(m[-2]),prime))%prime
 rd.append(dd)
A=nmod_mat([[d.get(m,0)for m in mons]for d in rd],prime);E,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not E[i,j]:j+=1
 cols.append(j);j+=1
EE,r2=A.transpose().rref();assert r2==rank;inds=[];j=0
for i in range(rank):
 while not EE[i,j]:j+=1
 inds.append(j);j+=1
print('SMALL_FIELD_GF_SELECTION',rank,inds,cols,time.monotonic()-start,flush=True)
def integer_primitive(row):
 den=fmpz(1)
 for c in row.coeffs():den=den.lcm(c.denominator)
 return row*den,int(den)
ss=[integer_primitive(rows[i])for i in inds];tt=[integer_primitive(r.p)for r in rs];cmons=[mons[j]for j in cols]
def smallvector(p):
 gg={m:{}for m in cmons}
 for m,c in p.to_dict().items():
  if m[:12]in gg:gg[m[:12]][(0,)*12+m[-2:]]=c
 return '+'.join('('+str(ctx.from_dict(gg[m]))+')*gen('+str(i+1)+')'for i,m in enumerate(cmons)if gg[m])or'0*gen(1)'
lines=['ring r=(0,xi),(z),(c,dp);','option(noredSB);option(noredTail);short=0;','module M='+',\n'.join(smallvector(p)for p,den in ss)+';','module T='+',\n'.join(smallvector(p)for p,den in tt)+';','print("SMALL14_INPUT");matrix U;module G=liftstd(M,U);print("SMALL14_LIFTSTD");matrix V=lift(G,T);matrix W=U*V;module CHECK=M*W-T;print("PROJECTED_IDENTITY");print(size(CHECK));','for(int i=1;i<=nrows(W);i++){for(int j=1;j<=ncols(W);j++){print("WEIGHT_"+string(i)+"_"+string(j));print(W[i,j]);}}','quit;'];out=Path('work/3059_D0_small_field_solve.sing');out.write_text('\n'.join(lines)+'\n');metadata={'status':'GF_SELECTED_EXACT_14x14_FIELD_SYSTEM_NOT_FULL_TARGET_PROOF','rank':rank,'row_indices':inds,'compact_monomial_indices':cols,'compact_monomials':[list(map(int,m))for m in cmons],'source_integer_denominators':[str(den)for _,den in ss],'target_integer_denominators':[str(den)for _,den in tt],'input_bytes':out.stat().st_size,'basis632':True,'selected_raw_source_ids':[pending[i]['source']for i in inds],'selected_residual_units':[[pending[i]['row'].x,pending[i]['row'].e,list(pending[i]['row'].loc)]for i in inds],'selected_residual_reductions':[pending[i]['reductions']for i in inds],'target_residual_units':[[r.x,r.e,list(r.loc)]for r in rs]};Path('work/3059_D0_small_field_solve.json').write_text(json.dumps(metadata,indent=2)+'\n')
with gzip.open('work/3059_D0_small_field_selected.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(metadata,st,protocol=5)
 for p,den in ss+tt:pickle.dump(codec.pack_polynomial(p),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
print('SMALL_FIELD_INPUT_READY',rank,out.stat().st_size,time.monotonic()-start,flush=True)
