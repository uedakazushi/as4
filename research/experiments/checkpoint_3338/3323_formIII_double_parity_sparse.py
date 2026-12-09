from pathlib import Path
exec(compile(Path('work/3321_formIII_full_kernel_involution.py').read_text().split('report=')[0],'full_action','exec'))
Ep=E;ei=Ep.inv().applyfunc(s.cancel);compact_sign=[1]*len(pr)+[-1]*len(mr);frows=[];frame_sign=[];blocks=[]
for rg in [list(range(6)),list(range(6,12))]:
 for sg in [1,-1]:
  projector=(s.eye(12)+sg*M/ell)/2
  r=projector.extract(rg,range(12));chosen=list(r.subs(ell,2).T.rref()[1])
  for k in chosen:frows.append(r[k,:]);frame_sign.append(sg);blocks.append((rg[0],sg,rg[k]))
Q=s.Matrix.vstack(*frows);assert(Q*M-ell*s.diag(*frame_sign)*Q).applyfunc(s.cancel)==s.zeros(12)
print('FRAME_EIGEN',blocks,'detS',s.factor(Q[:6,:6].det()),'detA',s.factor(Q[6:,6:].det()),'compactdet',s.factor(Ep.det()),flush=True)
Bc=N*ei;cols=[]
for k in range(12):
 C=s.zeros(12)
 for co,(i,j)in zip(Bc[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 C=(Q*C*Q.T).applyfunc(s.cancel);cols.append(s.Matrix([C[i,j]for i,j in PAIRS]))
B=s.Matrix.hstack(*cols);den=s.factor(s.lcm([s.denom(c)for c in B]));B=(den*B).applyfunc(s.cancel)
print('SPARSE_KERNEL','nonzeros',sum(c!=0 for c in B),'den',den,'maxparamdegree',max(s.degree(c,ell)for c in B if c!=0),flush=True)
new=native_pfaffians(B,(ell,),());nc=new['context'];ng=nc.gens();pp=new['SS'];parity=[]
for ix,p in new['sources']:
 sg=1
 for i in ix:sg*=frame_sign[i]
 assert all((-1)**sum(m[i]for i,sign in enumerate(compact_sign)if sign==-1)==sg for m in p.to_dict());parity.append(sg)
assert all(sum(m[i]for i,sg in enumerate(compact_sign)if sg==-1)%2==0 for m in pp.to_dict())
import gzip
rec={'status':'EXACT_GLOBAL_DOUBLE_PARITY_DISCOVERY_NOT_NECESSITY','compact_E':[[str(c)for c in row]for row in Ep.tolist()],'compact_E_inverse':[[str(c)for c in row]for row in ei.tolist()],'frame_Q':[[str(c)for c in row]for row in Q.tolist()],'compact_det':str(s.factor(Ep.det())),'Q_S_det':str(s.factor(Q[:6,:6].det())),'Q_A_det':str(s.factor(Q[6:,6:].det())),'kernel_denominator':str(den),'compact_sign':compact_sign,'frame_sign':frame_sign,'pf_parity':parity,'kernel_polynomial':[[str(c)for c in row]for row in B.tolist()],'Pterms':len(pp.to_dict()),'pf_terms':sum(len(p.to_dict())for _,p in new['sources']),'seconds':time.monotonic()-start};Path('work/3323_formIII_double_parity_sparse.json').write_text(json.dumps(rec,indent=2)+'\n');Path('work/3323_formIII_double_parity_sparse.data.json.gz').write_bytes(gzip.compress(json.dumps({'P':str(pp),'pf':[str(p)for _,p in new['sources']]}).encode()));print('DOUBLEPARITY_NATIVE_COMPLETE',rec['Pterms'],rec['pf_terms'],time.monotonic()-start,flush=True)
