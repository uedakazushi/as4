from pathlib import Path
exec(compile(Path('work/3321_formIII_full_kernel_involution.py').read_text().split('report=')[0],'full_action','exec'))
J8=[1,2,3,4,5,7,8,9];HR=H.extract(J8,range(12)); chosen=[];signs=[];orig=[]
for sign in [1,-1]:
 R=(HR*(s.eye(12)+sign*T)/2).applyfunc(s.cancel)
 for k in R.subs(ell,2).T.rref()[1]:chosen.append(R[k,:]);signs.append(sign);orig.append(('plane',J8[k],sign))
assert len(chosen)==8
E8=s.Matrix.vstack(*chosen); assert (E8*T-s.diag(*signs)*E8).applyfunc(s.cancel)==s.zeros(8,12)
for sign in [1,-1]:
 R=(s.eye(12)+sign*T)/2
 for k in range(12):
  row=R[k,:]
  if s.Matrix.vstack(*chosen,row).subs(ell,2).rank()>len(chosen):chosen.append(row);signs.append(sign);orig.append(('completion',k,sign))
assert len(chosen)==12
E=s.Matrix.vstack(*chosen);det=s.factor(E.det());Ei=E.inv().applyfunc(s.cancel);B=(N*Ei).applyfunc(s.cancel);den=s.lcm([s.denom(c)for c in B]);B=(den*B).applyfunc(s.cancel);assert all(s.denom(c)==1 for c in B)
print('ALIGNED_EIGEN_COORDS',orig,'det',det,'N_den',s.factor(den),flush=True)
new=native_pfaffians(B,(ell,),());nc=new['context'];ng=nc.gens();pp=new['SS'];assert all(sum(m[i]for i,sg in enumerate(signs)if sg==-1)%2==0 for m in pp.to_dict());pfe=[];pfo=[]
for ix,p in new['sources']:
 ev={};od={}
 for m,c in p.to_dict().items():(od if sum(m[i]for i,sg in enumerate(signs)if sg==-1)%2 else ev)[m]=c
 pfe.append(nc.from_dict(ev));pfo.append(nc.from_dict(od))
print('PARITY_NATIVE','Pterms',len(pp.to_dict()),'PFterms',sum(len(p.to_dict())for _,p in new['sources']),'nonzero_even',sum(bool(p)for p in pfe),'odd',sum(bool(p)for p in pfo),time.monotonic()-start,flush=True)
import gzip
rec={'status':'EXACT_GLOBAL_KERNEL_EIGEN_COORDINATE_DISCOVERY_NOT_NECESSITY','E':[[str(s.factor(c))for c in row]for row in E.tolist()],'E_inverse':[[str(s.factor(c))for c in row]for row in Ei.tolist()],'E_determinant':str(det),'kernel_common_denominator':str(s.factor(den)),'signs':signs,'coordinates':orig,'kernel_polynomial':[[str(c)for c in row]for row in B.tolist()],'Pterms':len(pp.to_dict()),'pf_terms':sum(len(p.to_dict())for _,p in new['sources']),'seconds':time.monotonic()-start};Path('work/3322_formIII_aligned_parity_native.json').write_text(json.dumps(rec,indent=2)+'\n')
Path('work/3322_formIII_aligned_parity_native.data.json.gz').write_bytes(gzip.compress(json.dumps({'P':str(pp),'even':[str(p)for p in pfe],'odd':[str(p)for p in pfo]}).encode()))
