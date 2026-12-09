from pathlib import Path
import json,math,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/6210_tau2_k2_nine_model.json'));lit=json.load(open('work/6211_tau2_k2_small.json'))['iterations'][0];assert lit['free_Pw_indices']==list(range(6))and lit['dependent_Pw_indices']==[6,7,8]
old=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(9)));ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(6)));H=ctx.gens();images=list(H)
for o in lit['identities']:
 assert o['all_degree4_rows_verified']==495 and len(o['integer_numerators'])==474
 D=int(o['integer_denominator']);N=list(map(int,o['integer_numerators'][-6:]));images.append(sum((fmpq(c,D)*h for c,h in zip(N,H)),ctx.constant(0)))
def primitive(p):
 if not p:return p
 D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=D;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g
Q=[primitive(fmpq_mpoly(t,old).compose(*images))for t in s['quadrics']];Phi=[primitive(fmpq_mpoly(t,old).compose(*images))for t in s['original_all495_Pf8']];P=primitive(fmpq_mpoly(s['P'],old).compose(*images));assert P
top=[fmpq_mpoly(t,old).compose(*images)for t in s['original12_kernel_images']]
out={'status':'PASS_RECONSTRUCT_FIXED_K2_TAU2_INTERMEDIATE_SIX_MODEL_FROM_ALREADY_ALL495_ROW_IDENTITIES','k':'2','tau':'2','nine_to_six_images':list(map(str,images)),'original12_kernel_images':list(map(str,top)),'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'scope':'Exactintermediatesource forQQκmatching, usingactual6211positive3x495integeridentities. NoadditionalASclaim.','seconds':time.monotonic()-st}
Path('work/6234_tau2_k2_six_model.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',out['seconds'],flush=True)
