from pathlib import Path
exec(Path('work/5595_triple_cubic_PL_modular_probe.py').read_text().split('mons=sorted')[0])
b=[0,1,0,1,1,0,1,0,1,0,0,1];tc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('tau',));records=[]
def tau_desc(q):
 items=[(ex[:12],int(ex[12])+sum(b[j]*int(ex[j])for j in range(12)),co)for ex,co in q.to_dict().items()]
 if not items:return tc.constant(0)
 assert len({k%2 for ex,k,co in items})==1;low=min(k for ex,k,co in items);records.append(low);out={}
 for ex,k,co in items:out[ex+((k-low)//2,)]=out.get(ex+((k-low)//2,),0)+co
 return tc.from_dict(out)
PP=tau_desc(P);generators=[tau_desc(q)for q in Q+[pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)]]
src=['ring r=(0,tau),('+','.join('v'+str(j)for j in range(12))+'),dp;','poly P='+str(PP)+';','ideal I='+','.join(map(str,generators))+',P-1;','print("START_TRIPLE_TAU_DESCENDED_SLIMGB");','ideal G=slimgb(I);','print("SLIM_G_SIZE");print(size(G));','print("SLIM_G_DIM");print(dim(G));','print(G);','quit;'];Path('work/5605_triple_tau_slimgb.sing').write_text('\n'.join(src)+'\n');Path('work/5605_triple_tau_slimgb_descent.json').write_text(json.dumps({'status':'EXACT_T_SIGN_DESCENT_OF_ORIGINAL_IDEAL_NOT_EXCLUSION_YET','weights':b,'removed_T_powers':records,'generators':list(map(str,generators)),'P':str(PP)},indent=2)+'\n')
