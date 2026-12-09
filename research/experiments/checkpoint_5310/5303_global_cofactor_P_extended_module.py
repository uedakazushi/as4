exec(open('work/5302_global_odd_cofactor_P_module.py').read().split('base=fmpq_mpoly_ctx')[0])
from itertools import product
base=fmpq_mpoly_ctx.get(('E','H','C','x','y'));ee,hh,cc,xx,yy=base.gens();zero=base.constant(0);mons=[m for d in [0,2,4]for m in product(range(d+1),repeat=3)if sum(m)==d];lookup={m:i for i,m in enumerate(mons)}
def vector(poly):
 rows=[{}for _ in mons]
 for m,a in poly.to_dict().items():
  assert m[:3]in lookup;rows[lookup[m[:3]]][m[3:]]=a
 return [base.from_dict(r)for r in rows]
phis=[q.compose(*images)for q in src[15:30]];source=[];keys=[]
for k,q in enumerate(Q+phis):
 if not q:continue
 deg=max(sum(m[:3])for m in q.monoms());parity={sum(m[:3])%2 for m in q.monoms()};assert len(parity)==1;sg=parity.pop()
 for d in range(sg,5-deg,2):
  for m in product(range(d+1),repeat=3):
   if sum(m)!=d:continue
   source.append(vector(q*f**m[0]*j**m[1]*p**m[2]));keys.append(['original',k,m])
dat=json.load(open('work/5298_global_odd_rank_Eunit_GF.json'));oo=fmpq_mpoly_ctx.get(tuple(dat['variables']));tt,oe,oh,oc,ox,oy=oo.gens();G=(ox*oy-1)*(oh**3-oy*oh**2+ox*oh-1)
for k,txt in enumerate(dat['sources'][:-1]):
 pp=fmpq_mpoly(txt,oo);q=pp//G;assert pp==q*G;bb=base.from_dict({m[1:]:a for m,a in q.to_dict().items()})
 for z in range(len(mons)):source.append([bb if t==z else zero for t in range(len(mons))]);keys.append(['cofactor',k,mons[z]])
assert len(mons)==22;targets=[vector(P),vector(P*P)];prefix=Path('work/5303_global_odd_J_P_extended_module');prefix.with_suffix('.json').write_text(json.dumps({'variables':base.names(),'basis_odd_monomials':mons,'source_keys':keys,'source_vectors':[[str(p)for p in row]for row in source],'target_vectors':[[str(p)for p in v]for v in targets]},indent=2)+'\n')
script='ring r=0,('+','.join(base.names())+'),dp;\nshort=0;\nmodule II='+',\n'.join('['+','.join(str(p)for p in v)+']'for v in source)+';\nmodule goal='+',\n'.join('['+','.join(str(p)for p in v)+']'for v in targets)+';\nprint("EXTENDED_MODULE_STD_BEGIN");\nmodule B=std(II);\nprint("EXTENDED_MODULE_BASIS_SIZE "+string(size(B)));\nmodule N=reduce(goal,B);\nfor(int k=1;k<=2;k++){if(N[k]==0){print("TARGET_ZERO "+string(k));matrix TT=lift(II,module(goal[k]));vector ck=0;for(int j=1;j<=ncols(II);j++){ck=ck+II[j]*TT[j,1];}if(ck==goal[k]){print("PASS_QQ_EXTENDED_COFACTOR_P_POWER "+string(k));for(int j=1;j<=nrows(TT);j++){if(TT[j,1]!=0){print("COEF "+string(k)+" "+string(j)+" "+string(TT[j,1]));}}}}else{print("TARGET_NONZERO "+string(k));}}\nquit;\n';prefix.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(prefix.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);prefix.with_suffix('.stdout').write_text(r.stdout);prefix.with_suffix('.stderr').write_text(r.stderr);print('COFACTOR_P_EXTENDED_MODULE_EXIT',r.returncode,time.monotonic()-st,r.stdout[:300],flush=True)
except subprocess.TimeoutExpired as ex:
 prefix.with_suffix('.stdout').write_bytes(ex.stdout or b'');prefix.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('COFACTOR_P_EXTENDED_MODULE_TIMEOUT45',time.monotonic()-st,flush=True)
