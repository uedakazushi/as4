from pathlib import Path
exec(Path('work/5605_triple_tau_slimgb.py').read_text().split('PP=tau_desc')[0])
polys=[tau_desc(q)for q in sources+targets];mons=sorted({ex[:12]for q in polys for ex in q.monoms()});where={m:i+1 for i,m in enumerate(mons)};un=fmpq_mpoly_ctx.get(('tau',));tau=un.gen(0)
def modulevector(q):
 groups={}
 for ex,co in q.to_dict().items():
  mon=ex[:12];groups[mon]=groups.get(mon,un.constant(0))+co*tau**int(ex[12])
 return '+'.join('('+str(co)+')*gen('+str(where[mon])+')'for mon,co in sorted(groups.items()))or '0'
text=['ring r=0,(tau),(dp,C);','module M='+','.join(modulevector(q)for q in polys[:1665])+';','module T='+','.join(modulevector(q)for q in polys[1665:])+';','print("START_UNIVARIATE_QQ_MODULE_1360_BY_1665");','module G=std(M);','print("EXACT_MODULE_GB_SIZE");print(size(G));','module R=reduce(T,G);','print("EXACT_TARGET_REMAINDERS");print(R);','print("PASS_COMPLETED_EXACT_UNIVARIATE_MODULE_REDUCTION");','quit;'];Path('work/5611_triple_tau_module.sing').write_text('\n'.join(text)+'\n');print('MODULE_EXPORT',len(mons),len(polys),Path('work/5611_triple_tau_module.sing').stat().st_size,time.monotonic()-st,flush=True)
