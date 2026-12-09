from pathlib import Path
src=Path('work/2363_Bzero_polynomial_witness.py').read_text();exec(compile(src[:src.index("print('BZERO_POLY_MATRIX'")],'work/2363_syzygy_setup','exec'))
# Use only original source polynomials; targets do not enter the syzygy calculation.
M=nmod_mat([row(q)for q in dd],p);E,rank=M.rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];ET,rank2=nmod_mat([row(q,cc)for q in dd],p).transpose().rref();assert rank2==rank;rr=[next(j for j in range(ET.ncols())if ET[k,j])for k in range(rank)];dep=[j for j in range(len(sources))if j not in set(rr)];XB=nmod_mat([row(dd[j],cc)for j in rr],p).transpose().solve(nmod_mat([row(dd[j],cc)for j in dep],p).transpose());Srows=[]
for k,j in enumerate(dep):
 out=[0]*len(base);out[j//(D+1)]=pow(3,j%(D+1),p)
 for a,oldj in enumerate(rr):out[oldj//(D+1)]=(out[oldj//(D+1)]-int(XB[a,k])*pow(3,oldj%(D+1),p))%p
 Srows.append(out)
SE,syzygy_rank=nmod_mat(Srows,p).transpose().rref();pick=[next(j for j in range(SE.ncols())if SE[k,j])for k in range(syzygy_rank)];selected=[dep[j]for j in pick];print('POLYNOMIAL_SYZYGY_FIELD_RANK',syzygy_rank,'BASESOURCES',len(base),'SECONDS',time.monotonic()-start,flush=True)
QB=fmpq_mat([row(dd[j],cc,False)for j in rr]).transpose();QT=fmpq_mat([row(dd[j],cc,False)for j in selected]).transpose();X=QB.solve(QT,algorithm='dixon');assert QB*X==QT;witness=[]
for k,j in enumerate(selected):
 answer=ctx.constant(0);co=[[fmpq(0)for e in range(D+1)]for q,ix in base];co[j//(D+1)][j%(D+1)]=fmpq(1)
 for a,i in enumerate(rr):
  c=X[a,k]
  if c:answer+=sources[i]*c;co[i//(D+1)][i%(D+1)]-=c
 assert answer==sources[j],k;witness.append([[n,[str(c)for c in coeff]]for n,coeff in enumerate(co)if any(coeff)])
print('ALL_ORIGINAL_QQ_POLYNOMIAL_SYZYGIES_PASS',len(witness),'SECONDS',time.monotonic()-start,flush=True)
# Independent point-field evaluation proves that these exhaust the generic quartic kernel.
mons8=sorted({m[:8]for q,ix in base for m in q.to_dict()});mm={m:j for j,m in enumerate(mons8)};ev=[]
for q,ix in base:
 out=[0]*len(mons8)
 for mon,c in q.to_dict().items():out[mm[mon[:8]]]=(out[mm[mon[:8]]]+int(c.numerator)*pow(int(c.denominator)%p,-1,p)*pow(3,mon[8],p))%p
 ev.append(out)
_,quartic_rank=nmod_mat(ev,p).rref();assert quartic_rank+syzygy_rank==len(base)
report={'status':'PASS','scope':'EXACTQQ[t]syzygiesamongBzerooriginalquarticPfaffians;independence/rankboundsbyvalidfixedmatrixmodrank,notmodularidealclaim','original_indices':[list(ix)for q,ix in base],'normalizing_constants':[str(next(iter(native['pfaffian'](ix).to_dict().values())))for q,ix in base],'syzygies':witness,'coefficient_degree':D,'syzygy_rank':syzygy_rank,'quartic_rank':quartic_rank,'pivot_prime':p,'evaluation_t':3,'elapsed_seconds':time.monotonic()-start};Path('work/2369_Bzero_polynomial_syzygies.json.gz').write_bytes(gzip.compress(json.dumps(report,indent=2).encode(),9,mtime=0));print('PASS COMPLETE_GENERIC_QUARTIC_SYZYGY_BASIS',quartic_rank,syzygy_rank,flush=True)
