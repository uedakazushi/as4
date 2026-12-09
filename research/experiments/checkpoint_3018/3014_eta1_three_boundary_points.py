from pathlib import Path
prefix=Path('work/2994_DLC_localized_zero_module.py').read_text().split("with gzip.open('work/2992_iterated_cubic.binary.gz'")[0]
exec(compile(prefix,'original_native_tools','exec'))
newctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11)),ordering='lex');ng=newctx.gens()
with gzip.open('work/2960_cubic_cache.json.gz','rt')as st:old=json.load(st)
cubes=[fmpq_mpoly(p['polynomial'],ctx)for p in old['basis']];cubes.append(fmpq_mpoly(json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text())['primitive_row']['polynomial'],ctx));cubes.append(fmpq_mpoly(json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text())['results'][0]['new_cubic']['polynomial'],ctx));assert len(cubes)==17
raw=cubes+[p for ix,p in nn['sources']if ix[:6]==tuple(range(6))];results=[]
def ser(p):return '+'.join('('+str(c)+')'+''.join('*v'+str(j)+('^'+str(e)if e!=1 else'')for j,e in enumerate(m)if e)for m,c in p.to_dict().items())or'0'
for label,xx in [('D_minus2',fmpq(-2)),('D_plus2',fmpq(2)),('C_minus5over2',fmpq(-5,2))]:
 def sub(p):
  dd={}
  for m,c in p.to_dict().items():mon=m[:11];dd[mon]=dd.get(mon,fmpq(0))+c*xx**m[-2]
  return newctx.from_dict(dd)
 eq=[];seen=set()
 for p in raw:
  q=sub(p)
  if q:
   q=q/q.leading_coefficient()
   if str(q)not in seen:eq.append(q);seen.add(str(q))
 P=sub(nn['SS']);src='ring R=0,(hh,'+','.join('v'+str(i)for i in range(11))+'),dp;short=0;ideal J='+','.join(ser(p)for p in eq)+',hh*('+ser(P)+')-1;print("BOUNDARY17_INPUT_READY");ideal G=slimgb(J);print("BOUNDARY17_GB_COMPLETE");print(ncols(G));print(dim(G));print(G);quit;\n';path=Path('work/3014_'+label+'.sing');path.write_text(src);print('BOUNDARY17_SOURCE',label,len(eq),path.stat().st_size,flush=True)
 try:
  rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=cas_env,text=True,capture_output=True,timeout=30);valid=rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());completed=valid and'BOUNDARY17_GB_COMPLETE'in rr.stdout.splitlines();out={'point':str(xx),'status':'EXACT_BOUNDARY17_GB_COMPLETE'if completed else'CAS_FAILURE_OR_INCOMPLETE','stdout':rr.stdout,'stderr':rr.stderr,'returncode':rr.returncode};print(out,flush=True)
 except subprocess.TimeoutExpired as e:out={'point':str(xx),'status':'TIMEOUT_NO_BOUNDARY_COVERAGE_RESULT','partial_stdout':str(e.stdout)};print(out,flush=True)
 results.append(out);Path('work/3014_eta1_three_boundary_points.json').write_text(json.dumps({'status':'BOUNDED_EXACT_ORIGINAL_BOUNDARY_SEARCH','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
