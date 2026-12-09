exec(open('work/run540_msolve.py').read().split("for key in ['9_8','12_0']:")[0])
import sympy as s
for key in ['9_8','12_0']:
 D=json.loads(Path('work/487_'+key+'_generators.json').read_text());names=['z'+str(j)for j in [4,5,8,10,11,14]+[j for j in D['representative']if j not in D['basis']]];ns={v:s.Symbol(v)for v in names};ns.update(h=s.Symbol('h'),g=s.Symbol('g'));eq=[s.sympify(v.replace('^','**'),locals=ns)for v in D['generators']];P=s.expand((eq[-2]+1)/ns['h']*(eq[-1]+1)/ns['g']);eq=eq[:-2]+[P];out=[]
 for q in eq:
  poly=s.Poly(q,*[ns[v]for v in names]);den=math.lcm(*(int(co.q)for ex,co in poly.terms()));terms=[]
  for ex,co in poly.terms():
   cc=int(co*den)%prime;mon='*'.join(v+('^'+str(e)if e>1 else'')for v,e in zip(names,ex)if e);terms.append(str(cc)+('*'+mon if mon else''))
  out.append('+'.join(terms))
 path=Path('work/541_'+key+'.in');path.write_text(','.join(names)+'\n'+str(prime)+'\n'+',\n'.join(out)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 start=time.monotonic()
 with Path('work/541_'+key+'.log').open('w')as log:
  try:r=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o','work/541_'+key+'_output.txt','-S','-g','2','-l','2','-t','1','-v','2'],stdout=log,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=90);rc=r.returncode
  except subprocess.TimeoutExpired:rc=124
 print(key,rc,round(time.monotonic()-start,2),flush=True)
