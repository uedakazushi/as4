from pathlib import Path
p=Path('work/3040_resumed_raw_D0_univariate_module.py').read_text();a=p.index('with gzip.open(\'work/3038_D0_univariate_unit_module.binary.gz\',\'rb\')');b=p.index('def add(',a);exec(compile(p[:b],'raw632load','exec'))
for rec in pending:
 row=rec['row']
 for j in range(rec['last'],len(basis)):
  co=evaluate(row,pivots[j])
  if co:row=row-co*basis[j];rec['reductions'].append([j,co.encode()])
 rec['row']=row;rec['last']=len(basis)
 assert all(not evaluate(row,p)for p in pivots)
rs=[]
with gzip.open('work/3038_D0_target_residuals.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['target_count']):
  packed,x,e,loc=pickle.load(st);rs.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 assert pickle.load(st)['roundtrips_exact']
mons=sorted(set(m[:12]for rec in pending for m in rec['row'].p.monoms())|set(m[:12]for r in rs for m in r.p.monoms()));index={m:i+1 for i,m in enumerate(mons)}
def vector(row):
 return '+'.join('('+str(co.p).replace('xi','xx')+')*gen('+str(index[m])+')'for m,co in row.groups().items())or '0*gen(1)'
# row.groups() scalar coefficients retainxi/Fshifts: include these units exactly.
def scalar(co):
 out='('+str(co.p)+')'
 for base,power in [('xi',co.x),('eta',co.e),('(xi-2)',co.loc[0]),('(xi+2)',co.loc[1])]:
  if power>0:out+='*'+base+'^'+str(power)
  elif power<0:out+='/('+base+'^'+str(-power)+')'
 assert co.e==0 and co.loc[2]==0;return out

def vector(row):return '+'.join('('+scalar(co)+')*gen('+str(index[m])+')'for m,co in row.groups().items())or '0*gen(1)'
lines=['ring r=(0,xi),(z),(c,dp);','option(noredSB);option(noredTail);','module M='+',\n'.join(vector(r['row'])for r in pending)+';','print("PENDING43_BUILT");module G=std(M);print("PENDING_STD");print(size(G));']
for i,r in enumerate(rs):lines+=['vector T'+str(i)+'='+vector(r)+';','print("TARGET_'+str(i)+'");print(reduce(T'+str(i)+',G)==0);']
lines+=['quit;'];out=Path('work/3048_D0_pending_field_module.sing');out.write_text('\n'.join(lines)+'\n');Path('work/3048_D0_pending_field_module.json').write_text(json.dumps({'status':'EXACT_SOURCE_PREPARATION_ONLY','source_count':len(pending),'compact_monomials':len(mons),'input_bytes':out.stat().st_size,'source_basis':632,'terms':[len(r['row'].p)for r in pending],'target_terms':[len(r.p)for r in rs]},indent=2)+'\n');print('PENDING_FIELD_INPUT',len(pending),len(mons),out.stat().st_size,time.monotonic()-start,flush=True)
