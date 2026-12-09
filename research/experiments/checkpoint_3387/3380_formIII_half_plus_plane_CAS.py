from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('nn=native_pfaffians')[0];exec(compile(prefix,'original_kernel_for_half','exec'))
import gzip,itertools
act=json.loads(Path('work/3321_formIII_full_kernel_involution.json').read_text());model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());T=s.Matrix([[s.sympify(c,locals={'ell':ell})for c in row]for row in act['T_normalized']]);H=s.eye(12)
for r in model['ten_linear_conditions_on_both_candidates']:i=r['coordinate'];H[i,10]=-s.sympify(r['intercept_v10'],locals={'ell':ell});H[i,11]=-s.sympify(r['slope_v11'],locals={'ell':ell})
rows=(H.extract([1,2,3,4,5,7,8,9],range(12))*(s.eye(12)+T)/2).subs(ell,s.Rational(1,2));R,piv=rows.rref();assert len(piv)==3 and 10 not in piv and 11 not in piv;free=[i for i in range(12)if i not in piv];Z=s.zeros(12,len(free))
for j,k in enumerate(free):
 Z[k,j]=1
 for i,p in enumerate(piv):Z[p,j]=-R[i,k]
assert rows*Z==s.zeros(8,9);new=native_pfaffians(N.subs(ell,s.Rational(1,2))*Z,(),());ctx=new['context'];g=ctx.gens();P=new['SS'];pf=[p for ix,p in new['sources']];sidx=free.index(10);print('HALF_PLUS_PLANES_KERNEL','rank',len(piv),'free',free,'Pf',len(pf),'terms',sum(len(p.to_dict())for p in pf),'Pterms',len(P.to_dict()),time.monotonic()-start,flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
def ser(p,prime):
 terms=[]
 for m,c in p.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if prime else c
  if co:terms.append('('+str(co)+')'+''.join('*v'+str(j)+('^'+str(int(e))if e!=1 else'')for j,e in enumerate(m)if e))
 return '+'.join(terms)or'0'
for prime,limit in [(32003,20),(0,60)]:
 for chart in ['s_one','s_zero']:
  code='ring R='+str(prime)+',(hh,'+','.join('v'+str(i)for i in range(9))+'),dp;short=0;option(redSB);ideal I='+','.join(ser(p,prime)for p in pf)+',hh*('+ser(P,prime)+')-1,v'+str(sidx)+('-1'if chart=='s_one'else'')+';ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}int j;for(j=1;j<=ncols(G);j++){print("GB "+string(G[j]));}quit;\n';name='work/3380_half_'+str(prime)+'_'+chart;Path(name+'.sing').write_text(code);print('HALF_PLUS_CAS_START',prime,chart,len(code),time.monotonic()-start,flush=True)
  try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=limit)
  except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');rec={'characteristic':prime,'chart':chart,'status':'TIMEOUT_NO_CONCLUSION','limit':limit}
  else:Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);rec={'characteristic':prime,'chart':chart,'status':'CONDITIONAL_THREE_PLUS_PLANES_FIXED_HALF_CAS_NOT_UNCONDITIONAL_AS_CLASSIFICATION','returncode':r.returncode,'summary':[l for l in r.stdout.splitlines()if l.startswith(('DIM ','SIZE ','VDIM '))],'errors':[l[:120]for l in r.stdout.splitlines()if l.lstrip().startswith('?')]};print('HALF_GB_PREFIX',r.stdout[:1200],flush=True)
  reports.append(rec);Path('work/3380_formIII_half_plus_plane_CAS.json').write_text(json.dumps({'status':'FIXED_HALF_PLUS_HYPOTHESES_DISCOVERY','lambda':'1/2','plus_pivots':piv,'free_original_coordinates':free,'kernel_map':[[str(c)for c in row]for row in Z.tolist()],'results':reports,'seconds':time.monotonic()-start},indent=2,default=int)+'\n');print('HALF_PLUS_CAS_RESULT',rec,time.monotonic()-start,flush=True)
