from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('nn=native_pfaffians')[0];exec(compile(prefix,'original_kernel','exec'))
import gzip
vv=s.symbols('v0:12');raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));minus=json.loads(Path('work/3419_half_parity_linear_targets.json').read_text());plus=[s.sympify(p,locals={'ell':ell}).subs(ell,s.Rational(1,2))for p,(sg,j)in zip(raw['forms'],raw['forms_origin'])if sg==1][:3];forms=plus+[s.sympify(p)for p in minus['primitive_forms'][1:]];assert len(forms)==7
L=s.Matrix([[s.diff(f,v)for v in vv]for f in forms]);mat=json.loads(Path('work/3372_formIII_primitive_original_kernel_map.json').read_text());Map=s.Matrix([[s.sympify(c,locals={'ell':ell}).subs(ell,s.Rational(1,2))for c in row]for row in mat['original_compact_map']]);R,piv=(L*Map.inv()).rref();free=[i for i in range(12)if i not in piv];Z=s.zeros(12,len(free))
for j,k in enumerate(free):
 Z[k,j]=1
 for i,p in enumerate(piv):Z[p,j]=-R[i,k]
assert Z.rank()==5;nn=native_pfaffians(N.subs(ell,s.Rational(1,2))*Z,(),());P=nn['SS'];pf=[p for ix,p in nn['sources']if tuple(ix[:6])==tuple(range(6))];print('FIVE_VARIABLE_KERNEL','free',free,time.monotonic()-start,flush=True)
def ser(p):return '+'.join('('+str(c)+')'+''.join('*v'+str(j)+('^'+str(int(e))if e!=1 else'')for j,e in enumerate(m)if e)for m,c in p.to_dict().items())or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';report={'status':'EXACT_SEVEN_NECESSARY_PLANES_QQ_RESTRICTION_WITH_QQ_IDENTITY_DEPENDENCIES','free_original_rows':free,'kernel_map':[[str(c)for c in row]for row in Z.tolist()],'P':str(P),'primitive_forms':list(map(str,forms)),'results':[]}
assert 10 in free;scale=free.index(10)
for chart in ['one','zero']:
 text='ring R=0,(hh,'+','.join('v'+str(i)for i in range(5))+'),dp;short=0;option(redSB);ideal I='+','.join(ser(p)for p in pf)+',hh*('+ser(P)+')-1,v'+str(scale)+('-1'if chart=='one'else'')+';ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));int j;for(j=1;j<=ncols(G);j++){print("GB "+string(G[j]));}quit;\n';name='work/3421_half_QQ7_'+chart;Path(name+'.sing').write_text(text);print('START',chart,time.monotonic()-start,flush=True)
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=45)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');report['results'].append({'chart':chart,'status':'TIMEOUT'});print('TIMEOUT',chart,flush=True)
 else:Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);report['results'].append({'chart':chart,'returncode':r.returncode,'output':r.stdout});print('RESULT',chart,r.returncode,r.stdout[:2400],time.monotonic()-start,flush=True)
Path('work/3421_half_seven_planes_restriction.json').write_text(json.dumps(report,indent=2)+'\n')
