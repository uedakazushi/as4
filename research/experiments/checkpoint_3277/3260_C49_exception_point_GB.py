from pathlib import Path
prefix=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text().split('polys=[];descriptors=[];seen=set()')[0]
exec(compile(prefix,'all472_exact_sources','exec'))
from flint import nmod_mat
import gzip,pickle
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');C49=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['basis_count']):
  rec,x,e,loc=pickle.load(st);C49.append(codec.unpack_polynomial(rec,ctx))
assert len(C49)==49
selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());Q13=[fmpq_mpoly(extra['nonzero_chart_equations'][r['equation_index']]['divided_equation'],ctx)for r in selection['selected']];assert len(Q13)==13
sources=[p for ix,p in nn['sources']]+[C*g[j]for C in C49 for j in range(12)]+Q13;assert len(sources)==1096
prime=1000000007;point=(690030060,22533728)
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];targets=[nn['SS']*f for f in forms]
def specialized(p):
 d={}
 for m,c in p.to_dict().items():
  cp=m[:12];d[cp]=(d.get(cp,0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(point[0],int(m[-2]),prime)*pow(point[1],int(m[-1]),prime))%prime
 return {m:c for m,c in d.items()if c}
import os,subprocess
point=(690030060,22533728);prime=1000000007
# Typed integer coefficients avoid the historical GF fraction-input bug.
def ser(dd):return '+'.join('('+str(c)+')'+''.join('*v'+str(j)+('^'+str(m[j])if m[j]!=1 else'')for j in range(11)if m[j])for m,c in dd.items())or'0'
sp=list(g);sp[11]=ctx.constant(1);sp[-2]=ctx.constant(point[0]);sp[-1]=ctx.constant(point[1])
polys=[p.compose(*sp)for ix,p in nn['sources']if tuple(ix[:6])==tuple(range(6))]+[p.compose(*sp)for p in C49+Q13];pp=nn['SS'].compose(*sp);tt=[f.compose(*sp)for f in forms]
def dd(p):return {m[:12]:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in p.to_dict().items()}
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
script='ring R='+str(prime)+',(hh,'+','.join('v'+str(j)for j in range(11))+'),dp;short=0;option(redSB);ideal J='+','.join(ser(dd(p))for p in polys)+',hh*('+ser(dd(pp))+')-1;ideal G=slimgb(J);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}ideal T='+','.join(ser(dd(p))for p in tt)+';int i;for(i=1;i<=5;i++){print("PHI_REMAINDER "+string(i)+" "+string(reduce(T[i],G)));}quit;\n';Path('work/3260_C49_exception_point.sing').write_text(script)
try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3260_C49_exception_point.sing'],env=env,capture_output=True,text=True,timeout=35)
except subprocess.TimeoutExpired as e:Path('work/3260_C49_exception_point.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT35\n');print('C49_GF_SAT_POINT_TIMEOUT35_NO_CONCLUSION',time.monotonic()-start,flush=True)
else:Path('work/3260_C49_exception_point.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);print('C49_GF_SAT_POINT_GB',out.returncode,out.stdout[:1500],time.monotonic()-start,flush=True)
