from pathlib import Path
prefix=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text().split('polys=[];descriptors=[];seen=set()')[0]
exec(compile(prefix,'native_original_and_global_necessities','exec'))
import gzip,pickle,os,subprocess,hashlib
from flint import fmpq
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());E=[s.cancel(s.sympify(v,locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t))for v in model['coordinates']];assert E[9]==t and E[11]==1

def modelpoly(expr):
 P=s.Poly(s.cancel(expr),t,xi,eta,domain=s.QQ);return ctx.from_dict({(0,)*9+(int(m[0]),0,0,int(m[1]),int(m[2])):fmpq(str(c))for m,c in P.terms()})
sub=list(g)
sub[11]=ctx.constant(1);sub[3]=g[3]+g[5];sub[1]=g[1]+g[10]-(3-g[-2])*g[9]-2*(g[-1]+g[-2]);sub[4]=g[4]+g[10]-2*g[9]-(g[-2]+g[-1]);sub[7]=g[7]+g[10]+2*g[9]+3*g[-2];sub[8]=g[8]+(g[-2]-3)*g[9]+2*g[-1]-3*g[-2]
Phi=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]]
assert [f.compose(*sub)for f in Phi]==[g[j]for j in [3,1,4,7,8]]
Cs=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 head=pickle.load(st)
 for i in range(head['basis_count']):
  rec,x,e,loc=pickle.load(st);Cs.append(codec.unpack_polynomial(rec,ctx))
assert len(Cs)==49;chosen=[p for ix,p in nn['sources']if tuple(ix[:6])==tuple(range(6))];assert len(chosen)==15
allraw=Cs+chosen;translated=[];models=[];Q=g[9]**2+g[-2]*g[9]+g[-1];submodel=list(g)
for j in range(11):
 if j!=9:submodel[j]=ctx.constant(0)
for i,p in enumerate(allraw):
 pp=p.compose(*sub);assert pp;mon=pp.term_content().monoms()[0];pp=pp//(g[-2]**mon[-2]*g[-1]**mon[-1]);pp=pp/pp.leading_coefficient();assert pp.degrees()[11]==0
 # Every true B model is retained; no extra model equation is imposed on the ideal.
 translated.append(pp)
 if i%10==0:print('PARTIAL_PLANE_SHIFTED_NECESSARY_GENERATOR_READY',i,len(pp),time.monotonic()-start,flush=True)
P=nn['SS'].compose(*sub);mon=P.term_content().monoms()[0];P=P//(g[-2]**mon[-2]*g[-1]**mon[-1]);P=P/P.leading_coefficient()

def serialize(p):
 terms=[]
 for m,c in p.to_dict().items():
  factors=['('+str(c)+')']
  for j,a in enumerate(m):
   if a:factors.append(str(g[j])+('^'+str(int(a))if a!=1 else''))
  terms.append('*'.join(factors))
 return '+'.join(terms)or'0'
ring='ring R=(32003,xi,eta),(hh,v1,v3,v4,v7,v8,v0,v2,v5,v6,v10,v9),wp(1,8,8,8,8,8,1,1,1,1,1,1);short=0;option(redSB);\n';source=ring+'ideal J='+','.join(serialize(p)for p in translated)+',hh*('+serialize(P)+')-1;\nprint("PARTIAL_PLANE_SHIFTED_GENERIC49_15_INPUT_READY");ideal G=slimgb(J);print("PARTIAL_PLANE_SHIFTED_GENERIC_GB_COMPLETE");print(ncols(G));print(dim(G));print(G);quit;\n';path=Path('work/3128_partial_plane_shifted_generic_candidate.sing');path.write_text(source);meta={'status':'SHIFTED_GF_PARAMETER_FIELD_EXPLORATION_NOT_QQ_OR_CLOSED_COVERAGE','generators':64,'cubics':49,'P_unit_Pfaffians':15,'partial_shift_maps_five_general_Phi_to_coordinates':True,'coordinate_shift_polynomial_invertible_determinant1':True,'input_sha256':hashlib.sha256(source.encode()).hexdigest(),'input_bytes':len(source),'translated_term_counts':[len(p)for p in translated],'preparation_seconds':time.monotonic()-start};Path('work/3128_partial_plane_shifted_generic_candidate.json').write_text(json.dumps(meta,indent=2)+'\n');print('SHIFTED_INPUT_PREPARED',len(source),time.monotonic()-start,flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);Path('work/3128_partial_plane_shifted_generic_candidate_CAS.txt').write_text(run.stdout+'\nSTDERR\n'+run.stderr);assert run.returncode==0 and not any(l.lstrip().startswith('?')for l in run.stdout.splitlines());meta['CAS_status']='COMPLETED'if'PARTIAL_PLANE_SHIFTED_GENERIC_GB_COMPLETE'in run.stdout else'INCOMPLETE';print('SHIFTED_CAS_STATUS',meta['CAS_status'],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:
 Path('work/3128_partial_plane_shifted_generic_candidate_CAS.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT90\n');meta['CAS_status']='TIMEOUT90_NO_CONCLUSION';print(meta['CAS_status'],time.monotonic()-start,flush=True)
meta['seconds']=time.monotonic()-start;Path('work/3128_partial_plane_shifted_generic_candidate.json').write_text(json.dumps(meta,indent=2)+'\n')
