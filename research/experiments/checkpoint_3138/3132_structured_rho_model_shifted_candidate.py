from pathlib import Path
prefix=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text().split('polys=[];descriptors=[];seen=set()')[0]
exec(compile(prefix,'native_original_and_global_necessities','exec'))
import gzip,pickle,os,subprocess,hashlib
from flint import fmpq
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());E=[s.cancel(s.sympify(v,locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,t))for v in model['coordinates']];assert E[9]==(t-xi)/2 and E[11]==1

def modelpoly(expr):
 P=s.Poly(s.cancel(expr),t,xi,eta,domain=s.QQ);return ctx.from_dict({(0,)*9+(int(m[0]),0,0,int(m[1]),int(m[2])):fmpq(str(c))for m,c in P.terms()})
sub=list(g)
for j in range(12):
 if j==0:sub[j]=g[j]+modelpoly(eta*E[j])
 elif j in [9,11]:sub[j]=modelpoly(E[j])
 else:sub[j]=g[j]+modelpoly(E[j])
def eta_v0_rescaling(p):
 dd=p.to_dict();power=max(0,max(int(m[0]-m[-1])for m in dd));return ctx.from_dict({m[:-1]+(int(m[-1]+power-m[0]),):c for m,c in dd.items()})

Cs=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 head=pickle.load(st)
 for i in range(head['basis_count']):
  rec,x,e,loc=pickle.load(st);Cs.append(codec.unpack_polynomial(rec,ctx))
assert len(Cs)==49;chosen=[p for ix,p in nn['sources']if tuple(ix[:6])==tuple(range(6))];assert len(chosen)==15
allraw=Cs+chosen;translated=[];models=[];Q=g[9]**2-g[-2]**2+4*g[-1];submodel=list(g)
for j in range(11):
 if j!=9:submodel[j]=ctx.constant(0)
for i,p in enumerate(allraw):
 pp=eta_v0_rescaling(p).compose(*sub);assert pp;mon=pp.term_content().monoms()[0];pp=pp//(g[-2]**mon[-2]*g[-1]**mon[-1]);pp=pp/pp.leading_coefficient();assert pp.degrees()[11]==0
 # Every true B model is retained; no extra model equation is imposed on the ideal.
 _,rr=divmod(pp.compose(*submodel),Q);assert not rr;translated.append(pp)
 if i%10==0:print('STRUCTURED_RHO_NECESSARY_GENERATOR_READY',i,len(pp),time.monotonic()-start,flush=True)
P=eta_v0_rescaling(nn['SS']).compose(*sub);mon=P.term_content().monoms()[0];P=P//(g[-2]**mon[-2]*g[-1]**mon[-1]);P=P/P.leading_coefficient()

def serialize(p):
 terms=[]
 for m,c in p.to_dict().items():
  factors=['('+str(c)+')']
  for j,a in enumerate(m):
   if a:factors.append(str(g[j])+('^'+str(int(a))if a!=1 else''))
  terms.append('*'.join(factors))
 return '+'.join(terms)or'0'
ring='ring R=(32003,xi,eta),(hh,v0,v1,v2,v3,v4,v5,v6,v7,v8,v10,v9),dp;short=0;option(redSB);\n';source=ring+'ideal J='+','.join(serialize(p)for p in translated)+',hh*('+serialize(P)+')-1;\nprint("STRUCTURED_RHO_GENERIC49_15_INPUT_READY");ideal G=slimgb(J);print("STRUCTURED_RHO_GENERIC_GB_COMPLETE");print(ncols(G));print(dim(G));print(G);quit;\n';path=Path('work/3132_structured_rho_model_shifted_candidate.sing');path.write_text(source);meta={'status':'SHIFTED_GF_PARAMETER_FIELD_EXPLORATION_NOT_QQ_OR_CLOSED_COVERAGE','generators':64,'cubics':49,'P_unit_Pfaffians':15,'model_retention_mod_t_quadratic':True,'coordinate_shift_invertible_over_eta_unit':True,'structured_only_eta_v0_rescaled':True,'rho_quadratic_is_even':True,'input_sha256':hashlib.sha256(source.encode()).hexdigest(),'input_bytes':len(source),'translated_term_counts':[len(p)for p in translated],'preparation_seconds':time.monotonic()-start};Path('work/3132_structured_rho_model_shifted_candidate.json').write_text(json.dumps(meta,indent=2)+'\n');print('SHIFTED_INPUT_PREPARED',len(source),time.monotonic()-start,flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);Path('work/3132_structured_rho_model_shifted_candidate_CAS.txt').write_text(run.stdout+'\nSTDERR\n'+run.stderr);assert run.returncode==0 and not any(l.lstrip().startswith('?')for l in run.stdout.splitlines());meta['CAS_status']='COMPLETED'if'STRUCTURED_RHO_GENERIC_GB_COMPLETE'in run.stdout else'INCOMPLETE';print('SHIFTED_CAS_STATUS',meta['CAS_status'],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:
 Path('work/3132_structured_rho_model_shifted_candidate_CAS.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT90\n');meta['CAS_status']='TIMEOUT90_NO_CONCLUSION';print(meta['CAS_status'],time.monotonic()-start,flush=True)
meta['seconds']=time.monotonic()-start;Path('work/3132_structured_rho_model_shifted_candidate.json').write_text(json.dumps(meta,indent=2)+'\n')
