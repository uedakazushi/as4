from pathlib import Path
prefix=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text().split('polys=[];descriptors=[];seen=set()')[0]
exec(compile(prefix,'original_native_and_global_necessities','exec'))
from flint import fmpq
import os,subprocess,hashlib
rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());E=[s.cancel(s.sympify(v,locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t))for v in model['coordinates']]
def param(expr):
 return ctx.from_dict({(0,)*9+(int(m[0]),0,0,int(m[1]),int(m[2])):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),t,xi,eta,domain=s.QQ).terms()})
sub=[param(q)if j!=0 else g[0]+param(eta*q)for j,q in enumerate(E)];sub[2]+=g[2];sub[5]+=g[5];sub[3]=sub[5];assert sub[9]==g[9]and sub[11]==1;sub+=list(g[-2:])
Phi=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];assert all(not f.compose(*sub)for f in Phi)
def rescale_eta_v0(p):
 dd=p.to_dict();K=max(0,max(int(m[0]-m[-1])for m in dd));return ctx.from_dict({m[:-1]+(int(m[-1]+K-m[0]),):c for m,c in dd.items()}),K
old=json.loads(Path('work/2979_source_description.json').read_text());C=[fmpq_mpoly(v['polynomial'],ctx)for v in old['compressed_cubic_rows']]+[cubics[-1]];assert len(C)==17
selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());Q13=[fmpq_mpoly(extra['nonzero_chart_equations'][r['equation_index']]['divided_equation'],ctx)for r in selection['selected']];PF15=[p for ix,p in nn['sources']if tuple(ix[:6])==tuple(range(6))];assert len(PF15)==15
polys=[];descriptors=[];seen=set();Q=g[9]**2+g[-2]*g[9]+g[-1];modelzero=list(g)
for j in [0,2,5]:modelzero[j]=ctx.constant(0)
for i,p in enumerate(PF15+C+Q13):
 pp,K=rescale_eta_v0(p);pp=pp.compose(*sub)
 if not pp:continue
 mon=pp.term_content().monoms()[0];a,b=int(mon[-2]),int(mon[-1]);pp=pp//(g[-2]**a*g[-1]**b);lc=pp.leading_coefficient();pp=pp/lc
 if str(pp)in seen:continue
 seen.add(str(pp));_,rr=divmod(pp.compose(*modelzero),Q);assert not rr;polys.append(pp);descriptors.append({'index':i,'eta_v0_scaling_power':K,'xi_power_removed':a,'eta_power_removed':b,'rational_leading_divisor':str(lc)})
PP,pk=rescale_eta_v0(nn['SS']);P=PP.compose(*sub);mon=P.term_content().monoms()[0];P=P//(g[-2]**mon[-2]*g[-1]**mon[-1]);P=P/P.leading_coefficient()
def serialize(p):
 out=[]
 for m,c in p.to_dict().items():
  f=['('+str(c)+')']
  for j,e in enumerate(m):
   if e:f.append(str(g[j])+('^'+str(int(e))if e!=1 else''))
  out.append('*'.join(f))
 return '+'.join(out)or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';point=(3,5);pointsub=list(g);pointsub[-2]=ctx.constant(3);pointsub[-1]=ctx.constant(5);GF=[p.compose(*pointsub)for p in polys];GP=P.compose(*pointsub)
def script_for(field,ps,pp,label):
 return 'ring R='+field+', (hh,v0,v2,v5,v9),dp;short=0;option(redSB);ideal J='+','.join(serialize(p)for p in ps)+',hh*('+serialize(pp)+')-1;print("'+label+'_INPUT_READY");ideal G=slimgb(J);print("'+label+'_GB_COMPLETE");print("GB_SIZE "+string(ncols(G)));print("GB_DIM "+string(dim(G)));if(dim(G)==0){print("GB_VDIM "+string(vdim(G)));}print(G);quit;\n'
meta={'status':'CONDITIONAL_SEVEN_PLANES_CANDIDATE_EXPLORATION_NOT_GLOBAL_COVERAGE','assumptions':'five Phi + model6 and10, S=1, Punit, xi eta D L C units. These seven-plane necessities are NOT assumed globally proved.','remaining_compact_coordinates':['eta*V0-eta*E0(t)','V2-E2(t)','V5-E5(t)','t=V9'],'expected_quadratic':'t²+xi*t+eta','generator_descriptors':descriptors,'generator_count':len(polys),'model_retention_mod_Q_verified':True,'source_types':['15 original Pfaffians on Punit','17 globalcubicnecessities','13globalquarticnecessities'],'GF_point':point,'seconds_prepare':time.monotonic()-start};Path('work/3153_conditional_seven_planes_candidate.json').write_text(json.dumps(meta,indent=2)+'\n')
def run_cas(path,script,budget):
 path.write_text(script)
 try:
  rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=budget);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());return rr.stdout,'COMPLETE'
 except subprocess.TimeoutExpired as e:return(e.stdout or b'').decode(errors='replace')+'\nTIMEOUT\n','TIMEOUT'
gfpath=Path('work/3153_conditional7_GF.sing');gfscript=script_for('32003',GF,GP,'COND7_GF');out,status=run_cas(gfpath,gfscript,20);Path('work/3153_conditional7_GF.txt').write_text(out);meta['GF_status']=status;meta['GF_vdim2']='GB_VDIM 2'in out.splitlines();print('COND7_GF_RESULT',status,meta['GF_vdim2'],time.monotonic()-start,flush=True)
if status=='COMPLETE'and meta['GF_vdim2']:
 path=Path('work/3153_conditional7_QQ_parameters.sing');script=script_for('(0,xi,eta)',polys,P,'COND7_QQ');out,status=run_cas(path,script,75);Path('work/3153_conditional7_QQ_parameters.txt').write_text(out);meta['QQ_parameter_status']=status;meta['QQ_vdim2']='GB_VDIM 2'in out.splitlines();print('COND7_QQ_RESULT',status,meta['QQ_vdim2'],time.monotonic()-start,flush=True)
meta['seconds']=time.monotonic()-start;Path('work/3153_conditional_seven_planes_candidate.json').write_text(json.dumps(meta,indent=2)+'\n')
