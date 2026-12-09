from pathlib import Path
prefix=Path('work/3153_conditional_seven_planes_candidate.py').read_text().split('polys=[];descriptors=[];seen=set();Q=')[0]
exec(compile(prefix,'original_45_sources_and_model_parameters','exec'))
sub[6]+=g[6];sub[10]+=g[10]
for j in [1,4,7]:sub[j]+=g[10]
assert all(not p.compose(*sub)for p in Phi)
polys=[];descriptors=[];seen=set();Q=g[9]**2+g[-2]*g[9]+g[-1];modelzero=list(g)
for j in [0,2,5,6,10]:modelzero[j]=ctx.constant(0)
for i,p in enumerate(PF15+C+Q13):
 pp,K=rescale_eta_v0(p);pp=pp.compose(*sub)
 if not pp:continue
 mon=pp.term_content().monoms()[0];a,b=int(mon[-2]),int(mon[-1]);pp=pp//(g[-2]**a*g[-1]**b);lc=pp.leading_coefficient();pp=pp/lc
 if str(pp)in seen:continue
 seen.add(str(pp));_,rr=divmod(pp.compose(*modelzero),Q);assert not rr;polys.append(pp);descriptors.append({'index':i,'eta_v0_scaling_power':K,'xi_power_removed':a,'eta_power_removed':b,'rational_leading_divisor':str(lc)})
PP,pk=rescale_eta_v0(nn['SS']);P=PP.compose(*sub);mon=P.term_content().monoms()[0];P=P//(g[-2]**mon[-2]*g[-1]**mon[-1]);P=P/P.leading_coefficient()
def ser(p):
 return '+'.join('('+str(c)+')'+''.join('*'+str(g[j])+('^'+str(int(e))if e!=1 else'')for j,e in enumerate(m)if e)for m,c in p.to_dict().items())or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';result=[]
for label,field,budget in [('GFpoint','32003',20),('QQgeneric','(0,xi,eta)',60)]:
 ps=polys;pp=P
 if label=='GFpoint':sp=list(g);sp[-2]=ctx.constant(3);sp[-1]=ctx.constant(5);ps=[p.compose(*sp)for p in ps];pp=pp.compose(*sp)
 script='ring R='+field+',(hh,v0,v2,v5,v6,v10,v9),dp;short=0;option(redSB);ideal J='+','.join(ser(p)for p in ps)+',hh*('+ser(pp)+')-1;print("CONDITIONAL5_INPUT_READY");ideal G=slimgb(J);print("CONDITIONAL5_GB_COMPLETE");print("GB_SIZE "+string(ncols(G)));print("GB_DIM "+string(dim(G)));if(dim(G)==0){print("GB_VDIM "+string(vdim(G)));}print(G);quit;\n';path=Path('work/3186_cond5_'+label+'.sing');path.write_text(script)
 try:
  rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=budget);Path('work/3186_cond5_'+label+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());rec={'label':label,'status':'COMPLETED','GB_info':[l for l in rr.stdout.splitlines()if l.startswith('GB_')]}
 except subprocess.TimeoutExpired as exc:Path('work/3186_cond5_'+label+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT\n');rec={'label':label,'status':'TIMEOUT_NO_CONCLUSION'}
 result.append(rec);print('CONDITIONAL5_RESULT',rec,time.monotonic()-start,flush=True);Path('work/3186_conditional_five_planes.json').write_text(json.dumps({'status':'CONDITIONAL_FIVE_PLANES_EXPLORATION_NOT_GLOBAL_NECESSITY','generators':len(polys),'parameter_source_descriptors':descriptors,'results':result,'seconds':time.monotonic()-start},indent=2)+'\n')
 if label=='GFpoint'and rec['status']!='COMPLETED':break
