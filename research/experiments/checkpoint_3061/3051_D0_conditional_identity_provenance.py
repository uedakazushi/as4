from pathlib import Path
p=Path('work/3043_D0_conditional_planes.py').read_text();exec(compile(p[:p.index('ss=[')],'conditional_setup','exec'))
unique=[];seen=set();provenance=[]
for i,q in enumerate(subsources):
 if not q or str(q)in seen:continue
 seen.add(str(q));unique.append(q);provenance.append({'source_index':i,'descriptor':descriptors[i]})
log=Path('work/3050_D0_conditional_P_lift.log').read_text().splitlines();parts=[];xi2=g[-2]-2;answer=ctx.constant(0)
for i,line in enumerate(log):
 if not line.startswith('COEFFICIENT_'):continue
 k=int(line.split('_')[-1])-1;ex=s.cancel(s.sympify(log[i+1].replace('^','**'),locals={'xi':xi})*(xi-2));pp=ctx.from_dict({(0,)*12+(int(m[0]),0):fmpq(str(c))for m,c in s.Poly(ex,xi,domain=s.QQ).terms()});answer+=pp*unique[k];parts.append({'conditional_row_1based':k+1,**provenance[k],'cleared_coefficient':str(pp)})
assert answer==xi2*Pc
Path('work/3051_D0_conditional_identity_provenance.json').write_text(json.dumps({'status':'PASS_EXACT_NATIVE_CONDITIONAL_XI_MINUS2_P_IDENTITY','scope':'D0 eta=xi²/4; six ASSUMED modelplanes, S=1. Their necessity is NOT proved. Identity only uses listed originalPf/globalquartic sources after known-unit primitive normalization.','parts':parts,'target':str(xi2*Pc),'plane_substitution':[str(q)for q in subs],'seconds':time.monotonic()-start},indent=2)+'\n');print('CONDITIONAL_IDENTITY_NATIVE_PASS',len(parts),time.monotonic()-start,flush=True)
for part in parts:print(part,flush=True)
