from pathlib import Path
src=Path('work/2460_binary_K0_Laurent_flag_probe.py').read_text().replace('2460_binary_K0_Laurent_flag_probe','2474_binary_A0_Laurent_flag_probe').replace('p=2081;PREC=20','p=2417;PREC=28').replace('[(1971,591),(1971,1490),(110,10),(110,2071)]','[(1,892),(1,1525),(0,1037),(0,1380)]');i=src.index(' tp=1175;');end=src.index(' def poly(terms):',i);src=src[:i]+''' tp=1615;im=int(s.sqrt_mod(-1,p,all_roots=True)[0]);ts=L({0:tp,2:1});T=ts*ts;A=T*T-25*T+36;B=T*T-23*T+40;C=(T-1)*(T*T-20*T+28);etap=tp*((tp*tp)**2-23*tp*tp+40)*pow(6,-1,p)%p;eta=((T-4)*(4*T-7)).sqrt(etap if ep else -etap%p);mu=(-ts*B+6*eta)/(4*A);d=L(1)if ep else 1/mu
 if ep:rr=(((T-4)**3/4-4*(T-4)*(T-8)*mu*mu)/B).sqrt(rp)
 else:rr=(((T-4)**3*d*d/4-4*(T-4)*(T-8))/B).sqrt(rp)/d
 delta=(T-4).sqrt();memo={}
'''+src[end:];src=src.replace("if not mapF(ns['f']).constant():", "if not(d**3*mapF(ns['f'])).constant():").replace("points=[[e16(co)for co in row]for row in pd['points']]", "points=[[e16(co)*d**w for co,w in zip(row,[0,-1,2,1])]for row in pd['points']]")
src=src.replace("ff=mapF(ns['f']).constant();zz=", "ff=(d**3*mapF(ns['f'])).constant();zz=")
old="vv[1]=(1-rp)*pow(4,-1,p)%p;vv[2]=(-(tp*tp-6)*(mu+ts/4)).constant();vv[8]=(1+3*rp)*pow(8,-1,p)%p;vv[9]=mu.constant();";new="vv[1]=((1 if ep else 0)-rp)*pow(4,-1,p)%p;vv[2]=(-(tp*tp-6)*(mu+ts/4)).constant()if ep else -(tp*tp-6)%p;vv[8]=((1 if ep else 0)+3*rp)*pow(8,-1,p)%p;vv[9]=mu.constant()if ep else 1;";assert old in src;src=src.replace(old,new)
src=src.replace("vv[j]=mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z'])).constant()*", "vv[j]=(d*d*mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))).constant()*");src=src.replace('K0','A0');Path('work/2474_binary_A0_Laurent_flag_probe.py').write_text(src)
