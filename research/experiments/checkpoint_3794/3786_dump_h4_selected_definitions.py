from pathlib import Path
base=Path('work/3773_hcube4_closed_filtration.py').read_text();needle="exec(compile(s,'h4_point_filtration_functions','exec'))"
code=''' from sympy.polys.rings import ring
 from sympy.polys.groebnertools import groebner
 PR,kb,kc=ring('kb,kc',K);orig=[PR.from_dict({m:v.a for m,v in p.items()})for p in polys];assert all(not v.b for p in polys for v in p.values());GB=groebner(orig,PR,method='buchberger');uni=next(pp for pp in GB if all(m[0]==0 for m in pp.to_dict()));ff=uni.factor_list()[1];candidates=[]
 for pp,e in ff:
  assert max(sum(m)for m in pp.to_dict())==1
  co=pp.to_dict();candidates.append((-co.get((0,0),K.zero)/co[(0,1)],e))
 c0,multiplicity=candidates[POINT_INDEX];print('H4_SELECT_C_ROOT',POINT_INDEX,'multiplicity',multiplicity,flush=True);BP,vb=ring('vb',K);gb=BP.zero
 for pp in orig:
  pol=BP.zero
  for m,c in pp.to_dict().items():pol+=BP(c*c0**m[1])*vb**m[0]
  if pol:gb=pol if not gb else gb.gcd(pol)
 gb=gb.monic();degree=gb.degree();assert degree in [1,2];print('H4_SELECTED_B_DEGREE',degree,flush=True)
 G={m[0]:lift(c)for m,c in gb.to_dict().items()};ell0=lift(c0);ell1=F.zero;swapped=False
 if degree==2:
  bq,cq=G.get(1,F.zero),G.get(0,F.zero);Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
 else:Q=NativeQuadraticFunctionField(F,F.one)
 def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
 bb=(-lq(bq)+Q.generator)/2 if degree==2 else-lq(G.get(0,F.zero))
 cc=lq(lift(c0));psi=[Q.one,bb,cc,lq(rho)]if chart=='a1'else[Q.zero,bb,cc,Q.one]
'''
base=base.replace('_,rank=nmod_mat([[sample(c)for c in row]for row in MM],prime).rref();assert rank==3',"_,rank=nmod_mat([[sample(c)for c in row]for row in MM],prime).rref();print('H4_POINT_KERNEL_RANK',number,rank,flush=True);assert rank==3")
insert='start=s.index(" line=next(p for p in basis");end=s.index(" for p in polys:\\n  # polys were swapped",start);s=s[:start]+"\\n"+'+repr(code)+'+s[end:]\n'
assert needle in base;base=base.replace(needle,insert+"Path('work/3786_h4_selected_definitions.py').write_text(s)\n"+needle);Path('work/3782_hcube4_choose_point_base.py').write_text(base)
p=Path('work/3774_hcube4_split_f_filtration.py').read_text().replace('work/3773_hcube4_closed_filtration.py','work/3782_hcube4_choose_point_base.py');POINT_INDEX=int(__import__('sys').argv[1]);exec(compile(p,'h4_selected_point_driver','exec'))
