from pathlib import Path
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_projective_boundary_degree2_open.py').read_text();s=s[:s.index('st=time.monotonic()')]
s=s.replace('assert S.expand(K.ext.as_expr()-alpha-S.I)==0','assert S.expand(K.ext.as_expr()-alpha-S.I-S.sqrt(2))==0')
s=s.replace('nmod_poly([9,0,0,36,0,0,36,0,0,8],prime).roots()','nmod_poly([-4,0,0,1],prime).roots()')
s=s.replace('prime=int(trial);imod=', 'prime=int(trial);rt2s=S.sqrt_mod(2,prime,all_roots=True)\n  if not rt2s:continue\n  rt2=int(rt2s[0]);imod=')
s=s.replace('theta_mod=(hm+imod)%prime','theta_mod=(hm+imod+rt2)%prime')
start=s.index(" line=next(p for p in basis");end=s.index(" for p in polys:\n  # polys were swapped",start);s=s[:start]+"\n"+" from sympy.polys.rings import ring\n from sympy.polys.groebnertools import groebner\n PR,kb,kc=ring('kb,kc',K);orig=[PR.from_dict({m:v.a for m,v in p.items()})for p in polys];assert all(not v.b for p in polys for v in p.values());GB=groebner(orig,PR,method='buchberger');uni=next(pp for pp in GB if all(m[0]==0 for m in pp.to_dict()));ff=uni.factor_list()[1];candidates=[]\n for pp,e in ff:\n  assert max(sum(m)for m in pp.to_dict())==1\n  co=pp.to_dict();candidates.append((-co.get((0,0),K.zero)/co[(0,1)],e))\n c0,multiplicity=candidates[POINT_INDEX];print('H4_SELECT_C_ROOT',POINT_INDEX,'multiplicity',multiplicity,flush=True);BP,vb=ring('vb',K);gb=BP.zero\n for pp in orig:\n  pol=BP.zero\n  for m,c in pp.to_dict().items():pol+=BP(c*c0**m[1])*vb**m[0]\n  if pol:gb=pol if not gb else gb.gcd(pol)\n gb=gb.monic();degree=gb.degree();assert degree in [1,2];print('H4_SELECTED_B_DEGREE',degree,flush=True)\n G={m[0]:lift(c)for m,c in gb.to_dict().items()};ell0=lift(c0);ell1=F.zero;swapped=False\n if degree==2:\n  bq,cq=G.get(1,F.zero),G.get(0,F.zero);Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)\n else:Q=NativeQuadraticFunctionField(F,F.one)\n def lq(c):return NativeQuadraticFraction(Q,c,F.zero)\n bb=(-lq(bq)+Q.generator)/2 if degree==2 else-lq(G.get(0,F.zero))\n cc=lq(lift(c0));psi=[Q.one,bb,cc,lq(rho)]if chart=='a1'else[Q.zero,bb,cc,Q.one]\n"+s[end:]
exec(compile(s,'h4_point_filtration_functions','exec'))
b=Path('work/3756_projective_A9_candidates.py').read_text();b=b[b.index('st=time.monotonic()'):b.index("Path('work/3756")]
b=b.replace("A9=8*h**9+36*h**6+36*h**3+9;alpha=S.CRootOf(A9,0);K=S.QQ.algebraic_field(S.I,alpha)","alpha=S.real_root(4,3);K=S.QQ.algebraic_field(S.I,alpha,S.sqrt(2))")
b=b.replace("for kind in['finite','infinity']:","for kind in['h_cube4']:")
start=b.index(" sv=-(4*z+");end=b.index('\n gamma=',start)
b=b[:start]+" sv=(-K.convert(143)+K.convert(18)*ii*K.from_sympy(S.sqrt(2)))/K.convert(1241);rv=K.one"+b[end:]
b=b.replace("records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True)","records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True);analyze_model(kind,F,V,C,K)")
exec(compile(b,'h4_actual_closed_model','exec'))
Path('work/3773_hcube4_closed_filtration.json').write_text(json.dumps({'status':'PASS_HCUBE4_CLOSED_KOSZUL_MODEL','proofs':proofs},indent=2)+'\n')
