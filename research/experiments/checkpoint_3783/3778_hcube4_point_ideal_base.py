from pathlib import Path
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_projective_boundary_degree2_open.py').read_text();s=s[:s.index('st=time.monotonic()')]
s=s.replace('assert S.expand(K.ext.as_expr()-alpha-S.I)==0','assert S.expand(K.ext.as_expr()-alpha-S.I-S.sqrt(2))==0')
s=s.replace('nmod_poly([9,0,0,36,0,0,36,0,0,8],prime).roots()','nmod_poly([-4,0,0,1],prime).roots()')
s=s.replace('prime=int(trial);imod=', 'prime=int(trial);rt2s=S.sqrt_mod(2,prime,all_roots=True)\n  if not rt2s:continue\n  rt2=int(rt2s[0]);imod=')
s=s.replace('theta_mod=(hm+imod)%prime','theta_mod=(hm+imod+rt2)%prime')
s=s.replace('line=next(p for p in basis if all(sum(m)<=1 for m in p)and(p.get((1,0))or p.get((0,1))));swapped=False',"from sympy.polys.rings import ring\n PR,bb,cc=ring('bb,cc',K);orig=[PR.from_dict({m:v.a for m,v in p.items()})for p in polys];assert all(not v.b for p in polys for v in p.values());gg=PR.zero\n for pp in orig:gg=pp if not gg else gg.gcd(pp)\n print('HCUBE4_POINT_COMMON_FACTOR',gg,flush=True)\n from sympy.polys.groebnertools import groebner\n GB=groebner(orig,PR,method='buchberger');print('HCUBE4_POINT_GB_COUNT',len(GB),flush=True)\n for pp in GB:\n  print('HCUBE4_POINT_GB_TERMS',len(pp.to_dict()),'degree',max(sum(m)for m in pp.to_dict()),'support',sorted(pp.to_dict()),flush=True)\n uni=next(pp for pp in GB if all(m[0]==0 for m in pp.to_dict()));ff=uni.factor_list();print('HCUBE4_UNIVARIATE_FACTOR_DEGREES',[(max(sum(m)for m in pp.to_dict()),e)for pp,e in ff[1]],flush=True)\n Path('work/3778_hcube4_point_ideal.json').write_text(json.dumps({'gcd':str(gg),'gb':[str(pp)for pp in GB],'rho':str(rho),'chart':chart,'row_rank':len(piv)},indent=2)+'\\n')\n return")
exec(compile(s,'h4_point_filtration_functions','exec'))
b=Path('work/3756_projective_A9_candidates.py').read_text();b=b[b.index('st=time.monotonic()'):b.index("Path('work/3756")]
b=b.replace("A9=8*h**9+36*h**6+36*h**3+9;alpha=S.CRootOf(A9,0);K=S.QQ.algebraic_field(S.I,alpha)","alpha=S.real_root(4,3);K=S.QQ.algebraic_field(S.I,alpha,S.sqrt(2))")
b=b.replace("for kind in['finite','infinity']:","for kind in['h_cube4']:")
start=b.index(" sv=-(4*z+");end=b.index('\n gamma=',start)
b=b[:start]+" sv=(-K.convert(143)+K.convert(18)*ii*K.from_sympy(S.sqrt(2)))/K.convert(1241);rv=K.one"+b[end:]
b=b.replace("records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True)","records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True);analyze_model(kind,F,V,C,K)")
exec(compile(b,'h4_actual_closed_model','exec'))
Path('work/3773_hcube4_closed_filtration.json').write_text(json.dumps({'status':'PASS_HCUBE4_CLOSED_KOSZUL_MODEL','proofs':proofs},indent=2)+'\n')
