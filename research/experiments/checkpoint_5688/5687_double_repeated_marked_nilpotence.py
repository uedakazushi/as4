from pathlib import Path
exec(Path('work/5685_double_repeated_marked_original_Phi.py').read_text().split('P=pf(tuple(range(6)))')[0])
P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];B=(R**3+1)*s-R**3;D=3*R**3+1;a=t*t-4;L=t*f+2*R*s;W=phis[0]+phis[12]
assert P==-(R**3+1)*a*L*B*B/(R**4*D*D)
assert B*P==2*R*R*D*W
assert P**3+4*(R**3+1)*a*L*W*W==zero
enc=lambda v:{'n':str(v.real),'d':str(v.den)}
report={'status':'PASS_EXACT_UNIFORM_REPEATED_MARKED_P_CUBED_NILPOTENCE_NOT_FULL_ORIGINAL_EXHAUSTION','parameterization':{'x':'r²+2/r','y':'2r+r^-2','h':'r'},'domain':'r!=0 and3r³+1!=0; s,f,t arbitrary; cancelled polynomial extension includes xy-t²+1=0 and r³+1=0','B':'(r³+1)s-r³','L':'tf+2rs','D':'3r³+1','P_factorization':'-(r³+1)(t²-4)L B²/(r4 D²)','BP_identity':'BP=2r²D(Phi67+Phi9,10)','cubic_nilpotence':'P³+4(r³+1)(t²-4)L(Phi67+Phi9,10)²=0','V':list(map(enc,V)),'P':enc(P),'Phi':list(map(enc,phis)),'all_three_native_rational_identities_verified':True,'scope':'Only literal marked repeated-root chart, not full double-root/discriminant candidate exhaustion','seconds':time.monotonic()-st};Path('work/5687_double_repeated_marked_nilpotence.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
