from pathlib import Path
src=Path('work/2411_binary_T7_finite_flags.py').read_text();src=src.replace('s.I,s.sqrt(2),s.sqrt(3),s.sqrt(7)','s.I,s.sqrt(2),s.sqrt(3),s.sqrt(5)').replace('K.from_sympy(s.sqrt(7))','K.from_sympy(s.sqrt(2)*(3+s.I)/2)').replace('K.from_sympy(s.sqrt(3))','K.from_sympy(s.sqrt(6)*(1+s.I)/2)').replace('s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(7)','s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(5)')
i=src.index('for label,eta,rr,expectedmu in');end=src.index(' def e4(c):',i);src=src[:i]+'''for sigma in [1,-1]:
 label='T_imag_plus'if sigma==1 else'T_imag_minus';tt=K.from_sympy(s.sqrt(2)*(3+sigma*s.I)/2);delta=K.from_sympy(s.sqrt(6)*(1+sigma*s.I)/2);eta=K.from_sympy(3*s.sqrt(2)*(1+3*sigma*s.I)/2);rr=K.from_sympy(s.sqrt(15)*(4-7*sigma*s.I)/65);T=tt*tt;A=T*T-25*T+36;B=T*T-23*T+40;expectedmu=(-tt*B+6*eta)/(4*A);memo.clear();powers={0:K.one}
'''+src[end:]
src=src.replace('range(5953,9000)','range(9000,18000)').replace('prime=168*n+1','prime=120*n+1').replace('m7=int(s.sqrt_mod(7,prime,all_roots=True)[0])','m5=int(s.sqrt_mod(5,prime,all_roots=True)[0])').replace('im+m2+m3+m7','im+m2+m3+m5').replace('[prime,im,m2,m3,m7,theta,tm]','[prime,im,m2,m3,m5,theta,tm]')
i=src.index(" results.append({'case'");src=src[:i]+''' results.append({'case':label,'T_imag_sign':sigma,'status':'PASS','eta':str(K.to_sympy(eta)),'r':str(K.to_sympy(rr)),'auxiliary_discriminant_zero':collapsed,'point_period':distinct,'filtration':fil,'nonzero_pivot_norms':197,'embedding':embedding});Path('work/2448_binary_L0_good_finite_flags.json').write_text(json.dumps({'scope':'ExactgoodrclosedL0flags;othereta r0P0branchcoveragepending','results':results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\\n');print('PASS L0_GOOD_FINITE_KOSZUL_FLAG',label,'POINT_PERIOD',distinct,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_L0_GOOD_FINITE_KOSZUL_FLAGS',time.monotonic()-start,flush=True)
'''
src=src.replace('T7','L0_GOOD')
Path('work/2448_binary_L0_good_finite_flags.py').write_text(src)
