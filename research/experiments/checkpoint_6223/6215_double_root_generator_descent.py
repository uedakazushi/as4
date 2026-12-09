from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('r','T'));r,T=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0);k=r**3;g=[0,2,2,1];p=[2,1,3,3,2,4,2,2,1,4,3,3];f=[5,1,0,3,2,4,5,2,1,1,0,3];alpha=[2*j%3 for j in f];beta=[j%2 for j in f]
def frame(xr2,yr2,kr2,unit):
 # S6 multiplied by "unit"; xr2/yr2/kr2 are coefficient-times-unit.
 A=[[zero]*6 for _ in range(16)]
 entries=[[(1,unit/2),(4,unit/2)],[(3,unit/2),(12,unit/2)],[(7,unit/2),(13,unit/2),(0,-kr2)],[(11,unit/2),(14,unit/2)],[(15,unit),(2,-unit/2),(8,-unit/2)],[(5,unit),(10,unit),(0,xr2),(2,yr2/2),(8,yr2/2),(6,T*unit/2),(9,T*unit/2)]]
 for j,es in enumerate(entries):
  for w,c in es:A[w][j]=c
 return A
old_r2=frame(r**4+2*r,2*r**3+1,r*r,r*r);new=frame(k*(k+2),2*k+1,k,one);checks=0
for w in range(16):
 G=g[w//4]+g[w%4]
 for j in range(6):
  assert r**(4-G)*old_r2[w][j]==r**(6-p[j])*new[w][j],('GENERATOR_DESCENT_SYMMETRIC_ENTRY',w,j)
  checks+=1
alt=0
for j,(a,b)in enumerate(itertools.combinations(range(4),2)):
 for w in range(16):
  c=int(w==4*a+b)-int(w==4*b+a);G=g[w//4]+g[w%4];assert r**(6-G)*c==r**(6-p[j+6])*c;alt+=1
assert all((pp+aa)%3==0 for pp,aa in zip(p,alpha));qk=[-(pp+aa)//3 for pp,aa in zip(p,alpha)]
assert sum(p[:6])==15
out={'status':'PASS_EXACT_ALL_DOUBLE_ROOT_COEFFICIENTS_GENERATOR_DESCENT_REMOVES_CUBE_ROOT_FROM_GROWTH_MODEL','generator_map':'old(a,b,c,d)=(a,r^-2*b,r^-2*c,r^-1*d)','generator_r_exponents':[0,-2,-2,-1],'new_symmetric_frame':['ab','ad','bd-k*aa','cd','dd-ac','bb+cc+k*(k+2)*aa+(2*k+1)*ac+T*bc'],'old12_frame_unit_scales_r_powers':[-v for v in p],'all96_symmetric_and96_alternating_entries_checked':[checks,alt],'Cprime_to_normalized_C_diagonal_k_powers':qk,'Cprime_to_normalized_C_diagonal_T_powers':beta,'Cprime_to_normalized_C_formula':'Cnormalized=diag(k^qk_i*T^beta_i)*Cprime*diag(k^qk_i*T^beta_i); ifCprimealsoscaledk^M thennormalizedCalsoscaledbyk^M,stillunit','all_coefficients_after_descent_in_QQ_k_T_except_constant_Nak_i':True,'scope':'ExactGLgeneratorchange forALLrunit,k=r³,Tunit; newframe dependsk,T only. SkewC congruence withunitdiagonal transportsselectedP/rankandrelationwordgrowth. BothNaks commute diagonal; no cube-rootfield extension needed to compute growth. Requires freshoriginalCprime source/candidatepointbinding separately.','seconds':time.monotonic()-st}
out['selected_original_six_symmetric_P_scale']='k^-5'
out['generator_change_polynomial_identity_covers_all_T_including_zero']=True
Path('work/6215_double_root_generator_descent.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
