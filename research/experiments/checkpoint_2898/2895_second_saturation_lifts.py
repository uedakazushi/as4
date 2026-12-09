from pathlib import Path
import json,time,sys,sympy as s
from flint import nmod_mat,fmpq,fmpq_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();from flint import fmpq_mpoly,fmpq_mpoly_ctx
parent=json.loads(Path('work/2894_exact_affine_zero_Pf_lifts.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='lex');g=ctx.gens();parents=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];polys=[];zero=[];factors=[]
for p in parents:
 dd={m:c for m,c in p.to_dict().items()if m[11]==0};z=ctx.from_dict(dd);assert z;ep=int(min(m[-1]for m in dd));z=z//g[-1]**ep;lc=z.leading_coefficient();z=z/lc;polys.append(p);zero.append(z);factors.append((lc,ep))
old_polys=polys;old_zero=zero;old_factors=factors;polys=[];zero=[];factors=[];descriptors=[]
for i,(pp,zz,ff)in enumerate(zip(old_polys,old_zero,old_factors)):
 for a,b in[(0,0),(1,0),(0,1)]:
  mon=g[-2]**a*g[-1]**b;polys.append(pp*mon);zero.append(zz*mon);factors.append(ff);descriptors.append([i,a,b])
mons=sorted(set(m for p in zero for m in p.to_dict()));where={m:j for j,m in enumerate(mons)};prime=1000000007;A=nmod_mat(len(mons),len(zero),prime);dicts=[p.to_dict()for p in zero];inverse={}
for j,dd in enumerate(dicts):
 for m,c in dd.items():
  den=int(c.denominator)
  if den not in inverse:inverse[den]=pow(den,-1,prime)
  A[where[m],j]=int(c.numerator)*inverse[den]%prime
print('EXACT_CONSTANT_ZERO_PF_RELATION_MATRIX',A.nrows(),A.ncols(),time.monotonic()-start,flush=True);RR,rank=A.rref();pivcols=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 pivcols.append(j);j+=1
free=[j for j in range(len(zero))if j not in pivcols];print('GLOBAL_CONSTANT_ZERO_PF_RANK',rank,'nullity',len(free),time.monotonic()-start,flush=True);del RR
AT=A.transpose();del A;TT,r2=AT.rref();assert r2==rank;pivrows=[];j=0
for i in range(rank):
 while not TT[i,j]:j+=1
 pivrows.append(j);j+=1
del AT,TT
AA=fmpq_mat([[dicts[j].get(mons[i],fmpq(0))for j in pivcols]for i in pivrows]);BB=fmpq_mat([[dicts[j].get(mons[i],fmpq(0))for j in free]for i in pivrows]);X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;print('EXACT_QQ_CONSTANT_SYZYGY_SOLVE_READY',time.monotonic()-start,flush=True);maxeta=max(e for c,e in factors);lifts=[];zero_lifts=0
for k,j in enumerate(free):
 coeff={j:fmpq(1)}
 for i,h in enumerate(pivcols):
  if X[i,k]:coeff[h]=-X[i,k]
 answer=sum((co*zero[h]for h,co in coeff.items()),ctx.constant(0));assert not answer
 lift=sum((co/factors[h][0]*g[-1]**(maxeta-factors[h][1])*polys[h]for h,co in coeff.items()),ctx.constant(0))
 if not lift:zero_lifts+=1;continue
 sv=int(min(m[11]for m in lift.to_dict()));assert sv>=1;lift=lift//g[11]**sv;ep=int(min(m[-1]for m in lift.to_dict()));lift=lift//g[-1]**ep;lc=lift.leading_coefficient();lift=lift/lc;lifts.append({'relation_witness':[[int(h),str(co)]for h,co in coeff.items()],'cleared_eta_exponent':maxeta,'u11_valuation':sv,'removed_eta_power':ep,'removed_rational_leading_coefficient':str(lc),'divided_equation':str(lift)});print('EXACT_GLOBAL_ORIGINAL_PF_LINEAR_LIFT',len(lifts),sv,len(lift),time.monotonic()-start,flush=True)
Path('work/2895_second_saturation_lifts.json').write_text(json.dumps({'status':'EXACT_QQ_CONSTANT_RELATIONS_AND_NONZERO_CHART_LIFTS','parent_file':'work/2894_exact_affine_zero_Pf_lifts.json','source_multiplier_descriptors':descriptors,'zero_primitive_normalizations':[[str(c),int(e)]for c,e in factors],'matrix_shape':[len(mons),len(zero)],'exact_QQ_rank':rank,'exact_QQ_nullity':len(free),'identically_zero_full_lifts':zero_lifts,'nonzero_chart_equations':lifts,'seconds':time.monotonic()-start},indent=2)+'\n');print('EXACT_GLOBAL_PF_LIFT_EXTRACTION_PASS',rank,len(lifts),zero_lifts,time.monotonic()-start,flush=True)
