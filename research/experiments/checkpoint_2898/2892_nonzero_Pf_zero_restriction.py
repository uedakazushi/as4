from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import nmod_mat,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();prime=1009;xx,ee=2,3;mons=[]
for ix in itertools.combinations_with_replacement(range(12),4):
 m=[0]*12
 for j in ix:m[j]+=1
 mons.append(tuple(m))
col={m:k for k,m in enumerate(mons)};rows=[];zero_rows=[];groups={};relations=[]
for ix,poly in nn['sources']:
 row=[0]*len(mons);zr=[0]*len(mons);terms=poly.to_dict();zdict={m:c for m,c in terms.items()if m[11]==0}
 for m,c in terms.items():
  co=int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,m[-2],prime)*pow(ee,m[-1],prime)%prime;k=col[m[:12]];row[k]=(row[k]+co)%prime
  if not m[11]:zr[k]=(zr[k]+co)%prime
 rows.append(row);zero_rows.append(zr)
 if zdict:
  zpoly=ctx.from_dict(zdict);ep=int(min(m[-1]for m in zdict));primitive=zpoly//g[-1]**ep;lc=primitive.leading_coefficient();primitive=primitive/lc;key=str(primitive)
  if key in groups:
   old_ix,old,old_lc,old_ep=groups[key];combo=lc*g[-1]**ep*old-old_lc*g[-1]**old_ep*poly
   if combo:
    sv=int(min(m[11]for m in combo.to_dict()));assert sv>=1;quotient=combo//g[11]**sv;relations.append({'first_Pf':list(old_ix),'second_Pf':list(ix),'first_coefficient':str(lc),'first_eta_power':ep,'second_coefficient':str(-old_lc),'second_eta_power':old_ep,'u11_valuation':sv,'divided_polynomial':str(quotient)});print('EXACT_ZERO_CHART_PF_PAIR_LIFT',old_ix,ix,'u11power',sv,'terms',len(quotient),flush=True)
  else:groups[key]=(ix,poly,lc,ep)
rf=nmod_mat(rows,prime).rank();rz=nmod_mat(zero_rows,prime).rank();print('NUMERIC_GF_DEGREE4_FULL_VS_ZERO_PF_RANKS',rf,rz,'delta',rf-rz,'EXACT_PAIR_LIFTS',len(relations),time.monotonic()-start,flush=True);Path('work/2892_nonzero_Pf_zero_restriction.json').write_text(json.dumps({'status':'NUMERIC_RANKS_AND_EXACT_PF_PAIR_LIFT_DISCOVERY','full_Pf_rank':rf,'zero_restriction_rank':rz,'exact_eta_unit_pair_lifts':relations,'zero_restriction_primitive_distinct_count':len(groups),'point':[xx,ee],'prime':prime,'seconds':time.monotonic()-start},indent=2)+'\n')
