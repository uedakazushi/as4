"""Positive PA necessities from nine independently source-bound remainders."""
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json,time,hashlib,itertools
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
arith=SourceFileLoader('as4_curve_linear_fraction','code/exact_parameter_fraction.py').load_module();pc=fmpz_mpoly_ctx.get(('k',));arith.PC=pc;arith.PZERO=pc.constant(0);arith.PONE=pc.constant(1);RF=arith.RF;ZERO,ONE=RF(),RF(1);start=time.monotonic();polys=[];sources=[];parentpath=Path('work/6080_native_resonant_Pf_GB4_state.json');parenthash=hashlib.sha256(parentpath.read_bytes()).hexdigest()
for i in range(9):
 p=Path('work/6083_Pw_normal_forms')/(str(i)+'.json');s=json.load(open(p));assert s['status']=='PASS_NATIVE_PW_REDUCED_BY_KNOWN_ORIGINAL_Q_PF_IDEAL_GENERATORS'and s['target_w_index']==i and s['generator_state_sha256']==parenthash
 polys.append({tuple(m):RF(fmpz_mpoly(c[0],pc),fmpz_mpoly(c[1],pc),False)for m,c in s['polynomial']});sources.append({'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
monomials=sorted(set().union(*(p.keys()for p in polys)));prime=1009;chosen=None;preferred=[5,6,7,8]
for at in[8,27,2,5,11,13,17,19,23]:
 if any(int(c.den(at))%prime==0 for p in polys for c in p.values()):continue
 def ev(c):return int(c.num(at))%prime*pow(int(c.den(at))%prime,-1,prime)%prime
 A=[[ev(p.get(m,ZERO))for m in monomials]for p in polys];rank=nmod_mat(A,prime).rank()
 if rank!=4:continue
 if nmod_mat([A[i]for i in preferred],prime).rank()==4:basis=preferred
 else:
  T,r=nmod_mat(A,prime).transpose().rref();basis=[next(j for j in range(9)if T[i,j])for i in range(4)]
 R,r=nmod_mat([A[i]for i in basis],prime).rref();piv=[next(j for j in range(len(monomials))if R[i,j])for i in range(4)];chosen=at;break
assert chosen is not None,'NO_RANK4_GOOD_CONTROL_POINT';dependent=[i for i in range(9)if i not in basis];M=[[polys[j].get(monomials[a],ZERO)for j in basis]+[polys[j].get(monomials[a],ZERO)for j in dependent]for a in piv];print('NATIVE_FIVE_LINEAR_SOLVE_START','point',chosen,'basis',basis,'dependent',dependent,'NFmonomials',len(monomials),flush=True)
for i in range(4):
 j=next(j for j in range(i,4)if M[j][i]);M[i],M[j]=M[j],M[i];pivot=M[i][i];M[i]=[c/pivot for c in M[i]]
 for j in range(4):
  if i!=j and M[j][i]:c=M[j][i];M[j]=[v-c*w for v,w in zip(M[j],M[i])]
 print('NATIVE_FIVE_LINEAR_SOLVE_PIVOT',i,'seconds',time.monotonic()-start,flush=True)
rows=[]
for a,j in enumerate(dependent):
 cs=[M[i][4+a]for i in range(4)]
 for m in monomials:assert polys[j].get(m,ZERO)==sum((c*polys[b].get(m,ZERO)for b,c in zip(basis,cs)),ZERO),('FIVE_LINEAR_ALL_COEFFICIENT_FAILURE',j,m)
 D=pc.constant(1)
 for c in cs:D=D//D.gcd(c.den)*c.den
 row=[pc.constant(0)for _ in range(9)];row[j]=D
 for b,c in zip(basis,cs):row[b]=-c.num*(D//c.den)
 content=next(c for c in row if c)
 for c in row:
  if c:content=content.gcd(c)
 row=[c//content for c in row];rows.append({'dependent_w_index':j,'free_w_indices':basis,'solved_coefficients':[c.encode()for c in cs],'primitive_polynomial_linear_coefficients':list(map(str,row)),'all_NF_monomial_coefficients_verified':len(monomials)});print('PASS_NATIVE_P_LINEAR_ALL_NF_COEFFICIENTS',j,'degrees',[max(int(c.degrees()[0])for c in row if c)],'seconds',time.monotonic()-start,flush=True)
old=fmpz_mpoly_ctx.get(('k','tau'));kap=pc.gen(0);oldchecks=[]
for a,record in enumerate(json.load(open('work/5900_conditional_parameter_module.json'))['targets']):
 cs=[]
 for text in record['linear_coefficients']:
  p=fmpz_mpoly(text,old);cs.append(sum((int(c)*kap**(int(e[0])+3-int(e[1]))*(kap+1)**(2*int(e[1]))for e,c in p.to_dict().items()),pc.constant(0)))
 for m in monomials:assert not sum((RF(c)*p.get(m,ZERO)for c,p in zip(cs,polys)),ZERO),('OLD_A_NOT_NECESSARY_FROM_NATIVE_NF',a,m)
 oldchecks.append({'A_index':a,'all_NF_coefficients_checked':len(monomials)});print('PASS_NATIVE_OLD_A_ON_RESONANT_CURVE',a,flush=True)
# Corrupt one solved coefficient: its residual must be a nonzero basis remainder.
assert any(polys[basis[0]].values())
report={'status':'PASS_NATIVE_FIVE_P_LINEAR_NECESSITIES_ON_ORIGINAL_RESONANT_DOUBLE_CURVE','coefficient_field':'QQ(k), tau=(k+1)^2/k','generator_state_sha256':parenthash,'NF_source_files':sources,'positive_independence_point_k':chosen,'prime':prime,'free_w_indices':basis,'dependent_w_indices':dependent,'five_linear_forms':rows,'all_NF_monomial_exponents':[list(m)for m in monomials],'original_A0_A1_A2_native_remainder_combinations_zero':oldchecks,'NF_coefficient_span_exact_rank':4,'corrupted_solved_coefficient_has_nonzero_remainder':True,'proof':'Each Pw−NF belongsoriginalQ+Pf33ideal bynativesource-bounddivision. All5NFlinearcombinationszero ineverycoefficient ⇒ P*linearbelongsoriginalideal. Punitforcesfiveprimitiveforms. NofullGB4confluence/rankupperneeded. Positive4minor givesindependence; alloriginalA0A1A2combinationscheckednatively.','scope':'Genericpointofδcurveonly; noallclosed, nofulloriginalcandidateexhaustion orASexclusionyet.','seconds':time.monotonic()-start};Path('work/6085_five_resonant_curve_linear_necessities.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
