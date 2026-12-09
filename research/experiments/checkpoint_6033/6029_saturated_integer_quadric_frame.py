from pathlib import Path
import json,itertools,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mat,fmpq_mat,nmod_mat
st=time.monotonic();ka,tb=3,2;ctx=fmpq_mpoly_ctx.get(('k','tau'));zero=ctx.constant(0);cert=json.load(open('work/6026_exact_quadric_annihilator_verified.json'));N=[[fmpq_mpoly(s,ctx)for s in row]for row in cert['annihilator_coefficient_columns']];powers=list(itertools.product(range(ka+1),range(tb+1)));nu=45*len(powers);eq={}
for q,col in enumerate(N):
 coeff=[c for p in col for c in p.to_dict().values()];D=math.lcm(*(int(c.denominator)for c in coeff));G=math.gcd(*(abs(int(c*D))for c in coeff))
 for r,p in enumerate(col):
  for ex,c in p.to_dict().items():
   co=int(c*D)//G
   for t,(a,b)in enumerate(powers):eq.setdefault((q,int(ex[0])+a,int(ex[1])+b),{})[r*len(powers)+t]=co
keys=sorted(eq);prime=1009;trans=[[0]*len(keys)for _ in range(nu)]
for i,key in enumerate(keys):
 for j,c in eq[key].items():trans[j][i]=c%prime
R,rank=nmod_mat(trans,prime).rref();del trans;selected=[next(j for j in range(len(keys))if R[i,j])for i in range(rank)];del R;print('EXACT_BOUNDED_Q_LINEAR_CONSTRAINTS',len(keys),nu,'positive_modular_rank',rank,'seconds',time.monotonic()-st,flush=True);rows=[]
for i in selected:
 row=[0]*nu
 for j,c in eq[keys[i]].items():row[j]=c
 rows.append(row)
E=fmpz_mat(rows);del rows;RR,den,rankQQ=E.rref();assert rankQQ==rank and den;print('EXACT_CONSTANT_COEFFICIENT_RREF_DONE',rankQQ,'denominator_bits',int(den).bit_length(),'seconds',time.monotonic()-st,flush=True);piv=[next(j for j in range(nu)if RR[i,j])for i in range(rank)];free=[j for j in range(nu)if j not in piv];K=[]
for f in free:
 v=[0]*nu;v[f]=int(den)
 for i,p in enumerate(piv):v[p]=-int(RR[i,f])
 g=math.gcd(*v);v=[c//g for c in v];K.append(v)
assert len(K)==nu-rank and nmod_mat([[c%prime for c in row]for row in K],prime).rank()==len(K);print('EXACT_CONSTANT_KERNEL',len(K),'maxbits',max(abs(c).bit_length()for row in K for c in row),'seconds',time.monotonic()-st,flush=True)
KT=fmpz_mat(K).transpose();HH=KT.hnf();dim=len(K);TT=fmpz_mat([[HH[i,j]for j in range(dim)]for i in range(dim)]);SAT=fmpq_mat(KT)*fmpq_mat(TT).inv();assert all(SAT[i,j].denominator==1 for i in range(nu)for j in range(dim));SK=[[int(SAT[j,i])for j in range(nu)]for i in range(dim)];print('SATURATED_INTEGER_KERNEL',dim,'maxbits',max(abs(c).bit_length()for row in SK for c in row),'seconds',time.monotonic()-st,flush=True);LL=fmpz_mat(SK).lll();K=[[int(LL[i,j])for j in range(nu)]for i in range(len(K))];vectors=[];profiles=[]
for v in K:
 vector=[ctx.from_dict({powers[t]:v[r*len(powers)+t]for t in range(len(powers))if v[r*len(powers)+t]})for r in range(45)];g=zero
 for p in vector:g=g.gcd(p)
 assert g;vector=[p//g for p in vector];coeff=[c for p in vector for c in p.to_dict().values()];D=math.lcm(*(int(c.denominator)for c in coeff));G=math.gcd(*(abs(int(c*D))for c in coeff));vector=[p*D/G for p in vector]
 for l in N:assert not sum((a*b for a,b in zip(l,vector)),zero),'FULL_ORIGINAL_CONSTRAINT_REJECTED'
 vectors.append(vector);profiles.append({'degrees':[max(int(p.degrees()[i])for p in vector if p)for i in range(2)],'terms':sum(len(p)for p in vector),'maximum_integer_coefficient_bits':max(abs(int(c)).bit_length()for p in vector for c in p.to_dict().values())})
print('ALL_COMPLETE_Q_ANNIHILATOR_PRODUCTS_PASS',30*len(vectors),'seconds',time.monotonic()-st,flush=True)
def ev(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(e[0]),prime)*pow(9,int(e[1]),prime)for e,c in p.to_dict().items())%prime
order=sorted(range(len(vectors)),key=lambda j:(profiles[j]['degrees'][1],profiles[j]['degrees'][0],profiles[j]['terms'],profiles[j]['maximum_integer_coefficient_bits']));values=[[ev(p)for p in col]for col in vectors];R,fieldrank=nmod_mat([[values[j][r]for j in order]for r in range(45)],prime).rref();assert fieldrank==15;choose=[order[next(j for j in range(len(vectors))if R[i,j])]for i in range(15)];old=json.load(open('work/6017_quadric_monomial_rows.json'));vc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));quadrics=[]
for j in choose:
 dd={}
 for mon,p in zip(old['monomials'],vectors[j]):
  for e,c in p.to_dict().items():dd[tuple(mon)+tuple(e)]=c
 quadrics.append(str(vc.from_dict(dd)))
report={'status':'PASS_EXACT_QQ_LOW_PARAMETER_DEGREE_EQUIVALENT_15_QUADRIC_FRAME','scope':'QQ(k,tau) generic only; originalQspace rank15 equals kerL30. Every newQ annihilated by allL with allcoefficient checks, positive fieldrank15 => same space. Constant kernel rank compressed by positive minor, full products rechecked, no modular upper-rank inference.','parameter_bounds':[ka,tb],'constant_constraint_rows':len(keys),'unknowns':nu,'positive_constant_rank_prime':prime,'constant_rank':rank,'constant_kernel_dimension':len(vectors),'all45_component_quadric_products':30*len(vectors),'selected_kernel_indices':choose,'selected_profiles':[profiles[j]for j in choose],'all_profiles':profiles,'quadrics':quadrics,'quadric_coefficient_columns':[[str(p)for p in vectors[j]]for j in choose],'all_kernel_vectors':[[str(p)for p in col]for col in vectors],'seconds':time.monotonic()-st};Path('work/6029_saturated_integer_low_degree_quadric_frame.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'profiles',report['selected_profiles'],'seconds',report['seconds'],flush=True)
