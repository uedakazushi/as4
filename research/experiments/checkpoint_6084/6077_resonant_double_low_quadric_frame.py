from pathlib import Path
import json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));Z=pc.constant(0);A0=json.load(open('work/6017_quadric_monomial_rows.json'));A=[[fmpq_mpoly(c,pc)for c in row]for row in A0['source_quadrics_parameter_rows']];N=[[fmpq_mpoly(c,pc)for c in row]for row in json.load(open('work/6026_exact_quadric_annihilator_verified.json'))['annihilator_coefficient_columns']];short=json.load(open('work/6029_saturated_integer_low_degree_quadric_frame.json'));B=[[fmpq_mpoly(c,pc)for c in row]for row in short['quadric_coefficient_columns']];wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));fresh=json.load(open('work/5889_double_surface_conditional_model.json'));where={tuple(m):i for i,m in enumerate(A0['monomials'])}
for q,row in zip(fresh['quadrics'],A):
 groups=[{}for _ in range(45)]
 for ex,c in fmpq_mpoly(q,wc).to_dict().items():groups[where[tuple(map(int,ex[:9]))]][tuple(map(int,ex[9:]))]=c
 assert all(pc.from_dict(d)==p for d,p in zip(groups,row))
for n in N:
 for b in A+B:assert not sum((x*y for x,y in zip(n,b)),Z)
prime=1009;k=8;t=81*pow(8,-1,prime)%prime

def ev(p):
 value=0
 for ex,c in p.to_dict().items():value+=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(k,int(ex[0]),prime)*pow(t,int(ex[1]),prime)
 return value%prime
ranks=[nmod_mat([[ev(p)for p in row]for row in M],prime).rank()for M in[A,N,B]];assert ranks==[15,30,15],ranks
nc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',));K=nc.gen(9);zero=nc.constant(0);new=[]
for text in short['quadrics']:
 p=fmpq_mpoly(text,wc);M=max(int(ex[10])for ex in p.to_dict());v=zero
 for ex,c in p.to_dict().items():v+=nc.from_dict({tuple(map(int,ex[:9]))+(0,):c})*K**(int(ex[9])+M-int(ex[10]))*(K+1)**(2*int(ex[10]))
 clear=math.lcm(*(int(c.denominator)for c in v.to_dict().values()));v*=clear;content=math.gcd(*(abs(int(c))for c in v.to_dict().values()));new.append(v/content)
base=json.load(open('work/6075_resonant_double_curve_model.json'));base['quadrics']=list(map(str,new));base['quadric_frame_proof']={'all_fresh_original45_components_checked':675,'all_native_A_N_and_B_N_products':900,'ranks_A_N_B_at_curve_point':ranks,'prime':prime,'point':[k,t],'conclusion':'OriginalA and shortB both rank15 subspaces of kernelN(rank30) over QQ(k) on tau=(k+1)^2/k. All900 identities polynomialnative, positivecurvepoint gives ranks; hence samequadricideal overcurvefunctionfield.'};Path('work/6077_resonant_double_low_frame_model.json').write_text(json.dumps(base,indent=2)+'\n')
for prime in[1009,0]:
 text='ring R=('+str(prime)+',k),(zz,'+','.join('w'+str(i)for i in range(9))+'),dp;\noption(redSB);\nideal I='+',\n'.join(base['quadrics']+base['original_Pf33'])+',\n1-zz*('+base['P']+');\nideal G=slimgb(I);\nprint("RESONANT_LOW_SIZE");size(G);\nG;\nquit;\n';Path('work/6077_resonant_double_low_frame_'+str(prime)+'.sing').write_text(text)
print('PASS_EXACT_CURVE_LOW_FRAME_EQUIVALENCE_NATIVE900_AND_POSITIVE_RANKS',ranks,'Qterms',[len(q)for q in new],'seconds',time.monotonic()-start,flush=True)
