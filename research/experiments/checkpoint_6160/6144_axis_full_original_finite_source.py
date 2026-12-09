from pathlib import Path
import json,gzip,itertools,functools,time,math
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,nmod_mpoly_ctx,nmod_mat
start=time.monotonic();prime=1019;r=pow(prime-2,pow(3,-1,prime-1),prime);tau=(-pow(2,-1,prime))%prime;T=int(S.sqrt_mod(tau,prime));x=0;y=3*r*pow(2,-1,prime)%prime;assert pow(r,3,prime)==prime-2 and T*T%prime==tau
family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));a,b=lit['V_x_powers'],lit['V_t_powers'];weights=[pow(r,-int(aa),prime)*pow(T,int(bb),prime)%prime for aa,bb in zip(a,b)]
gf=nmod_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)),prime);Z=gf.gens();zero=gf.constant(0);one=gf.constant(1);params=fmpq_mpoly_ctx.get(('x','y','t'));old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'))
def modq(q):return int(q.numerator)*pow(int(q.denominator)%prime,-1,prime)%prime
def value(text):
 p=fmpq_mpoly(text,params);return sum(modq(c)*pow(x,int(e[0]),prime)*pow(y,int(e[1]),prime)*pow(T,int(e[2]),prime)for e,c in p.to_dict().items())%prime
C=[[zero for _ in range(12)]for _ in range(12)]
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=sum((value(c)*weights[h]*Z[h]for h,c in enumerate(row)),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
def restrict_original(text):
 p=fmpq_mpoly(text,old);d={}
 for ex,c in p.to_dict().items():
  co=modq(c)*pow(x,int(ex[12]),prime)*pow(y,int(ex[13]),prime)*pow(T,int(ex[14]),prime)%prime
  for w,e in zip(weights,ex[:12]):co=co*pow(w,int(e),prime)%prime
  key=tuple(map(int,ex[:12]));d[key]=(d.get(key,0)+co)%prime
 return gf.from_dict(d)
Q=[restrict_original(t)for t in qd['known_six_quadrics']+[z['quadric']for z in qd['records']]+[qd['reflected_quadric']]];allix=list(itertools.combinations(range(12),8));Phi=[pf(ix)for ix in allix];P=pf(tuple(range(6)));assert P
known=json.load(open('work/6141_axis_xzero_fibre.json'));plain=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)))
def to_gf(t):return gf.from_dict({tuple(map(int,e)):modq(c)for e,c in fmpq_mpoly(t,plain).to_dict().items()})
def proportional(p,q):
 if not p or not q:return p==q
 e=next(iter(p.to_dict()));cc=int(p.to_dict()[e]);dd=int(q.to_dict().get(e,0));assert dd
 assert p==q*(cc*pow(dd,-1,prime)%prime),'ORIGINAL_R_DESCENT_FINITE_GAUGE_MISMATCH'
for p,t in zip(Q,known['quadrics']):proportional(p,to_gf(t))
proportional(P,to_gf(known['P']));spec=json.load(open('work/5875_double_surface_extra_Pf_selection.json'));selected=[tuple(range(6))+tuple(ij)for ij in itertools.combinations(range(6,12),2)]+[tuple(ix)for ix in spec['extra_Pf_subsets']]
for ix,t in zip(selected,known['original_Pf33']):proportional(pf(ix),to_gf(t))
print('PASS_FIXED_ORIGINAL_N_C_Q15_P_PF33_VS_UNCONDITIONAL_R_DESCENT','seconds',time.monotonic()-start,flush=True)
source=[q*Z[i]*Z[j]for q in Q for i in range(12)for j in range(i,12)]+Phi;pc=fmpq_mpoly_ctx.get(('k','tau'));plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];targets=[]
for j,row in enumerate(plane):
 if j in [4,5,11]:continue
 co=[modq(fmpq_mpoly(t['n'],pc)(-2,fmpq(-1,2))/fmpq_mpoly(t['d'],pc)(-2,fmpq(-1,2)))for t in row]
 targets.append(P*(Z[j]-sum((c*Z[h]for c,h in zip(co,[4,5,11])),zero)))
cols=[{tuple(map(int,e)):int(c)for e,c in p.to_dict().items()}for p in source+targets];rows=sorted(set().union(*(set(c)for c in cols)));V=[[c.get(e,0)for e in rows]for c in cols];sr=nmod_mat(V[:1665],prime).rank();ar=nmod_mat(V,prime).rank()
text='ring R='+str(prime)+',(zz,'+','.join('z'+str(i)for i in range(12))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in Q+Phi if p)+',\n1-zz*('+str(P)+');\nideal G=slimgb(I);\nprint("FULL_AXIS_ORIGINAL_495_SIZE");size(G);\nG;\nquit;\n';Path('work/6144_full_axis_original_495.sing').write_text(text)
report={'status':'FINITE_PRIME_FULL_ORIGINAL_AXIS_495_SOURCE_GAUGE_AND_PLANE_MEMBERSHIP_CONTROL_ONLY','prime':prime,'r':r,'T':T,'x':x,'y':y,'k':prime-2,'tau':tau,'source_count':1665,'all_rows':len(rows),'source_rank':sr,'source_plus_all9_P_plane_rank':ar,'all15Q_P_and33Pf_proportional_to_independent_r_descent':True,'all495_originalPf8_built_from_fixed_original_C':True,'scope':'GFpilotonly; originalglobalN evaluatedFIRST, all495Pf8 constructednativelyinfinitefield, fullunconditional12rdescframe/noLassumed. Nochar0membership/ASclassificationinferred.','seconds':time.monotonic()-start}
Path('work/6144_full_axis_original_source_control.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
