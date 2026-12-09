from pathlib import Path
import json,sys,itertools,time,math,functools
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from exact_number_field_polynomial import NumberFieldPolynomial
st=time.monotonic();s=json.load(open('work/6213_tau2_k2_six_candidate_RUR.json'));source=json.load(open('work/6183_k2_tau2_source.json'));descent=json.load(open('work/6215_double_root_generator_descent.json'));assert descent['status']=='PASS_EXACT_ALL_DOUBLE_ROOT_COEFFICIENTS_GENERATOR_DESCENT_REMOVES_CUBE_ROOT_FROM_GROWTH_MODEL'
mod=fmpq_poly([1,0,0,0,1]);nf=NumberFieldPolynomial(mod);z=fmpq_poly([]);one=fmpq_poly([1]);xi=fmpq_poly([0,1]);ii=xi*xi;T=(xi-xi**3)%mod;k=fmpq(2);assert T*T%mod==2*one
roots=[(fmpq(182)+sign*71*ii)/85 for sign in [1,-1]];fac=fmpq_poly(list(map(fmpq,s['outside_factor'])))
def polynomial_value(cs,root):
 out=z
 for c in reversed(cs):out=(out*root+fmpq(c))%mod
 return out
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));Cup=[fmpq_mpoly(t,ctx)for t in source['congruence_C_upper']];Q=[fmpq_mpoly(t,ctx)for t in source['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in source['original_all495_Pf8']];Ppoly=fmpq_mpoly(source['P'],ctx)
def ev(p,vals):
 out=z
 for ex,c in p.to_dict().items():
  v=fmpq_poly([c])
  for a,e in zip(vals,ex):
   if e:v=v*a**int(e)%mod
  out=(out+v)%mod
 return out
def rref(A,n):
 A=[row[:]for row in A];rank=0;piv=[]
 for j in range(n):
  hit=next((i for i in range(rank,len(A))if A[i][j]),None)
  if hit is None:continue
  A[rank],A[hit]=A[hit],A[rank];iv=nf.iv(A[rank][j]);A[rank]=[c*iv%mod for c in A[rank]]
  for i in range(len(A)):
   if i!=rank and A[i][j]:
    c=A[i][j];A[i]=[(v-c*w)%mod for v,w in zip(A[i],A[rank])]
  piv.append(j);rank+=1
  if rank==len(A):break
 return A[:rank],piv
reports=[]
for sign,root in zip([1,-1],roots):
 assert not polynomial_value(s['outside_factor'],root);Z=[polynomial_value(cs,root)for cs in s['original12_polynomials']];assert all(not ev(p,Z)for p in Q+Phi);P=ev(Ppoly,Z);assert P
 q=[k**int(a)*T**int(b)%mod for a,b in zip(descent['Cprime_to_normalized_C_diagonal_k_powers'],descent['Cprime_to_normalized_C_diagonal_T_powers'])];C=[[z]*12 for _ in range(12)]
 for p,(a,b)in zip(Cup,itertools.combinations(range(12),2)):C[a][b]=ev(p,Z)*q[a]*q[b]%mod;C[b][a]=-C[a][b]
 assert len(rref(C,12)[1])==6
 for nak in [1,-1]:
  frame=[[z]*12 for _ in range(16)];entries=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-k*one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,k*(k+2)*one),(2,(2*k+1)*one/2),(8,(2*k+1)*one/2),(6,T/2),(9,T/2)]]
  for j,es in enumerate(entries):
   for at,c in es:frame[at][j]=c
  for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=nak*ii;frame[4*b+a][j+6]=-nak*ii
  rels=[[sum((frame[w][j]*C[j][col]for j in range(12)),z)%mod for w in range(16)]for col in range(6)];rels,piv=rref(rels,16);assert len(piv)==6
  for row in rels:
   D=math.lcm(*(int(c.denominator)for p in row for c in p.coeffs()));g=math.gcd(*(abs(int(c*D))for p in row for c in p.coeffs()));scale=fmpq(D,g)
   for j in range(16):row[j]*=scale
  report={'extra_root_sign':sign,'primitive_root':list(map(str,root.coeffs())),'nakayama_sign':nak,'normalized_original_C_rank':6,'all_original15Q_and495Pf_zero_and_Pnonzero':True,'relations':[[list(map(str,p.coeffs()))for p in row]for row in rels],'dimensions':{}}
  for degree in [3,4]:
   bt=time.monotonic();dim=4**degree;nr=6*(degree-1)*4**(degree-2);A=fmpq_mat(4*nr,4*dim);rownum=0
   for rel in rels:
    for shift in range(degree-1):
     for before in itertools.product(range(4),repeat=shift):
      for after in itertools.product(range(4),repeat=degree-2-shift):
       for ab,c in enumerate(rel):
        if not c:continue
        at=0
        for v in before+divmod(ab,4)+after:at=4*at+v
        for e in range(4):
         co=c*xi**e%mod
         for j,v in enumerate(co.coeffs()):A[4*rownum+e,4*at+j]=v
       rownum+=1
   assert rownum==nr;rank=A.rank();assert rank%4==0;hh=dim-rank//4;report['dimensions'][str(degree)]=hh;print('EXACT_NORMALIZED_TAU2_K2_EXTRA_GROWTH',sign,nak,degree,hh,'QQrank',rank,'seconds',time.monotonic()-bt,flush=True)
  reports.append(report)
status='PASS_FIXED_K2_TAU2_ALL_SIX_ORIGINAL_CANDIDATES_NON_AS_BOTH_NAKS_AND_ALL_R_ROOTS'if len(reports)==4 and all(r['dimensions'].get('4')!=35 for r in reports)else'EXACT_TAU2_K2_GROWTH_REQUIRES_ANALYSIS'
out={'status':status,'k':'2','tau':'2','new_generator_descent_avoids_cube_root_extension':True,'field_modulus':list(map(str,mod.coeffs())),'four_plane_points_NONAS_by_parent768':True,'extra_two_points_both_Naks':reports,'all_r_cuberoot_choices_and_t_signs_covered_by_exact_generator_descent':True,'scope':'Fixedκ2τ2 coefficient fibre only. Six point exact enumeration6213; allroot choices covered6215. Entireτ2curve andothercharts/fullAS4stillopen.','seconds':time.monotonic()-st}
Path('work/6216_tau2_k2_extra_two_growth.json').write_text(json.dumps(out,indent=2)+'\n');print(status,'seconds',out['seconds'],flush=True)
