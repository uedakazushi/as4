"""Positive coefficient-row identity I-BR=L*Mplus,small parent degrees.

Source coefficients retain100/40000bit; scalar proof weights use the
existing declared1600/250000bit class.120s/600s/2GiB;2m cells;100k terms/
1m products. No closed coverage before the actual final poles are audited.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=archive('certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz')['fresh_regular_actual_six_tensor_source'];src=archive('certificates/first_I_diagonal_parent_ratio_polynomial_minimal_basis_and_uniform_closed_ratio_ranks.json.gz')['fresh_right_polynomial_kernel'];K4=Field(*sp.symbols('u A C'));K=ScalarField(sp.Symbol('u'));z4,z=K4.zero,K.zero
 def dec(c):
  def p(a):
   out={}
   for m,v in a:key=tuple(m[1:]);out[key]=out.get(key,fmpq(0))+fmpq(v)
   return K4.context.from_dict(out)
  return K4(GaussianMultivariateFraction(K4.native,p(c['real']),p(c['imag']),p(c['den'])))
 M0,M1=[[[dec(c)for c in row]for row in src[key]]for key in['actual_M0','actual_M1']];M=[[a+b for a,b in zip(x,y)]for x,y in zip(M0,M1)];B=[[dec(c)for c in row]for row in r['actual_C_phase_from_six_tensor_coefficients']];R=[[dec(c)for c in row]for row in r['actual_selected_tensor_projection_rows_exact']];D=[[K4(int(i==j))-sum((B[i][h]*R[h][j]for h in range(6)if B[i][h]and R[h][j]),z4)for j in range(12)]for i in range(12)];mons=[(a,b)for a in range(4)for b in range(4-a)];shifts=[(a,b)for a in range(3)for b in range(3-a)];cm=[(0,0),(1,0),(0,1)]
 def coeffs(c,mm):
  assert not c.imag and all(not(m[1]or m[2])for m in c.den.to_dict());dd=K.context.from_dict({tuple(m[:1]):v for m,v in c.den.to_dict().items()});data=c.real.to_dict();assert all(tuple(m[1:])in mm for m in data);return[K(GaussianMultivariateFraction(K.native,K.context.from_dict({tuple(m[:1]):v for m,v in data.items()if tuple(m[1:])==a}),K.native.polynomial_zero,dd))for a in mm]
 MC=[[coeffs(c,cm)for c in row]for row in M];DC=[[coeffs(c,mons)for c in row]for row in D];labels=[(i,sh)for i in range(12)for sh in shifts];rows=[]
 for i,sh in labels:rows.append([sum((MC[i][j][e]for e,nn in enumerate(cm)if tuple(nn[a]+sh[a]for a in range(2))==m),z)for j in range(12)for m in mons])
 N=[DC[i]for i in[0,4,2]]
 def nr(v,sh):return[sum((v[j][e]for e,nn in enumerate(mons)if tuple(nn[a]+sh[a]for a in range(2))==m),z)for j in range(12)for m in mons]
 rows.extend([nr(v,(0,0))for v in N]);labels.extend([(12+i,(0,0))for i in range(3)]);targets=[nr(v,sh)for sh in[(0,0),(1,0),(0,1)]for v in N]+[[c for co in row for c in co]for row in DC];assert len(rows)*len(rows[0])<=2000000;p=1009
 def ev(c):
  def pol(a):return sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(3,int(m[0]),p)for m,v in a.to_dict().items())%p
  dd=pol(c.den);assert dd;return(pol(c.real)+469*pol(c.imag))*pow(dd,-1,p)%p
 rr,rk=nmod_mat([[ev(c)for c in row]for row in rows],p).rref();piv=[next(j for j in range(120)if rr[i,j])for i in range(rk)];tr,rk2=nmod_mat([[ev(rows[i][j])for i in range(len(rows))]for j in piv],p).rref();assert rk==rk2;sel=[next(j for j in range(len(rows))if tr[i,j])for i in range(rk)];print('source rank',rk,'aug rank',nmod_mat([[ev(c)for c in row]for row in rows+targets],p).rank(),flush=True);assert nmod_mat([[ev(c)for c in row]for row in rows+targets],p).rank()==rk
 aa=[[rows[i][j]for i in sel]+[t[j]for t in targets]for j in piv];AA=[{j:c for j,c in enumerate(row)if c}for row in aa];pivs=[]
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(rk):
  _,i,col=min((score(c),i,j)for i in range(k,rk)for j,c in AA[i].items()if j<rk and j not in pivs and c);AA[k],AA[i]=AA[i],AA[k];pivs.append(col);a=AA[k][col]
  AA[k]={j:c/a for j,c in AA[k].items()}
  for i in range(rk):
   if i==k:continue
   b=AA[i].get(col,z)
   if b:
    raw={j:AA[i].get(j,z)-b*AA[k].get(j,z)for j in AA[i].keys()|AA[k].keys()};AA[i]={j:c for j,c in raw.items()if c}
  if k%5==4:print('PLUS_I_THREE_POSITION_DEFECT_MODULE',k,'rank',rk,'seconds',time.monotonic()-st,'scalar',K.max_degrees,'products',K.multiplications,flush=True)
 W=[[z]*rk for _ in targets]
 for k in range(rk-1,-1,-1):
  col=pivs[k]
  for h in range(len(targets)):W[h][col]=(AA[k].get(rk+h,z)-sum((c*W[h][j]for j,c in AA[k].items()if j<rk and j!=col and c and W[h][j]),z))/AA[k][col]
 for h in range(len(targets)):
  for j in range(120):assert sum((W[h][a]*rows[sel[a]][j]for a in range(rk)if W[h][a]and rows[sel[a]][j]),z)==targets[h][j]
 DD=K.context.constant(1)
 for row in W:
  for c in row:DD=DD*(c.den//DD.gcd(c.den))
 fac=[(str(a/a.leading_coefficient()),int(e))for a,e in DD.factor()[1]];assert all(72+j in sel for j in range(3));MA=[[W[3+i][sel.index(72+j)]for j in range(3)]for i in range(3)];MC=[[W[6+i][sel.index(72+j)]for j in range(3)]for i in range(3)];I=[[K(int(i==j))for j in range(3)]for i in range(3)];n=K(1);u=K(K.parameters[0]);CC=[[sum((MC[i][h]*MC[h][j]for h in range(3)),z)for j in range(3)]for i in range(3)]
 ls=[[I[i][j],MC[i][j],CC[i][j]]for i,j in itertools.product(range(3),repeat=2)];rhs=[MA[i][j]for i,j in itertools.product(range(3),repeat=2)];rrr,ar=nmod_mat([[ev(c)for c in row]for row in zip(*ls)],p).rref();assert ar==3;ss=[next(j for j in range(9)if rrr[i,j])for i in range(3)];bb=[ls[j]+[rhs[j]]for j in ss]
 for k in range(3):
  h=next(h for h in range(k,3)if bb[h][k]);bb[k],bb[h]=bb[h],bb[k];pivot=bb[k][k];bb[k]=[c/pivot for c in bb[k]]
  for h in range(3):
   if h!=k:
    co=bb[h][k];bb[h]=[v-co*w for v,w in zip(bb[h],bb[k])]
 beta=[bb[j][3]for j in range(3)];assert all(sum((ls[i][j]*beta[j]for j in range(3)),z)==rhs[i]for i in range(9));tr=sum((MC[j][j]for j in range(3)),z);c2=sum((MC[i][i]*MC[j][j]-MC[i][j]*MC[j][i]for i,j in itertools.combinations(range(3),2)),z);det=sum((K((-1)**sum(pp[i]>pp[j]for i in range(3)for j in range(i+1,3)))*MC[0][pp[0]]*MC[1][pp[1]]*MC[2][pp[2]]for pp in itertools.permutations(range(3))),z);char=[-det,c2,-tr,K.one];C3=[[sum((CC[i][h]*MC[h][j]for h in range(3)),z)for j in range(3)]for i in range(3)];assert all(char[0]*I[i][j]+char[1]*MC[i][j]+char[2]*CC[i][j]+C3[i][j]==0 for i,j in itertools.product(range(3),repeat=2));out={'status':'EXACT_N1_PLUS_I_THREE_COMPONENT_DEFECT_MODULE_AND_FULL_SIX_SOURCE_OFF_ETALE_THREE','parameters':['u'],'parent_monomials':[list(m)for m in mons],'source_row_labels':[[i,list(sh)]for i,sh in labels],'selected_source_row_indices':sel,'selected_coefficient_columns':piv,'actual_three_defect_N_polynomial_rows':[[[encode(c)for c in co]for co in row]for row in N],'multiplication_A':[[encode(c)for c in row]for row in MA],'multiplication_C':[[encode(c)for c in row]for row in MC],'A_polynomial_in_C':[encode(c)for c in beta],'C_characteristic_low_to_high':[encode(c)for c in char],'all9_Apolynomial_and_all9_CayleyHamilton_identities_exact':True,'positive_row_transform':[[encode(c)for c in row]for row in W],'all2520_actual_original_coefficient_identities_exact_zero':True,'actual_final_weight_denominator_factors':fac,'source_native_max_degree':K4.max_degrees,'source_native_products':K4.multiplications,'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;assert K4.multiplications+K.multiplications<1000000;(ROOT/'work/first_I_diagonal_plus_i_parent_n1_complete_defect_gauss.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'rank',rk,'seconds',time.monotonic()-st,'poles',fac,flush=True);return out


if __name__=='__main__':run()
