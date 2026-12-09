"""Finite discovery guide only on the seven-phase unit partial source A=0."""
import itertools,json,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();x=json.load(open(ROOT/'work/parent_A_zero_unit_source.json'));bb=json.load(open(ROOT/'work/parent_A_zero_actual_nil_pairing.json'));p=1009;rank=x['rank'];piv=x['actual_pivot_columns'];free=x['actual_free_phase_columns'];assert rank==5 and len(free)==7
 rawQ=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');texts=rawQ['known_six_quadrics']+[r['quadric']for r in rawQ['records']]+[rawQ['reflected_quadric']];ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));qterms=[fmpq_mpoly(s,ctx).to_dict()for s in texts];m2=list(itertools.combinations_with_replacement(range(7),2));mi={m:i for i,m in enumerate(m2)};results=[]
 for vals in ((2,3,0,2),(2,3,1,2),(2,3,7,0),(2,3,7,469),(2,3,7,540)):
  n,u,C,k=vals;t=(u+pow(u,-1,p))%p
  def ev(c):
   assert not c['imag']
   def poly(row):
    out=0
    for m,v in row:
     from flint import fmpq
     q=fmpq(v);r=int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
     for exponent,value in zip(m,vals):r=r*pow(value,exponent,p)%p
     out=(out+r)%p
    return out
   return poly(c['real'])*pow(poly(c['den']),-1,p)%p
  R=[[ev(c)for c in row]for row in x['actual_reduced_parent_matrix']];M=[[ev(c)for c in row]for row in x['actual_original_parent_matrix_A_zero']];T=[[ev(c)for c in row]for row in x['actual_original_phase_from_C_phase']];N=[[int(i==j)for j in free]for i in range(12)]
  for i,c in enumerate(piv):N[c]=[(-R[i][j])%p for j in free]
  top=[[sum(T[i][j]*N[j][h]for j in range(12))%p for h in range(7)]for i in range(12)];L=[[sum(M[i][j]*N[j][h]for j in range(12))%p for h in range(7)]for i in range(12)];beta0=[ev(c[0])for c in bb['actual_Bv_z_a_old12_phase_coefficients']];beta=[sum(beta0[j]*N[j][h]for j in range(12))%p for h in range(7)];rows=[]
  for line in L:
   if not any(line):continue
   for j in range(7):
    row=[0]*28
    for i,v in enumerate(line):row[mi[tuple(sorted((i,j)))]]=(row[mi[tuple(sorted((i,j)))]]+v)%p
    rows.append(row)
  for terms in qterms:
   row=[0]*28
   for m,c in terms.items():
    ids=[i for i in range(12)for repeat in range(m[i])];assert len(ids)==2;coef=int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(n,m[12]+m[13],p)*pow(t,m[14],p)%p
    for i,j in itertools.product(range(7),repeat=2):at=mi[tuple(sorted((i,j)))];row[at]=(row[at]+coef*top[ids[0]][i]*top[ids[1]][j])%p
   rows.append(row)
  target=[beta[i]*beta[j]*(1 if i==j else 2)%p for i,j in m2];rr=nmod_mat(rows,p).rank();aug=nmod_mat(rows+[target],p).rank();record={'parameters':list(vals),'linear_remainder_rank':nmod_mat(L,p).rank(),'source_quadric_rank':rr,'beta_square_augmented_rank':aug};results.append(record);print('FINITE_ONLY_A0_SEVEN_PHASE',record,flush=True)
 out={'status':'FINITE_DISCOVERY_ONLY_NOT_A_PROOF','prime':p,'records':results,'seconds':time.monotonic()-st};(ROOT/'work/parent_A_zero_seven_phase_finite_probe.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':run()
