"""Allclosed seven-phase partial source, beta coordinate, originalQ15 on A0.
This deliberately retains the three unresolved original parent rows instead
of inverting their mixed parameter pivots. New proof target is beta^2.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_unit_source.json'));b=json.load(open(ROOT/'work/parent_A_zero_actual_nil_pairing.json'));R=[[a.decode(c)for c in row]for row in x['actual_reduced_parent_matrix']];raw=[[a.decode(c)for c in row]for row in x['actual_original_phase_from_C_phase']];piv=x['actual_pivot_columns'];free=x['actual_free_phase_columns'];assert piv==[0,2,6,7,1]and free==[3,4,5,8,9,10,11];N=[[o if i==j else z for j in free]for i in range(12)]
 for i,p in enumerate(piv):N[p]=[a.neg(R[i][j])for j in free]
 beta=[a.decode(c[0])for c in b['actual_Bv_z_a_old12_phase_coefficients']];bn=[a.total(a.mul(beta[j],N[j][h])for j in range(12))for h in range(7)];B=bn[2];a.unit(B[0]);a.unit(B[1]);coordinate=[a.mul(v,a.inv(B))for v in bn];assert coordinate[2]==o
 U=[[o if i==j else z for j in range(7)]for i in range(7)];U[2]=[a.neg(v)if j!=2 else o for j,v in enumerate(coordinate)];NN=[[a.total(a.mul(N[i][j],U[j][h])for j in range(7))for h in range(7)]for i in range(12)];TT=[[a.total(a.mul(raw[i][j],NN[j][h])for j in range(12))for h in range(7)]for i in range(12)]
 for h in range(7):assert a.total(a.mul(beta[j],NN[j][h])for j in range(12))==(B if h==2 else z)
 L=[[a.total(a.mul(R[i][j],NN[j][h])for j in range(12))for h in range(7)]for i in(6,7,9)]
 def normalize(row):
  D=a.o
  for p,q in row:D=a.pmul(D,q//D.gcd(q))
  a.unit(D);pp=[a.pmul(p,D//q)for p,q in row];G=a.z
  for p in pp:G=G.gcd(p)
  U0=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U0=a.pmul(U0,f)
  pp=[p//U0 for p in pp];num=0;den=1
  for p in pp:
   for c in p.to_dict().values():num=math.gcd(num,abs(int(c.numerator)));den=math.lcm(den,int(c.denominator))
  q=fmpq(den,num)if num else fmpq(1);pp=[p*q for p in pp];unit=a.norm(D*q,U0);a.unit(unit[0]);a.unit(unit[1])
  for p,v in zip(pp,row):assert a.mul(a.poly(p),a.inv(unit))==v
  return pp,unit
 LP=[];LU=[]
 for row in L:p0,w0=normalize(row);LP.append(p0);LU.append(w0)
 qraw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');texts=qraw['known_six_quadrics']+[r['quadric']for r in qraw['records']]+[qraw['reflected_quadric']];qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));mons=[tuple(v.count(j)for j in range(7))for v in itertools.combinations_with_replacement(range(7),2)];mi={m:j for j,m in enumerate(mons)};t=a.norm(u*u+1,u);tp=[o]
 for j in range(16):tp.append(a.mul(tp[-1],t))
 parsed=[];used=set()
 for text in texts:
  row={}
  for m,q in fmpq_mpoly(text,qc).to_dict().items():
   ids=tuple(j for j in range(12)for repeat in range(m[j]));assert len(ids)==2;used.add(ids);row[ids]=a.add(row.get(ids,z),a.mul(a.poly(a.C.constant(q)*n**(m[12]+m[13])),tp[m[14]]))
  parsed.append(row)
 products={}
 for i,j in sorted(used):
  row=[z for _ in mons]
  for h,l in itertools.product(range(7),repeat=2):at=mi[tuple(int(q==h)+int(q==l)for q in range(7))];row[at]=a.add(row[at],a.mul(TT[i][h],TT[j][l]))
  products[i,j]=row
 Q=[];QU=[]
 for idx,co in enumerate(parsed):
  signal.alarm(120);row=[a.total(a.mul(v,products[ids][j])for ids,v in co.items())for j in range(28)];pp,unit=normalize(row);Q.append(pp);QU.append(unit);print('A0_SEVEN_BETA_ORIGINAL_Q',idx,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 out={'status':'ACTUAL_A0_SEVEN_PHASE_UNIT_PARTIAL_SOURCE_BETA_COORDINATE_ORIGINAL15Q_AND_THREE_PARENT_ROWS','actual_old12_from_seven_beta_phases':[[a.encode(c)for c in row]for row in NN],'actual_original_top_from_seven_beta_phases':[[a.encode(c)for c in row]for row in TT],'actual_beta_real_unit_times_phase2':a.encode(B),'actual_beta_coordinate_row':list(map(a.encode,coordinate)),'actual_original_necessary_linear_parent_row_indices':[6,7,9],'actual_necessary_linear_parent_rows':[[a.encode(a.poly(c))for c in row]for row in LP],'actual_linear_parent_unit_normalizations':list(map(a.encode,LU)),'actual_phase2_monomials':list(map(list,mons)),'actual_original15Q':[[a.encode(a.poly(c))for c in row]for row in Q],'actual_Q_unit_normalizations':list(map(a.encode,QU)),'all420_original_Q_and21_linear_parameter_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st,'scope':'NecessaryequationsonALLclosedA0,D1,k2!=1, n!=-1,0,1,3,regularu. Partialseven-sourcecontainsalloriginalAS;remaininglinearrowsretained. betareal=B*phase2andBworkingunit,ASbeta_nonzero. No ASexclusionorbeta2membershipclaimed.'};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_seven_beta_Q_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_A0_SEVEN_BETA_ORIGINAL_Q_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
