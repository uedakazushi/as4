"""Fresh original15Q on the constant-det48 adapted five-source.

Keep BOTH coefficients in QQ(r,s)[y]/(y2-s),never split arbitrary
closed-point equations. Native100/40000bit/100kterms/1mproducts,
120s per originalquadric/600s whole/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
CERT='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
QINPUT='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'
def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));gold=archive(CERT);old=gold['fresh_allclosed_five_source_and_split_constructed_plane']['fresh_original_allclosed_five_source_and_split_constructed_plane'];new=gold['fresh_actual_constant_determinant48_adapted_coordinates'];K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;P0=(z,z);n=(3+r*r*s)/(1-r*r*s);t=2*(1+s)/(1-s)
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 def add(a,b):return(a[0]+b[0],a[1]+b[1])
 def scale(a,c):return(a[0]*c,a[1]*c)
 def mul(A,B):
  a,b=A;c,d=B;return(a*c+s*b*d,a*d+b*c)
 top=[[tuple(map(dec,pair))for pair in row]for row in old['actual_original_top_five_source']];change=[[dec(c)for c in row]for row in new['actual_final_column_change_from_original_five']];TT=[]
 for row in top:
  rr=[]
  for j in range(5):
   value=P0
   for k in range(5):
    if change[k][j]and any(row[k]):value=add(value,scale(row[k],change[k][j]))
   rr.append(value)
  TT.append(rr)
 qd=archive(QINPUT);qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']];mons=list(itertools.combinations_with_replacement(range(5),2));monidx={m:i for i,m in enumerate(mons)};result=[];profiles=[]
 for j,text in enumerate(texts):
  signal.alarm(120);scalarrows={}
  for mon,co in fmpq_mpoly(text,qc).to_dict().items():
   ix=tuple(i for i in range(12)for _ in range(mon[i]));assert len(ix)==2;scalarrows[ix]=scalarrows.get(ix,z)+K(co)*n**(mon[12]+mon[13])*t**mon[14]
  row=[P0 for _ in mons]
  for(i,h),co in scalarrows.items():
   for a,b in itertools.product(range(5),repeat=2):
    if not any(TT[i][a])or not any(TT[h][b]):continue
    at=monidx[tuple(sorted((a,b)))];row[at]=add(row[at],scale(mul(TT[i][a],TT[h][b]),co))
  result.append(row);nonzero=sum(any(v)for v in row);pivot=next((v for v in row if any(v)),None);proportional=False
  if pivot:
   ae,ao=pivot;proportional=all(ae*b==ao*a for a,b in row)
  profiles.append({'index':j,'nonzero_phase_coefficients':nonzero,'even_odd_coefficient_vectors_proportional':proportional});assert time.monotonic()-st<600;print('ADAPTED_ORIGINAL_Q',j,'nonzero',nonzero,'proportional',proportional,'products',K.multiplications,'seconds',time.monotonic()-st,flush=True)
 poles=K.context.constant(1)
 for row in result:
  for pair in row:
   for v in pair:poles*=v.den//poles.gcd(v.den)
 factors=[(str(f/f.leading_coefficient()),int(e))for f,e in poles.factor()[1]];assert{f for f,e in factors}<= {'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'}
 ep=lambda pair:list(map(encode,pair));out={'status':'EXACT_ACTUAL_ORIGINAL15_NECESSARY_QUADRICS_ON_CONSTANT_DET48_FIVE_SOURCE','parameters':['r','s'],'actual_phase_monomial_indices':list(map(list,mons)),'actual_original15Q_two_y_components':[[ep(pair)for pair in row]for row in result],'profiles':profiles,'actual_original_top_adapted_five_source':[[ep(pair)for pair in row]for row in TT],'actual_all_denominator_factors':factors,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'scope':'OriginalnecessaryquadricsafterprovedThreeL;bothycoefficientsretained.NoPf=>ell/mrecognitionclaimyet.','seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);(ROOT/'work/after_threeL_original15Q_adapted_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ACTUAL_ORIGINAL15Q_ADAPTED_SOURCE','products',K.multiplications,'degrees',K.max_degrees,'poles',factors,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
