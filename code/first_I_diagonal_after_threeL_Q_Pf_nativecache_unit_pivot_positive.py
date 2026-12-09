"""Attempt all-closed positive P*ell/m identities with structural-unit pivots.

Use original15Q(y)*phaseQuadratic plus15actualSchurPf. Bothy components,
no finite substitutions, no unproved componentwiseQ necessity. Every
pivot inverse has structural-unit norm. Failure to find pivot is OPEN.
Native100/40000bit/100kterms/1mproducts,120s stages/600s/2GiB/2mcells.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));qq=json.load(open(ROOT/'work/after_threeL_originalQ_cover_unit_primitive.json'));ff=json.load(open(ROOT/'work/after_threeL_adapted_Pf15_P_unit_source.json'));K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;P0=(z,z);P1=(o,z);ctx=K.context
 def elem(dd):return K(GaussianMultivariateFraction(K.native,ctx.from_dict(dd),K.native.polynomial_zero,K.native.polynomial_one))
 def frompoly(row):return elem({tuple(m):fmpq(c)for m,c in row})
 def fromtriple(row):return elem({(a,b):fmpq(c)for a,b,c in row})
 def add(A,B):return(A[0]+B[0],A[1]+B[1])
 def neg(A):return(-A[0],-A[1])
 def mul(A,B):
  a,b=A;c,d=B
  if not b and not d:return(a*c,z)
  if not b:return(a*c,a*d)
  if not d:return(a*c,b*c)
  return(a*c+s*b*d,a*d+b*c)
 def inverse(A):
  a,b=A;norm=a*a-s*b*b;assert norm;return(a/norm,-b/norm)
 def nonzero(A):return bool(A[0])or bool(A[1])
 m2=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),4)];mi={m:j for j,m in enumerate(m4)};polys=[];labels=[]
 for i,row in enumerate(qq['actual_original15Q_polynomial_both_y_components']):
  q={m:tuple(map(frompoly,co))for m,co in zip(m2,row)}
  for mon in m2:polys.append({tuple(a+b for a,b in zip(m,mon)):v for m,v in q.items()if nonzero(v)});labels.append(['Q',i,list(mon)])
 for i,row in enumerate(ff['actual_unit_normalized_Pf_rows']):polys.append({tuple(m):(fromtriple(co),z)for m,co in row});labels.append(['Pf',i])
 N=len(polys);assert len(m4)*N<=2000000;A=[{}for m in m4]
 for col,poly in enumerate(polys):
  for mon,value in poly.items():
   if nonzero(value):A[mi[mon]][col]=value
 T=[[P0,P0]for m in m4]
 for mon,co in ff['actual_unit_normalized_mainP']:
  for h,k in enumerate([3,4]):m=tuple(a+int(j==k)for j,a in enumerate(mon));T[mi[m]][h]=(fromtriple(co),z)
 originalA=[row.copy()for row in A];originalT=[row[:]for row in T];factors=[ctx.from_dict({(1,0):1}),ctx.from_dict({(0,1):1}),ctx.from_dict({(0,1):1,(0,0):-1}),ctx.from_dict({(0,1):1,(0,0):1}),ctx.from_dict({(2,1):1,(0,0):-1}),ctx.from_dict({(2,1):1,(0,0):3})];unitcache={};tested=0
 def unitpoly(poly):
  if not poly:return False
  for f in factors:
   while poly and not(poly%f):poly=poly//f
  return max(poly.degrees())<=0
 filter_products=0;filter_rejected=0;full_norm_tests=0
 def image(poly,axis,value):
  dd={}
  for mon,c in poly.to_dict().items():
   power=mon[1-axis];dd[power]=dd.get(power,fmpq(0))+c*value**mon[axis]
  return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
 def fmul(a,b):
  nonlocal filter_products
  filter_products+=1;assert filter_products+K.multiplications<=1000000;v=a*b;assert v.degree()<=24000 and v.degree()+1<=100000 and v.numer().height_bits()<=40000 and int(v.denom()).bit_length()<=40000;return v
 def ufilter(poly,axis):
  if not poly:return False
  fs=([fmpq_poly([0,1]),fmpq_poly([-1,0,2]),fmpq_poly([3,0,2])]if axis==1 else[fmpq_poly([0,1]),fmpq_poly([-1,1]),fmpq_poly([1,1]),fmpq_poly([-1,4]),fmpq_poly([3,4])])
  for f in fs:
   while poly and not(poly%f):poly=poly//f
  return poly.degree()==0
 def fast_unit_filter(a,b):
  for axis in[1,0]:
   an=image(a.real,axis,2)
   if not b:
    numerator=an
   else:
    ad=image(a.den,axis,2);bn=image(b.real,axis,2);bd=image(b.den,axis,2);left=fmul(an,bd);right=fmul(bn,ad);left=fmul(left,left);right=fmul(right,right);numerator=left-2*right if axis==1 else left-fmul(fmpq_poly([0,1]),right)
   if not ufilter(numerator,axis):return False
  return True
 def unit(A):
  nonlocal tested,filter_rejected,full_norm_tests
  a,b=A;key='|'.join(str(q)for c in[a,b]for q in[c.real,c.imag,c.den])
  if key not in unitcache:
   tested+=1
   if tested%256==0:print("NATIVE_UNIT_FILTER_PROGRESS",tested,"rejected",filter_rejected,"full",full_norm_tests,"seconds",time.monotonic()-st,flush=True)
   if not fast_unit_filter(a,b):
    filter_rejected+=1;unitcache[key]=False;return False
   full_norm_tests+=1
   norm=a if not b else a*a-s*b*b
   assert not norm.imag;unitcache[key]=unitpoly(norm.real)and unitpoly(norm.den)
  return unitcache[key]
 def score(A):return sum(len(c.real)+len(c.den)+sum(max(0,int(d))for d in c.real.degrees())for c in A)
 active_rows=set(range(len(m4)));active_cols=set(range(N));pivots=[]
 print('GLOBAL_UNIT_PIVOT_INPUT','rows',len(A),'cols',N,'nonzero',sum(map(len,A)),'seconds',time.monotonic()-st,flush=True)
 for step in range(70):
  if all(not any(nonzero(v)for v in T[row])for row in active_rows):
   print("TARGETS_ALREADY_SOLVED",len(pivots),flush=True);break
  signal.alarm(120);candidates=sorted((score(v),i,j)for i in active_rows for j,v in A[i].items()if j in active_cols and nonzero(v));pivot=None
  for sc,i,j in candidates:
   if unit(A[i][j]):pivot=(i,j);break
  if pivot is None:
   print('NO_GLOBAL_STRUCTURAL_UNIT_PIVOT','rank',len(pivots),'active_shape',[len(active_rows),len(active_cols)],'tested',tested,'fast_rejected',filter_rejected,'full_norm_tests',full_norm_tests,'products',K.multiplications,'seconds',time.monotonic()-st,flush=True);out={'status':'OPEN_NO_STRUCTURAL_UNIT_PIVOT_NOT_A_POSITIVE_IDENTITY','pivots':pivots,'active_shape':[len(active_rows),len(active_cols)],'unit_tests':tested,'exact_univariate_filter_products':filter_products,'exact_fast_rejections':filter_rejected,'full_norm_tests':full_norm_tests,'historical_failed_method_seconds_upper_bound':240,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};(ROOT/'work/after_threeL_Q_Pf_nativecache_unit_pivot_stop.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);return out
  i,j=pivot;iv=inverse(A[i][j]);A[i]={col:mul(v,iv)for col,v in A[i].items()if col in active_cols};T[i]=[mul(v,iv)for v in T[i]];assert A[i][j]==P1
  for row in sorted(active_rows-{i}):
   if j not in A[row]:continue
   factor=A[row][j]
   for col,value in A[i].items():
    new=add(A[row].get(col,P0),neg(mul(factor,value)))
    if nonzero(new):A[row][col]=new
    else:A[row].pop(col,None)
   T[row]=[add(a,neg(mul(factor,b)))for a,b in zip(T[row],T[i])]
  pivots.append([i,j]);active_rows.remove(i);active_cols.remove(j);assert time.monotonic()-st+240<600;print('GLOBAL_UNIT_PIVOT',step+1,'pivot',[i,j],'nonzero',sum(len(A[row])for row in active_rows),'tests',tested,'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True)
  if not any(A[row]for row in active_rows):break
 assert all(not any(nonzero(v)for v in T[row])for row in active_rows);W={}
 for i,j in reversed(pivots):
  vals=[]
  for h in range(2):
   value=T[i][h]
   for col,pair in A[i].items():
    if col in W:value=add(value,neg(mul(pair,W[col][h])))
   vals.append(value)
  W[j]=vals
 for row in range(len(m4)):
  signal.alarm(120)
  for h in range(2):
   value=P0
   for col,pair in originalA[row].items():
    if col in W:value=add(value,mul(pair,W[col][h]))
   assert value==originalT[row][h],('native_all_phase_identity',row,h)
 weights=[[labels[col],[[encode(c)for c in pair]for pair in vals]]for col,vals in sorted(W.items())if any(nonzero(v)for v in vals)];out={'status':'EXACT_ALL_CLOSED_POSITIVE_P_TIMES_TWO_ADAPTED_RECOGNITION_COORDINATES','actual_source_weights':weights,'source_labels':labels,'all_two_times70_phase_both_y_components_exact':True,'only_structural_unit_pivot_norms_inverted':True,'unit_tests':tested,'exact_univariate_filter_products':filter_products,'exact_fast_rejections':filter_rejected,'full_norm_tests':full_norm_tests,'historical_failed_method_seconds_upper_bound':240,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};(ROOT/'work/after_threeL_Q_Pf_nativecache_unit_pivot_positive.json').write_text(json.dumps(out,indent=2)+'\n');assert time.monotonic()-st+240<600;signal.alarm(0);print('PASS_ALL_CLOSED_POSITIVE_P_RECOGNITION_COORDINATES','products',K.multiplications,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
