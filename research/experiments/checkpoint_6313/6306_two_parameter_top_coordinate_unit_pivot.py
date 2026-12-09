from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();src=json.load(open('work/6300_two_parameter_double_root_original_source.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));oc=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));pzero=pc.constant(0);pone=pc.constant(1)
class F:
 __slots__=('n','d')
 def __init__(self,n,d=None):
  if isinstance(n,F):self.n=n.n;self.d=n.d;return
  if not isinstance(n,fmpq_mpoly):n=pc.constant(n)
  d=pone if d is None else d
  assert d
  if not n:self.n=pzero;self.d=pone;return
  g=n.gcd(d);n=n//g;d=d//g;lc=d.coeffs()[0];self.n=n/lc;self.d=d/lc
 def __bool__(self):return bool(self.n)
 def __eq__(self,b):b=F(b);return self.n*b.d==b.n*self.d
 def __neg__(self):return F(-self.n,self.d)
 def __add__(self,b):
  b=F(b)
  if not self:return b
  if not b:return self
  if self.d==b.d:return F(self.n+b.n,self.d)
  g=self.d.gcd(b.d);a=self.d//g;c=b.d//g;return F(self.n*c+b.n*a,self.d*c)
 __radd__=__add__
 def __sub__(self,b):return self+-F(b)
 def __rsub__(self,b):return F(b)+-self
 def __mul__(self,b):
  b=F(b)
  if not self or not b:return F(0)
  return F(self.n*b.n,self.d*b.d)
 __rmul__=__mul__
 def __truediv__(self,b):b=F(b);assert b;return F(self.n*b.d,self.d*b.n)
 def unit(self):return bool(self)and len(self.n)==len(self.d)==1
 def enc(self):return {'n':str(self.n),'d':str(self.d)}
zero=F(0);one=F(1);M=[];pairs=list(itertools.combinations(range(12),2))
for text in src['congruence_C_upper']:
 dd={}
 for ex,c in fmpq_mpoly(text,oc).to_dict().items():
  assert sum(ex[:12])==1;j=next(i for i,e in enumerate(ex[:12])if e);dd.setdefault(j,{})[tuple(map(int,ex[12:]))]=c
 M.append([F(pc.from_dict(dd.get(j,{})))for j in range(12)])
R=[r[:]for r in M];rowids=list(range(66));colids=list(range(12));selected=[];units=[]
for j in range(12):
 choices=[(sum(len(v.n)+len(v.d)for v in R[i]),len(R[i][a].n)+len(R[i][a].d),i,a)for i in range(j,66)for a in range(j,12)if R[i][a].unit()]
 if not choices:print('NO_FURTHER_GLOBAL_LAURENT_UNIT_PIVOT',j,'seconds',time.monotonic()-st,flush=True);break
 _,_,i,a=min(choices);R[j],R[i]=R[i],R[j];rowids[j],rowids[i]=rowids[i],rowids[j]
 for row in R:row[j],row[a]=row[a],row[j]
 colids[j],colids[a]=colids[a],colids[j];pivot=R[j][j];units.append(pivot.enc());selected.append(rowids[j]);R[j]=[v/pivot for v in R[j]]
 for i in range(j+1,66):
  if R[i][j]:c=R[i][j];R[i]=[a-c*b for a,b in zip(R[i],R[j])]
 print('GLOBAL_LAURENT_UNIT_PIVOT',j,'Centry',pairs[rowids[j]],'original_column',colids[j],'seconds',time.monotonic()-st,flush=True)
out={'status':'UNIT_PIVOT_DIAGNOSTIC_PARTIAL_NOT_COORDINATE_CHANGE_PROOF','global_unit_pivots_found':len(selected),'selected_original_C_upper_row_indices':selected,'selected_C_pairs':[list(pairs[i])for i in selected],'pivot_original_column_order':colids,'all_selected_pivot_units':units}
if len(selected)==12:
 B=[[M[i][j]for j in range(12)]+[one if a==j else zero for j in range(12)]for a,i in enumerate(selected)]
 for j in range(12):
  hits=[i for i in range(j,12)if B[i][j]];assert hits;i=min(hits,key=lambda i:len(B[i][j].n)+len(B[i][j].d));B[j],B[i]=B[i],B[j];iv=one/B[j][j];B[j]=[v*iv for v in B[j]]
  for i in range(12):
   if i!=j and B[i][j]:c=B[i][j];B[i]=[a-c*b for a,b in zip(B[i],B[j])]
 assert all(B[i][j]==(one if i==j else zero)for i in range(12)for j in range(12));inv=[row[12:]for row in B];assert all(len(v.d)==1 for row in inv for v in row),'INVERSE_HAS_NONUNIT_PARAMETER_DENOMINATOR'
 New=[[sum((row[a]*inv[a][j]for a in range(12)),zero)for j in range(12)]for row in M]
 assert all(New[i][j]==(one if a==j else zero)for a,i in enumerate(selected)for j in range(12))
 for i in range(66):
  for j in range(12):assert sum((New[i][a]*M[selected[a]][j]for a in range(12)),zero)==M[i][j],'ORIGINAL_C_FRAME_RECONSTRUCTION_FAILED'
 out.update(status='PASS_GLOBAL_K_TAU_UNIT_TOP_COORDINATE_CHANGE_CANONICAL_SELECTED_C_ENTRIES',old_z_in_new_selected_C_coordinates=[[v.enc()for v in row]for row in inv],new_C_linear_coefficient_matrix=[[v.enc()for v in row]for row in New],all66x12_C_reconstruction_identities_checked=True,inverse_denominators_only_k_tau_unit_monomials=True,old_max_param_terms_in_Centry=max(sum(len(v.n)for v in row)for row in M),new_max_param_terms_in_Centry=max(sum(len(v.n)for v in row)for row in New))
out.update(seconds=time.monotonic()-st,scope='Only originaltopspacecoordinateGL12 overκτLaurentunitbase. If12unitpivots found andinverseallrow identitiescheck, originalC/rank/Punit istransported bijectively(no newparameterexclusions); noASclassification orkernelnecessity claimed.')
Path('work/6306_two_parameter_top_coordinate_unit_pivot.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'pivots',len(selected),'seconds',out['seconds'],flush=True)
