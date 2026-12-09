from pathlib import Path
import sys,json,time
import sympy as S
sys.path.insert(0,str(Path('code').resolve()))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
st=time.monotonic();hs=S.Symbol('h');rs=S.Symbol('r');base=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(base,2);h=K(base(hs));r=K.generator;model=build_candidate(Path('.'),K,h,r);frame=original_tensors(model,K)[0]['relation_frame'];words=[a+b for a in 'abcd'for b in 'abcd'];weights=[0,2,2,1];records=[]
def rref(rows):
 rows=[row[:]for row in rows];pivot=0;columns=[]
 for col in range(16):
  choice=next((i for i in range(pivot,6)if rows[i][col]),None)
  if choice is None:continue
  rows[pivot],rows[choice]=rows[choice],rows[pivot];iv=K.one/rows[pivot][col];rows[pivot]=[a*iv for a in rows[pivot]]
  for i in range(6):
   if i!=pivot:
    co=rows[i][col]
    if co:rows[i]=[a-co*b for a,b in zip(rows[i],rows[pivot])]
  columns.append(col);pivot+=1
  if pivot==6:break
 assert pivot==6;return rows,columns
def invariant_base(q):
 if not q:return True
 residues={int(e[0])%3 for e,c in q.den.to_dict().items()if c}
 if len(residues)!=1:return False
 return all(int(e[0])%3 in residues for p in [q.real,q.imag]for e,c in p.to_dict().items()if c)
def encode_base(q):return {'real':str(q.real),'imag':str(q.imag),'den':str(q.den)}
for direction in [0,1,-1]:
 rows=[[frame[col][j]*h**(direction*(weights[col//4]+weights[col%4]))for col in range(16)]for j in range(6)];normalized,pivots=rref(rows);entries=[q for row in normalized for q in row if q];invariant=sum(invariant_base(q.a)and invariant_base(q.b)for q in entries);relations=[]
 for row in normalized:
  terms=[]
  for word,q in zip(words,row):
   if q:
    expression=S.cancel(base.to_sympy(q.a)+rs*base.to_sympy(q.b));terms.append({'word':word,'coefficient':str(expression),'a':encode_base(q.a),'b':encode_base(q.b)})
  relations.append(terms)
 records.append({'generator_h_scaling_direction':direction,'weights_a_b_c_d':weights,'pivot_words':[words[i]for i in pivots],'nonzero_coefficients':len(entries),'coefficients_in_QQ_i_r_h3':invariant,'all_coefficients_descend_to_u_h3':invariant==len(entries),'relations':relations});print('RELATION_NORMAL_FORM',direction,'terms',len(entries),'u_invariant',invariant,'pivots',[words[i]for i in pivots],time.monotonic()-st,flush=True)
report={'status':'PASS_EXACT_GENERIC_RELATION_RREF_SCALING_PROFILE_ONLY_NOT_ALLCLOSED_AS_PROOF','records':records,'seconds':time.monotonic()-st};Path('work/4879_resonant_curve_relation_normal_forms.json').write_text(json.dumps(report,indent=2)+'\n')
