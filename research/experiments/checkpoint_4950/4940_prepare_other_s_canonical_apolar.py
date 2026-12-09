from pathlib import Path
s=Path('work/4938_resonant_other_s_u_finite_Koszul.py').read_text();anchor='result=certify(';assert s.count(anchor)==1
extra='''def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
checkpoint={'status':'EXACT_PREPARATION_ONLY_NO_FINITE_COLON_CONCLUSION','parameter':'u=h^3','f_square':encode(F.square),'aux_square':None if Q is F else encode(Q.square),'W':[encode(v)for v in W],'R':[[encode(v)for v in row]for row in R],'points':[[encode(v)for v in row]for row in points],'embedding':embedding,'chart':chart,'seconds':time.monotonic()-st}
Path('work/4940_other_s_exact_preparation.json').write_text(json.dumps(checkpoint,indent=2)+'\\n')
print('SAVED_EXACT_OTHER_S_PREPARATION',time.monotonic()-st,flush=True)
# Outer rank proofs and exact canonical coordinates over F, before auxiliary Q.
uF=F(KU(BU(us)));Gwords=[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:uF,13:uF},{11:uF,14:uF},{15:F.one},{5:uF}];G=[[row.get(j,F.zero)for j in range(16)]for row in Gwords]
A=[[sum((G[i][k]*R[k][j]for k in range(16)if G[i][k]and R[k][j]),F.zero)for j in range(6)]for i in range(6)]
assert all(A[i][j]==-A[j][i]for i in range(6)for j in range(6))
assert all(R[i][j]==sum((W[16*i+k]*G[j][k]for k in range(16)if W[16*i+k]and G[j][k]),F.zero)for i in range(16)for j in range(6))
@functools.cache
def pfa(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*A[ix[0]][ix[j]]*pfa(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
pa=pfa(tuple(range(6)));assert full_norm(pa);AI=[[F.zero]*6 for _ in range(6)]
for i,j in itertools.combinations(range(6),2):
 v=(-1 if (i+j+1)%2 else 1)*pfa(tuple(k for k in range(6)if k not in [i,j]))/pa;AI[j][i]=v;AI[i][j]=-v
assert all(sum((A[i][k]*AI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i in range(6)for j in range(6))
C2=[[sum((R[i][k]*AI[k][j]for k in range(6)if R[i][k]and AI[k][j]),F.zero)for j in range(6)]for i in range(16)]
print('PASS_OUTER_RANK6_AND_CANONICAL_DEGREE2_COORDINATES',time.monotonic()-st,flush=True)
# Degree3 rows correspond to a positive first-flattening minor by cyclicity.
mm=[[sample(Q(W[64*i+j]))for j in range(64)]for i in range(4)];pivot=0;cols=[]
for col in range(64):
 k=next((k for k in range(pivot,4)if mm[k][col]),None)
 if k is None:continue
 mm[pivot],mm[k]=mm[k],mm[pivot];iv=pow(mm[pivot][col],-1,p);mm[pivot]=[v*iv%p for v in mm[pivot]]
 for k in range(4):
  if k!=pivot:
   co=mm[k][col];mm[k]=[(a-co*b)%p for a,b in zip(mm[k],mm[pivot])]
 cols.append(col);pivot+=1
 if pivot==4:break
assert pivot==4
M3=[[W[4*i+j]for j in range(4)]for i in range(64)];assert all(M3[i][j]==F(S.I)*W[64*j+i]for i in range(64)for j in range(4));B3=[M3[i]for i in cols];aug=[row+[F(int(i==j))for j in range(4)]for i,row in enumerate(B3)];red,piv=echelon(aug,8,F);assert piv==list(range(4));BI=[row[4:]for row in red];assert all(sum((B3[i][k]*BI[k][j]for k in range(4)),F.zero)==F(int(i==j))for i in range(4)for j in range(4))
C3=[[sum((row[k]*BI[k][j]for k in range(4)),F.zero)for j in range(4)]for row in M3];word=next(i for i,v in enumerate(W)if full_norm(v));C4=[[v/W[word]]for v in W];coordinates={1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:C2,3:C3,4:C4};reps={1:[{j:F.one}for j in range(4)],2:Gwords,3:[{j:F.one}for j in cols],4:[{word:F.one}]};data={'representatives':reps,'coordinates':coordinates}
print('PASS_OUTER_RANK4_CYCLIC_AND_CANONICAL_ALL_APOLAR_COORDINATES',cols,word,time.monotonic()-st,flush=True)
'''
s=s.replace(anchor,extra+'\n'+anchor).replace('unit_pivot_search=True);norms=', 'unit_pivot_search=True,coordinate_data=data);norms=').replace('4938_resonant_other_s_u_finite_Koszul_verified','4940_resonant_other_s_canonical_finite_Koszul_verified').replace("'closed_uniformity_proved':False","'closed_uniformity_proved':False,'canonical_apolar_coordinates_with_outer_rank_proofs':True");Path('work/4940_resonant_other_s_canonical_finite_Koszul.py').write_text(s)
