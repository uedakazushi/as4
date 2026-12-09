import sys,json,time,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
start=time.monotonic();q,t=s.symbols('q s');K=GaussianMultivariateFunctionField(q,t);source=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());w=[K.from_sympy(s.sympify(c,locals={'q':q,'s':t}))for row in source['W']for c in row]
pairs=[(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)];Q=[{4*a+b:K.one,4*b+a:K.one}for a,b in pairs];B=[[sum((ca*cb*w[16*a+b]for a,ca in row.items()for b,cb in col.items()),K.zero)for col in Q]for row in Q]
assert all(not(B[j][k]+B[k][j])for j in range(6)for k in range(6))
def pf(indices):
 if not indices:return K.one
 return sum(((-1 if j%2==0 else 1)*B[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),K.zero)
pf6=pf(list(range(6)));assert pf6;AI=[[K.zero for _ in range(6)]for _ in range(6)]
for j in range(6):
 for k in range(j+1,6):AI[j][k]=(-1 if(j+k)%2 else 1)*pf([a for a in range(6)if a not in(j,k)])/pf6;AI[k][j]=-AI[j][k]
assert all(not(sum((B[j][a]*AI[a][k]for a in range(6)),K.zero)-int(j==k))for j in range(6)for k in range(6))
C2=[[sum((w[16*word+b]*co*AI[a][k]for a,row in enumerate(Q)for b,co in row.items()),K.zero)for k in range(6)]for word in range(16)]
assert all(not(sum((co*C2[word][k]for word,co in row.items()),K.zero)-int(j==k))for j,row in enumerate(Q)for k in range(6))
flat2=[[w[16*word+tail]for tail in range(16)]for word in range(16)];eval2=[[sum((co*flat2[word][tail]for word,co in row.items()),K.zero)for tail in range(16)]for row in Q]
assert all(not(sum((C2[word][a]*eval2[a][tail]for a in range(6)),K.zero)-flat2[word][tail])for word in range(16)for tail in range(16))
for word in(0,5,10):assert all(not co for co in C2[word])
assert all(not C2[15][k]for k in(3,4,5))
C3=[[w[64*x+word]for x in range(4)]for word in range(64)];H=[]
for k,y in[(3,3),(4,3),(5,3),(3,0)]:
 row={}
 for a,quadratic in enumerate(Q):
  for word,co in quadratic.items():
   left=16*y+word;right=4*word+y;row[left]=row.get(left,K.zero)+AI[a][k]*co;row[right]=row.get(right,K.zero)-K.from_sympy(s.I)*AI[a][k]*co
 row={word:co for word,co in row.items()if co};H.append(row)
assert all(not(sum((co*C3[word][x]for word,co in row.items()),K.zero)-int(j==x))for j,row in enumerate(H)for x in range(4))
eval3=[[sum((co*w[4*word+x]for word,co in row.items()),K.zero)for x in range(4)]for row in H]
assert all(not(sum((C3[word][a]*eval3[a][x]for a in range(4)),K.zero)-w[4*word+x])for word in range(64)for x in range(4))
assert not(sum((co*w[word]for word,co in H[0].items()),K.zero)-K.one)
AA=K.from_sympy(s.sympify(source['squared_odd_scale'],locals={'q':q,'s':t}));PP=K.from_sympy(s.sympify(source['PfSS_over_a'],locals={'q':q,'s':t}));ratio=pf6*AA/PP;print('GLOBAL_BASIS_PFAFFIAN_RATIO',s.factor(K.to_sympy(ratio)),flush=True);assert ratio==K.one
report={'status':'PASS','scope':'GenericidentitieswithCramer/Pfaffianformulas;allbasisdenominatorsonlysourcecoefficientsandknownunitPfSS/oddscale²,sofaithfullytrivializeseachallowedfamilyfiber.','quadratic_representatives':['ab+ba','ac+ca','bc+cb','ad+da','bd+db','cd+dc'],'six_by_six_symmetric_pairing_Pfaffian':'PfSS_over_odd_scale/odd_scale_squared','all16by16_original_degree2_reconstructions_checked':True,'all64by4_original_degree3_reconstructions_checked':True,'all_dual_coordinate_representative_maps_identity':True,'cubic_formula':'h_(k,y)=sum_i B_inv[i,k]*(y*Q_i-i*Q_i*y), (k,y)=(3,d),(4,d),(5,d),(3,a)','top_representative':'a*h_(3,d) has top evaluation1','elapsed_seconds':time.monotonic()-start};Path('work/1611_lambda3_symmetric_global_apolar_basis_report.json').write_text(json.dumps(report,indent=2)+'\n');print('GLOBAL_SYMMETRIC_APOLAR_BASIS_PASS',time.monotonic()-start,flush=True)
