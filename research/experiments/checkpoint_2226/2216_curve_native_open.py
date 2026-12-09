from pathlib import Path
ns={};exec(Path('work/2209_curve_native_filtration.py').read_text().split('result=certify')[0],ns);globals().update(ns)
gpoly*=K0(3*z*z-4).real;ns["gpoly"]=gpoly
from apolar_native_quadratic_filtration import Matrix

def mat(rows,ncols):return Matrix([[F(co)for co in row]for row in rows],ncols,F)
def eye(n):return mat([[int(i==j)for j in range(n)]for i in range(n)],n)
def inv(M):
 assert M.rows==M.cols;n=M.rows;left=[row[:]for row in M.data];right=eye(n).data;det=F.one
 for col in range(n):
  choice=next(j for j in range(col,n)if left[j][col]);det*=left[choice][col]
  if choice!=col:det=-det
  left[col],left[choice]=left[choice],left[col];right[col],right[choice]=right[choice],right[col];iv=F.one/left[col][col];left[col]=[co*iv for co in left[col]];right[col]=[co*iv for co in right[col]]
  for row in range(n):
   if row==col:continue
   co=left[row][col]
   if co:left[row]=[a-co*b for a,b in zip(left[row],left[col])];right[row]=[a-co*b for a,b in zip(right[row],right[col])]
 result=Matrix(right,n,F);assert(M*result).equals(eye(n));unit(det.norm());return result
w=[F(co)for co in WW];M1=mat([w[64*i:64*(i+1)]for i in range(4)],64);inv(M1.extract(range(4),[42,11,10,40]));reps={1:[{j:F.one}for j in range(4)],2:[{6:F.one,9:F.one},{7:F.one,13:F.one},{0:F.one},{5:-F.one},{3:F.one,12:F.one},{10:F.one}],3:[{j:F.one}for j in [42,11,10,40]]};coords={1:eye(4)}
L2=mat([[rr.get(j,F.zero)for j in range(16)]for rr in reps[2]],16);M2=mat([w[16*i:16*(i+1)]for i in range(16)],16);coords[2]=M2*L2.transpose()*inv(L2*M2*L2.transpose());assert(coords[2]*(L2*M2)).equals(M2)
M3=mat([w[4*i:4*(i+1)]for i in range(64)],4);coords[3]=M3*inv(M3.extract([42,11,10,40],range(4)))
for j,co in enumerate(w):
 if co and allowed(co.a.real*co.a.real+co.a.imag*co.a.imag)and allowed(co.a.den):
  word4=j;break
else:raise AssertionError('No unit top coefficient')
unit(w[word4].norm());reps[4]=[{word4:F.one}];coords[4]=mat([[co/w[word4]]for co in w],1);print('PRESCRIBED_GLOBAL_APOLAR_BASES_PASS',word4,flush=True)
coordinate_data={'representatives':reps,'coordinates':{j:M.data for j,M in coords.items()}}
result=certify(list(WW),F,sample,prime,spaces,points,filtration,9,unit_callback=unit,unit_pivot_search=True,coordinate_data=coordinate_data);norms=result.pop('pivot_norms');result['norm_count']=len(norms);result['rejected_pivots']=extra
witness={'scope':'UniformapolarKoszulfiltration;originalquadraticgenerationstillrequired','localization':'z*(z²-1)*(3z²-1)','points':[[str(co)for co in row]for row in points],'subspaces':{str(j):[[str(co)for co in row]for row in rows]for j,rows in spaces.items()},'filtration':filtration,'full':9,'result':result,'representatives':{str(n):[{str(j):str(co)for j,co in rr.items()}for rr in rows]for n,rows in reps.items()}};Path('work/2216_curve_native_open.json').write_text(json.dumps(witness,indent=2)+'\n');print('UNIFORM_APOLAR_KOSZUL_FILTRATION_PRESCRIBED_PASS',len(norms),flush=True)
