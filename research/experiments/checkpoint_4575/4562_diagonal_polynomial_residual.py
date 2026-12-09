from pathlib import Path
import io,struct,gzip,json,time,math
from flint import fmpq,fmpq_poly,nmod_poly,nmod_mat
st=time.monotonic();parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json'));f=io.BytesIO(gzip.decompress(Path(parent['source_export']).read_bytes()));r32=lambda:struct.unpack('<I',f.read(4))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x41533451 and ns==826 and nt==3;cols={};Z=fmpq_poly([])
for _ in range(ns+nt):
 key,n=struct.unpack('<II',f.read(8));col={}
 for _ in range(n):
  row,nn=struct.unpack('<QI',f.read(12));dd={}
  for _ in range(nn):
   e,a,b=struct.unpack('<IqQ',f.read(20));ex=(e&255)+((e>>8)&255);dd[ex]=dd.get(ex,fmpq(0))+fmpq(a,b)
  z=fmpq_poly([dd.get(j,fmpq(0))for j in range(max(dd,default=-1)+1)])
  if z:col[row]=z
 cols[key]=col
assert not f.read();rows={}
for key,col in cols.items():
 for row in col:rows.setdefault(row,set()).add(key)
for step,(key,rk,expected)in enumerate(parent['unit_pivots']):
 pivot=cols.pop(key);c=pivot[rk];assert c.degree()==0 and c[0];pivot={r:z/c[0]for r,z in pivot.items()};others=list(rows[rk]-{key})
 for r in pivot:rows[r].remove(key)
 for j in others:
  col=cols[j];factor=col[rk]
  for r,z in pivot.items():
   v=col.get(r,Z)-factor*z
   if v:col[r]=v;rows[r].add(j)
   elif r in col:del col[r];rows[r].remove(j)
sourcekeys=sorted(k for k in cols if k<1665);targets=[1665,1666,1667];rk=sorted({r for col in cols.values()for r in col});inv=json.load(open('work/4561_diagonal_necessity_bad_inventory.json'));gf=[r for r in inv['records'][0]['factors']if r['degree']==60][0];g=fmpq_poly([fmpq(c)for c in gf['coefficients']]);profiles=[]
for p in [1000000007,1000000009,1000000021,1000000033]:
 def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 roots=nmod_poly([mod(c)for c in g.coeffs()],p).roots()
 if roots:break
assert roots;at=int(roots[0][0]);assert nmod_poly([mod(c)for c in g.coeffs()],p)(at)==0
for a in [2,at]:
 M=nmod_mat([[mod(cols[k].get(r,Z)(fmpq(a)))for k in sourcekeys+targets]for r in rk],p);R,rank=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];spiv=[j for j in piv if j<len(sourcekeys)];tr=[i for i,j in enumerate(piv)if j>=len(sourcekeys)];members=[all(not R[i,len(sourcekeys)+j]for i in tr)for j in range(3)];B=nmod_mat([[M[i,j]for j in spiv]for i in range(len(rk))],p);E,rr=B.transpose().rref();rids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rr)];assert rr==len(spiv);det=int(nmod_mat([[B[i,j]for j in range(rr)]for i in rids],p).det());assert det;rec={'point':a,'prime':p,'source_rank':len(spiv),'augmented_rank':rank,'targets_member_GF_only':members,'source_basis_keys':[sourcekeys[j]for j in spiv],'minor_row_keys':[rk[i]for i in rids],'minor_determinant':det};profiles.append(rec);print({k:v for k,v in rec.items()if k not in ['source_basis_keys','minor_row_keys']},flush=True)
out={'status':'UNIVARIATE_EXACT_CONSTANT_PREFIX_AND_GF_MINOR_PROPOSALS','variable':'n','unit_pivots':482,'factor_60':gf,'source_keys':sourcekeys,'target_keys':targets,'row_keys':rk,'columns':{str(k):{str(r):[str(c)for c in z.coeffs()]for r,z in col.items()}for k,col in cols.items()},'profiles':profiles,'seconds':time.monotonic()-st};Path('work/4562_diagonal_polynomial_residual.json.gz').write_bytes(gzip.compress((json.dumps(out)+'\n').encode(),mtime=0));print('EXACT_PREFIX_SAVED',len(rk),len(sourcekeys),time.monotonic()-st)
