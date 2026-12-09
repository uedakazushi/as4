from pathlib import Path
exec(Path('work/5535_K_deformation_alternate_minors.py').read_text().split('result=certify(')[0])
P=S.Matrix([[1,0,0,1],[0,1,0,0],[0,0,1,0],[2,0,0,-2]]);PI=P.inv();mats=[[[F(P[i,j])for j in range(4)]for i in range(4)],[[F(PI[i,j])for j in range(4)]for i in range(4)]]
@functools.cache
def expand(word,degree,which):
 if degree==0:return {0:F.one}
 pre,last=divmod(word,4);out={}
 for w,co in expand(pre,degree-1,which).items():
  for j in range(4):
   c=co*mats[which][j][last]
   if c:out[4*w+j]=c
 return out
olddata=Qdata;newdata={'representatives':{},'coordinates':{}}
for degree,rows in olddata['coordinates'].items():
 newdata['coordinates'][degree]=[[sum((Q(co)*rows[w][j]for w,co in expand(word,degree,0).items()),Q.zero)for j in range(len(rows[0]))]for word in range(4**degree)]
for degree,rows in olddata['representatives'].items():
 out=[]
 for row in rows:
  dd={}
  for w,co in row.items():
   for nw,c in expand(w,degree,1).items():dd[nw]=dd.get(nw,Q.zero)+co*c
  out.append({w:c for w,c in dd.items()if c})
 newdata['representatives'][degree]=out
Qdata=newdata;W=[row[0]for row in Qdata['coordinates'][4]];points=[[sum((Q(mats[1][j][i])*pt[i]for i in range(4)),Q.zero)for j in range(4)]for pt in points];spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
print('CONSTANT_GL4_APOLAR_COORDINATES_TRANSFORMED',time.monotonic()-st,flush=True)
result=certify(W,Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata,unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms')
print('PASS_PRECONDITIONED_EXACT_MINORS_ALL_EIGHT_BAD_CURVES',len(norms),len(result['basis_trace']),rejected[0],time.monotonic()-st,flush=True)
Path('work/5536_K_deformation_preconditioned_minors.json').write_text(json.dumps({'status':'PASS_PRECONDITIONED_EXACT_MINORS_UNITS_AT_ALL_EIGHT_GENERIC_BAD_CURVES','P':str(P),'finite_filtration':result,'target_factors':list(map(str,targets)),'rejected_norms':rejected[0],'norms':[[str(v.real),str(v.imag),str(v.den)]for v in norms],'seconds':time.monotonic()-st},indent=2)+'\n')
