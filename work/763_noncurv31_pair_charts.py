exec(open('work/677_probe_finite_projection_rank.py').read().split('for char in (1009,0):')[0])
cases={'F1_Qsame':{0:1,1:0,6:0,2:1,7:0,11:0,3:0,4:0},'F1_Qother':{0:1,1:0,6:0,2:0,7:0,11:1,12:0,13:0},'F2_Qpure':{0:0,1:1,6:0,2:1,7:0,11:0,3:0,4:0},'F2_Qmixed':{0:0,1:1,6:0,2:1,7:2,11:1,3:0,4:0},'F0_Qrank1':{0:0,1:0,6:0,2:1,7:0,11:0,3:0,4:0},'F0_Qrank2':{0:0,1:0,6:0,2:0,7:1,11:0,8:0,9:0}}
for name,su in cases.items():
 def sub(q):
  out=R.zero
  for mm,co in q.items():
   c=co
   for j,val in su.items():c*=val**mm[j]
   if c:out+=R.from_dict({tuple(0 if j in su else e for j,e in enumerate(mm)):c})
  return out
 equations={}
 for qq in gens.values():
  q=sub(qq)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pp=sub(p);targets=[sub(C[6][j])for j in range(6)];used=[str(x)for j,x in enumerate(v)if j not in su]+['h'];prefix=f'work/763_noncurv31_{name}'
 script='ring r=0,('+','.join(used)+'),dp;\nideal J='+','.join(str(q).replace('**','^')for q in equations.values())+',h*('+str(pp).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);ideal T='+','.join(str(q).replace('**','^')for q in targets)+';print("TARGET_RED");reduce(T,G);write("'+prefix+'_basis.txt",string(G));print("COMPLETED");quit;\n'
 Path(prefix+'.sing').write_text(script)
print('ADDITIVE_CHARTS_GENERATED',flush=True)
