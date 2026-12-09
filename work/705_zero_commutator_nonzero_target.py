exec(open('work/677_probe_finite_projection_rank.py').read().split('for char in (1009,0):')[0])
def sub(q):return q.compose(v[0],R.zero).compose(v[1],R.zero).compose(v[8],2+2*v[10]-v[11]+2*v[14])
equations={}
for qq in gens.values():
 q=sub(qq)
 if q:q=q.monic();equations[tuple(q.terms())]=q
pp=sub(p);used=[str(x)for j,x in enumerate(v)if j not in(0,1,8)]+['h'];script='ring r=0,('+','.join(used)+'),dp;\nideal J='+','.join(str(q).replace('**','^')for q in equations.values())+',h*('+str(pp).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("work/705_zero_r_nonzero_basis.txt",string(G));print("COMPLETED");quit;\n';Path('work/705_zero_r_nonzero.sing').write_text(script)
r=Path('work/run702_one.py').read_text().replace('work/701_curv211_one.sing','work/705_zero_r_nonzero.sing').replace('work/702_curv211_one.log','work/706_zero_r_nonzero.log').replace('work/702_curv211_one_report.json','work/706_zero_r_nonzero_report.json');Path('work/run706_zero_r_nonzero.py').write_text(r)
