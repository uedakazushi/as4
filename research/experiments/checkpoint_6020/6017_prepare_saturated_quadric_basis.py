from pathlib import Path
import json,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
m=json.load(open('work/5889_double_surface_conditional_model.json'));oc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));mons=sorted({tuple(word.count(i)for i in range(9))for word in itertools.combinations_with_replacement(range(9),2)});where={e:i for i,e in enumerate(mons)};rows=[]
for text in m['quadrics']:
 entries=[{}for _ in mons]
 for ex,c in fmpq_mpoly(text,oc).to_dict().items():entries[where[ex[:9]]][ex[9:]]=c
 rows.append([str(pc.from_dict(d))for d in entries])
for characteristic,name in[(0,'QQ'),(469762049,'GF')]:
 text='ring R=('+str(characteristic)+',k),(tau),dp;\nshort=0;\nmodule A='+',\n'.join('['+','.join(row)+']'for row in rows)+';\nmatrix AM=A;\nmatrix AT=transpose(AM);\nmodule ATm=AT;\nprint("QUADRIC_SATURATION_INPUT_15x45");\nmodule N=syz(ATm);\nmatrix NM=N;\nprint("LEFT_NULLSPACE_COMPLETE_ROWS="+string(nrows(NM))+"_COLS="+string(ncols(NM)));\nmatrix NT=transpose(NM);\nmodule NTm=NT;\nmodule B=syz(NTm);\nmatrix BM=B;\nprint("DOUBLE_KERNEL_COMPLETE_ROWS="+string(nrows(BM))+"_COLS="+string(ncols(BM)));\nint i;int j;int d;poly f;number co;\nfor(i=1;i<=nrows(NM);i++){for(j=1;j<=ncols(NM);j++){f=NM[i,j];while(f!=0){d=deg(leadmonom(f));co=leadcoef(f);print("N|"+string(i)+"|"+string(j)+"|"+string(d)+"|"+string(numerator(co))+"|"+string(denominator(co)));f=f-lead(f);}}}\nfor(i=1;i<=nrows(BM);i++){for(j=1;j<=ncols(BM);j++){f=BM[i,j];while(f!=0){d=deg(leadmonom(f));co=leadcoef(f);print("B|"+string(i)+"|"+string(j)+"|"+string(d)+"|"+string(numerator(co))+"|"+string(denominator(co)));f=f-lead(f);}}}\nprint("QUADRIC_DOUBLE_KERNEL_EXPORT_COMPLETE");\nquit;\n';Path('work/6017_quadric_saturated_basis_'+name+'.sing').write_text(text)
Path('work/6017_quadric_monomial_rows.json').write_text(json.dumps({'status':'DOUBLE_KERNEL_INPUT_ONLY','monomials':mons,'source_quadrics_parameter_rows':rows},indent=2)+'\n');print('PREPARED_QQ_AND_GF_DOUBLE_KERNEL_15x45')
