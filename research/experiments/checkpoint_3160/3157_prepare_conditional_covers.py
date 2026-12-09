from pathlib import Path
base=Path('work/3154_conditional7_QQ_lift.py').read_text()
for num,ring,reverse in [(3157,'(v0,v2,v5,hh,v9),dp',False),(3158,'(v5,v2,v0,hh,v9),lp',True)]:
 p=base.replace('3154',str(num));needle="exec(compile(prefix,'conditional7_polynomial_sources','exec'))";addition="\norder=sorted(range(len(polys)),key=lambda i:(max(sum(m[:12])for m in polys[i].monoms()),len(polys[i]),i),reverse="+str(reverse)+")\npolys=[polys[i]for i in order];descriptors=[descriptors[i]for i in order]\n";assert p.count(needle)==1;p=p.replace(needle,needle+addition).replace('(hh,v0,v2,v5,v9),dp',ring);Path('work/'+str(num)+'_conditional7_QQ_lift.py').write_text(p)
