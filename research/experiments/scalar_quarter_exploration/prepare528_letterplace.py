exec(open('work/513_normal_quadrics.py').read().split('rows=[]')[0])
names='abcd';rels=[]
for row in R:
 terms=[str(c)+'*'+names[j//4]+'*'+names[j%4]for j,c in enumerate(row)if c];rels.append('+'.join(terms))
script='ring r=1009,(a,b,c,d),dp;\ndef L=freeAlgebra(r,10);\nsetring L;\nideal I='+','.join(rels)+';\nideal G=twostd(I);\nprint("SIZE");size(G);\nfor(int j=1;j<=size(G);j++){print(deg(G[j]));}\nwrite("work/528_letterplace_basis.txt",string(G));\nquit;\n';Path('work/528_letterplace.sing').write_text(script)
