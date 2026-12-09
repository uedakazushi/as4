import json,re
from pathlib import Path
p=json.load(open('work/292_ss_chart.json'))
def subst(q):return re.sub(r'\by\b','(7)',re.sub(r'\bx\b','(2)',q.replace('**','^')))
script='ring r=0,('+','.join(p['variables'])+'),dp;short=0;option(redSB);degBound=4;\nideal I='+','.join(subst(q)for q in p['pfaffians'])+';\nideal H='+','.join(subst(q)for q in p['H'])+';\nideal G=std(I);print("GB_SIZE "+string(size(G)));int a,b;poly f;\nfor(a=1;a<=6;a++){for(b=1;b<=7;b++){f=reduce(H[a]*var(b),G);write("work/294_numeric_ann_nf.txt",string(a)+"|"+string(b)+"|"+string(f));}}\nquit;\n'
Path('work/294_numeric_ann.sing').write_text(script)
