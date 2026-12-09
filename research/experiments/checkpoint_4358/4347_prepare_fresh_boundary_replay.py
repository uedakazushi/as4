from pathlib import Path
rows=[]
for name in ['work/4342_boundary_generic_pivots.txt','work/4343_boundary_continued_pivots.txt']:
 ls=Path(name).read_text().splitlines();_,n=map(int,ls[0].split());assert len(ls)==n+1;rows.extend([tuple(map(int,l.split()))for l in ls[1:]])
assert len(rows)==328 and len({a for a,b in rows})==328 and len({b for a,b in rows})==328;Path('work/4347_boundary_all328_pivots.txt').write_text('0 328\n'+''.join(str(a)+' '+str(b)+'\n'for a,b in rows))
