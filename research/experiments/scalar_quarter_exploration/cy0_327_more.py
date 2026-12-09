from pathlib import Path
p=Path('work/cy0_327_const_pf.py').read_text();a=p.index('for name,file,parnames,pt in ');b=p.index(':\n rec=',a)
names=['N3_bc_s0_'+str(i)+str(j) for i in (0,1) for j in (0,1)]
p=p[:a]+'for name,file,parnames,pt in '+repr([(n,'full','',{}) for n in names])+p[b:]
Path('work/cy0_327_bc_const_pf.py').write_text(p)
