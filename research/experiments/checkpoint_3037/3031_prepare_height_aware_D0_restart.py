from pathlib import Path
p=Path('work/3025_D0_univariate_unit_module.py').read_text();clean=Path('work/3030_clean_D0_univariate_unit_module.py').read_text();a=clean.index("with gzip.open('work/2979_native_basis609.binary.gz','rb')as stream:original");b=clean.index('stage=time.monotonic()',a);special=clean[a:b];a=clean.index('def scalar_cost(');b=clean.index('def add(',a);helpers=clean[a:b]
pos=p.index("pending=[{'source':i,'row':p");p=p[:pos]+special+helpers+'''frequencies={}
for row in sources:
 for m in set(mon[:12]for mon in row.p.monoms()):frequencies[m]=frequencies.get(m,0)+1
def numerical_height(c):
 q=c.p.leading_coefficient();return max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())
def normalization_cost(mon,c):
 h=numerical_height(c);degree=abs(c.x)+sum(abs(v)for v in c.loc)+c.p.total_degree();return(h+4*degree,h,frequencies.get(mon,9999),degree,len(c.p),tuple(-v for v in mon))
'''+p[pos:]
old="mon,co=min(units,key=lambda v:(len(v[1].p),abs(v[1].x)+sum(abs(a)for a in v[1].loc),v[0]));";new="mon,co=min(units,key=lambda v:normalization_cost(v[0],v[1]));";assert old in p;p=p.replace(old,new)
a=p.index(' if len(basis)==before:');b=p.index('summary=save()',a)
p=p[:a]+''' if len(basis)==before:
  eligible=sorted((r for r in pending if r['last']==len(basis)),key=lambda r:len(r['row'].p));selected=choose_pivot(eligible)
  if selected is None:print('HEIGHT_AWARE_D0_BOUNDED_PIVOT_SEARCH_INCONCLUSIVE',len(eligible),flush=True);break
  cost,row,pivot,node,rec=selected;add(row,pivot,node)
  if rec is not None:done.add(rec['source']);pending.remove(rec)
'''+p[b:]
p=p.replace('3025','3031').replace("'status':'EXACT_D0_UNIVARIATE_XI_XI_MINUS2_UNIT_MODULE_EXPLORATION'","'status':'EXACT_D0_HEIGHT_AWARE_XI_XI_MINUS2_UNIT_MODULE_EXPLORATION','selection':'QQ bit height plus parameter degree; known cubic functional and coordinate column Bezout prioritized'")
Path('work/3031_height_aware_D0_univariate_module.py').write_text(p)
