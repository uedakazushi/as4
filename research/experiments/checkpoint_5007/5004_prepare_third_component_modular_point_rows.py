from pathlib import Path
s=Path('work/5003_third_component_constant_pivot_preparation.py').read_text();anchor="exec(compile(text,'constant_pivot_point_quadratic','exec'))"
extra='''
oldrows='rows,pivs=echelon([[q.get(m,z) for m in mons] for q in polys],len(mons),F);'
newrows="""print('THIRD_POINT_POLY_COUNT',len(polys),len(mons),time.monotonic()-st,flush=True)
 def enc(v):
  if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return [enc(v.a),enc(v.b)]
 Path('work/5004_third_point_reduced_polynomials.json').write_text(json.dumps({'polynomials':[[[list(m),enc(v)]for m,v in q.items()]for q in polys]},indent=2)+'\\\\n')
 def size(v):
  if isinstance(v,GaussianMultivariateFraction):return sum(pp.total_degree()+len(pp.monoms())for pp in [v.real,v.imag,v.den])
  return size(v.a)+size(v.b)
 polys.sort(key=lambda q:sum(size(v)for v in q.values()))
 p=1009;im=int(S.sqrt_mod(-1,p,all_roots=True)[0])
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def ev(v,at,roots):
  if isinstance(v,GaussianMultivariateFraction):return(rat(v.real(at))+im*rat(v.imag(at)))*pow(rat(v.den(at)),-1,p)%p
  return(ev(v.a,at,roots[:-1])+roots[-1]*ev(v.b,at,roots[:-1]))%p
 chain=[];cur=F
 while hasattr(cur,'base'):chain.append(cur.square);cur=cur.base
 chain.reverse();sample=None
 for at in range(2,40):
  try:
   roots=[]
   for sq in chain:
    vals=S.sqrt_mod(ev(sq,at,roots),p,all_roots=True)
    if not vals or vals==[0]:raise ValueError('unsplit')
    roots.append(int(vals[0]))
   matrix=[[ev(q.get(m,z),at,roots)for m in mons]for q in polys];sample=(at,roots);break
  except(ValueError,ZeroDivisionError):continue
 assert sample
 mm=list(map(list,zip(*matrix)));selected=[];pivot=0
 for col in range(len(polys)):
  pos=next((i for i in range(pivot,len(mm))if mm[i][col]),None)
  if pos is None:continue
  mm[pivot],mm[pos]=mm[pos],mm[pivot];iv=pow(mm[pivot][col],-1,p);mm[pivot]=[v*iv%p for v in mm[pivot]]
  for i in range(len(mm)):
   if i!=pivot:
    co=mm[i][col];mm[i]=[(v-co*w)%p for v,w in zip(mm[i],mm[pivot])]
  selected.append(col);pivot+=1
  if pivot==len(mm):break
 print('THIRD_MODULAR_POINT_POLY_ROWS',sample,selected,time.monotonic()-st,flush=True)
 rows,pivs=echelon([[polys[i].get(m,z)for m in mons]for i in selected],len(mons),F);
 print('THIRD_EXACT_SELECTED_POINT_ROWS_REDUCED',len(pivs),time.monotonic()-st,flush=True)
 """
assert oldrows in text;text=text.replace(oldrows,newrows)
'''
assert anchor in s;s=s.replace(anchor,extra+'\n'+anchor).replace('5003_third_component_constant_pivot','5004_third_component_modular_rows');Path('work/5004_third_component_modular_rows_preparation.py').write_text(s)
