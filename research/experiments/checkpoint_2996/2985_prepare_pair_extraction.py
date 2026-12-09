from pathlib import Path
p=Path('work/2983_zero_restriction_cubic_extraction.py').read_text().replace('2983','2985').replace('>180','>240')
p=p.replace("basis=[];companions=[]",'''_functional_original=functional_for
def functional_for(row):
 coeffs=list(row.groups().values());common=None
 for c in coeffs:
  common=c.p if common is None else common.gcd(c.p)
  if common.total_degree()==0:break
 if common is None or common.total_degree()>0:return None
 return _functional_original(row)
basis=[];companions=[]''')
p=p.replace("if not found:print('BOUNDED_FUNCTIONAL_SEARCH_INCONCLUSIVE',flush=True);break",'''if not found:
   eligible=sorted((r for r in pending if r['last']==len(basis)),key=lambda v:len(v['row'].p))
   for aa,bb in itertools.combinations(eligible[:10],2):
    row=aa['row']+bb['row'];f=functional_for(row)
    if f is None:continue
    pivot,proof=f;add(row,aa['full']+bb['full'],pivot,{'origin':'pair_source_sum','sources':[aa['source'],bb['source']],'reductions':aa['reductions']+bb['reductions'],'normalization':one.encode(),'functional_proof':proof});found=True;print('ZERO_RESTRICTION_PAIR_FUNCTIONAL_ADDED',len(basis),time.monotonic()-stage,flush=True);break
  if not found:print('BOUNDED_FUNCTIONAL_SEARCH_INCONCLUSIVE',flush=True);break''')
p=p.replace("for trace,cubic in cubics:codec.dump_element", "for trace,cubic in cubics:codec.dump_element")
p=p.replace("pickle.dump({'roundtrips_exact':True,'cubic_count':len(cubics)},stream,protocol=5)",'''for z,f in zip(basis,companions):codec.dump_element(stream,z,verify=True,context=ctx);codec.dump_element(stream,f,verify=True,context=ctx)
 for rec in pending:
  pickle.dump({k:v for k,v in rec.items()if k not in ('row','full')},stream,protocol=5);codec.dump_element(stream,rec['row'],verify=True,context=ctx);codec.dump_element(stream,rec['full'],verify=True,context=ctx)
 pickle.dump({'roundtrips_exact':True,'cubic_count':len(cubics),'zero_basis_count':len(basis),'pending_count':len(pending)},stream,protocol=5)''')
Path('work/2985_pair_zero_restriction_cubic.py').write_text(p)
