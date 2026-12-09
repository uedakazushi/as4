from pathlib import Path
prefix=Path('work/2994_DLC_localized_zero_module.py').read_text().split("with gzip.open('work/2992_iterated_cubic.binary.gz'")[0]
exec(compile(prefix,'localized_arithmetic','exec'))
import runpy,hashlib
cp=Path('certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules_certificate.json');previous=cp.read_bytes()
try:v=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules.py')
finally:cp.write_bytes(previous)
assert ctx==v['ctx'];nn=v['native'];raw=[p for ix,p in nn['sources']];zraw=v['rsource'];fraw=v['fsource'];K=v['K'];oldB=[Laurent(b.p,b.x,b.e)for b in v['B']]
parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());assert parent['source_common_eta_power']==K;Z=[];F=[]
def origin(n):
 if n['origin']=='original_Pf':return zraw[n['source']],fraw[n['source']]
 i,j=n['parents'];a=fmpq_mpoly(n['first_multiplier'],ctx);b=fmpq_mpoly(n['second_multiplier'],ctx);return a*Z[i]+b*Z[j],a*F[i]+b*F[j]
for i,n in enumerate(parent['basis_derivation_DAG']):
 z,f=origin(n)
 for j,p in n['reductions']:assert 0<=j<i;q=fmpq_mpoly(p,ctx);z=z-q*Z[j];f=f-q*F[j]
 co=fmpq(n['monic_divisor']);z=z/co;f=f/co;assert z and z.leading_coefficient()==1;assert ctx.from_dict({m:c for m,c in f.to_dict().items()if m[11]==0})==g[-1]**K*z;Z.append(z);F.append(f)
selected=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());extra=[]
for rec in selected['selected']:
 n=parent['nonzero_chart_equations'][rec['equation_index']];z,f=origin(n['derivation'])
 for j,p in n['derivation']['reductions']:q=fmpq_mpoly(p,ctx);z=z-q*Z[j];f=f-q*F[j]
 p=fmpq_mpoly(n['divided_equation'],ctx);assert not z and n['u11_valuation']==1 and n['compact_degree']==4;assert f==fmpq(n['removed_rational_leading_coefficient'])*g[11]*g[-1]**n['removed_eta_power']*p;extra.append(Laurent(p))
print('FRESH_ORIGINAL_ALL13_S_TIMES_QUARTICS_IN_I5_PASS',len(Z),len(extra),time.monotonic()-start,flush=True)
sources=[]
for p in raw:
 ep=int(p.term_content().monoms()[0][-1]);sources.append(Laurent(p//g[-1]**ep))
for C in oldB:
 for j in range(12):sources.append(C*Laurent(g[j]))
sources.extend(extra);assert len(sources)==700;Q=json.loads(Path('work/2972_functional_quartic_module.json').read_text());fullbasis=[]
for i,n in enumerate(Q['basis_DAG']):
 if i<464:row=Laurent(v['F'][i].p,v['F'][i].x,v['F'][i].e-K)
 elif i<480:row=oldB[i-464]*Laurent(g[11])
 else:
  assert n['origin']in ['source','pair_source_sum'];row=sum((sources[j]for j in n.get('sources',[n.get('source')])),zerolp)
  for j,q in n['reductions']:assert 0<=j<i;co=decode(q);assert all(not any(m[:12])for m in co.p.monoms());row=row-co*fullbasis[j]
  if 'unit_normalization'in n:scale=decode(n['unit_normalization']);assert scale.unit();row=row*scale
  assert not(evaluate(row,decpivot(n['pivot']))-one)
 fullbasis.append(row)
assert len(fullbasis)==609;print('FRESH_ORIGINAL_FULL609_NECESSARY_ROWS_PASS',time.monotonic()-start,flush=True)
D=json.loads(Path('work/2994_iterated_cubic_extraction.json').read_text());zero_full=[];zero_pivots=[]
for i,n in enumerate(D['zero_basis_DAG']):
 assert n['origin']in ['source','pair_source_sum'];row=sum((fullbasis[j]for j in n.get('sources',[n.get('source')])),zerolp)
 for j,q in n['reductions']:assert 0<=j<i;row=row-decode(q)*zero_full[j]
 scale=decode(n['normalization']);assert scale.unit();row=row*scale;pivot=decpivot(n['pivot']);assert not(evaluate(row,pivot)-one);zero_full.append(row);zero_pivots.append(pivot)
additional=[]
for n in D['cubic_DAG']:
 row=fullbasis[n['source']]
 for j,q in n['reductions']:row=row-decode(q)*zero_full[j]
 assert row and all(m[11]>0 for m in row.p.monoms());additional.append(Laurent(row.p//g[11],row.x,row.e,row.loc))
assert len(additional)==33;print('FRESH_ORIGINAL33_SECOND_COLON_CUBICS_PASS',time.monotonic()-start,flush=True)
Cdata=json.loads(Path('work/2998_compressed_cubic_module.json').read_text());basis=[];pivots=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as stream:
 header=pickle.load(stream)
 for i,n in enumerate(Cdata['basis_DAG']):
  if i<16:row=oldB[i]
  else:
   row=additional[n['source']]
   for j,q in n['reductions']:assert 0<=j<i;row=row-decode(q)*basis[j]
   scale=decode(n['unit_normalization']);assert scale.unit();row=row*scale
  pivot=decpivot(n['pivot']);assert not(evaluate(row,pivot)-one)and all(not evaluate(row,p)for p in pivots);packed,x,e,loc=pickle.load(stream);expected=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);assert not(row-expected);basis.append(row);pivots.append(pivot)
 assert pickle.load(stream)['roundtrips_exact']
assert len(basis)==49;report={'status':'PASS_FRESH_ORIGINAL_49_INDEPENDENT_SECOND_COLON_CUBICS_ON_DLC_UNITS','scope':'R localized only xi,eta,D=xi²-4eta,L=eta-xi+1,C=9eta-2xi²-xi+1. All49S² cubics in originalI5; old16areoriginalone-colon basis. Necessary for originalS-nonzero candidates, noP inverse. No completeness or exactsecond-colonrank49 claim.','original_kernel_descent_identities':792,'original_Pfaffians':495,'extra_quartic_witness_nodes':len(Z),'selected_S_quartic_I5_identities':len(extra),'full609_DAG_nodes':len(fullbasis),'zero_restriction_nodes':len(zero_full),'new_second_colon_cubics':len(additional),'independent_cubic_unit_block_rank':49,'only_additional_parameter_units':['D','L','C'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};Path('work/3007_fresh_original_49_cubic_replay.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
