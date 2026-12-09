from pathlib import Path
s=Path('work/7350_multprime_global_polynomial_covector_search.py').read_text()
s=s.replace("coefficient_rows=nrows;A=nmod_mat(nrows+len(finite['keys']),nv,P)", """coefficient_rows=nrows
point_report=json.load(open('work/7370_actual_five_exact_points.json'));assert point_report['status'].startswith('PASS_')and point_report['input_raw_sha256']=='b308d4fd7f40914112ae74e1f693a8a1aebe1b749589340cca63dabf28a27dc2'
point_paths=['work/7348_actual_exact_QQ_closed_matrix.bin.gz']+[x['cache']for x in point_report['points']]
A=nmod_mat(nrows+len(finite['keys'])*len(point_paths),nv,P)""")
a=s.index("K=finite['kappa'];T=finite['tau'];point_source=");b=s.index("print('BEGIN_EXACT_MODULAR_NULLSPACE'",a)
s=s[:a]+"""point_source=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(point_source[point_source.index('def decodepoint('):point_source.index('\\ndef encode(')]);closed_points=[]
for point_index,path in enumerate(point_paths):
 K,T,PNS,PNT,point_values,point_words=decodepoint(path);assert(PNS,PNT)==(634,3)and point_words==words and set(point_values)==set(finite['keys'])
 sv=[K,T,T-2,T-4,K*K-K*T+2*K+1,K-1,K+1,(K+5)*T-6*K+6,(5*K+1)*T+6*K-6,K-2,2*K-1,K-8,8*K-1,K-3,3*K-1];assert all(x%P for x in sv);mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in monomials];closed_points.append([K,T])
 for i,w in enumerate(words):
  q,e=weights[w];g=qmod(q)
  for f,power in zip(sv,e):g=g*pow(f,power,P)%P
  for j,key in enumerate(finite['keys']):
   v=g*qmod(point_values[key].get(w,Fraction(0)))%P
   for mb,m in enumerate(mv):A[nrows+point_index*len(finite['keys'])+j,i*nm+mb]=v*m%P
 print('EXACT_CLOSED_POINT_ADDED',K,T,flush=True)
"""+s[b:]
s=s.replace("finite_full_augmented_constraint_rows=len(finite['keys'])", "closed_points=closed_points,finite_full_augmented_constraint_rows=len(finite['keys'])*len(point_paths),point_input_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in point_paths}")
s=s.replace('plus full actual augmented finite-point constraints.', 'plus full actual augmented exact QQ constraints at six admissible parameter points.')
Path('work/7371_multi_point_global_covector_search.py').write_text(s)
