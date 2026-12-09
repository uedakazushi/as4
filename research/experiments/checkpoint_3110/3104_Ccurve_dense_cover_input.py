from pathlib import Path
p=Path('work/3096_Ccurve_small_field_input.py').read_text();exec(compile(p[:p.index('mons=sorted')],'Ccurve616_residual_pool','exec'))
import random
sys.set_int_max_str_digits(0)
mons=sorted(set(m[:12]for r in pending for m in r['row'].p.monoms())|set(m[:12]for r in rs for m in r.p.monoms()));prime=1000000007;xx=3;pool=[];poolmeta=[]
for rec in pending:
 den=fmpz(1)
 for c in rec['row'].p.coeffs():den=den.lcm(c.denominator)
 pp=rec['row'].p*den;pool.append(pp);poolmeta.append({'source':rec.get('source'),'basis_source':rec.get('basis_source'),'reductions':rec['reductions'],'units':[rec['row'].x,rec['row'].e,list(rec['row'].loc)],'integer_denominator':str(den)})
rows=[]
for pp in pool:
 dd={}
 for m,c in pp.to_dict().items():assert c.denominator==1;dd[m[:12]]=(dd.get(m[:12],0)+int(c.numerator)*pow(xx,int(m[-2]),prime))%prime
 rows.append([dd.get(m,0)for m in mons])
R=nmod_mat(rows,prime);rank=int(R.rank());rng=random.Random(3104)
for trial in range(20):
 U=[[rng.randrange(2)for j in pool]for i in range(rank)];V=[[rng.randrange(2)for j in range(rank)]for m in mons];A=nmod_mat(U,prime)*R*nmod_mat(V,prime)
 if A.det():break
else:raise AssertionError('Failed to choose nonsingular dense polynomial projection')
print('DENSE_CCURVE_PROJECTION_SELECTED',rank,len(pool),len(mons),trial,time.monotonic()-start,flush=True)
ss=[sum((pool[j]for j,q in enumerate(row)if q),ctx.constant(0))for row in U];tt=[];targetden=[]
for r in rs:
 den=fmpz(1)
 for c in r.p.coeffs():den=den.lcm(c.denominator)
 tt.append(r.p*den);targetden.append(str(den))
fns=[[[[int(e)for e in m],V[k][j]]for k,m in enumerate(mons)if V[k][j]]for j in range(rank)];meta={'scope':'Ccurve source polynomial-INTEGER-representative sums; all3locREAL unitsF0=2xi-1,F1=xi+1,F2=xi-2; no new parameter inverse','rank':rank,'integer_source_pool':poolmeta,'row_combination_matrix':U,'coordinate_functionals':fns,'target_integer_denominators':targetden,'target_records':target_records,'basis_prefix':616,'full_necessary_DAG_count':len(allbasis),'selection_prime':prime,'selection_xi':xx,'selection_trial':trial}
with gzip.open('work/3104_Ccurve_dense_field_selected.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(meta,st,protocol=5)
 for pp in ss+tt:pickle.dump(codec.pack_polynomial(pp),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
Path('work/3104_Ccurve_dense_field_selected.json').write_text(json.dumps(meta,indent=2)+'\n');print('DENSE_CCURVE_INPUT_READY',time.monotonic()-start,flush=True)
