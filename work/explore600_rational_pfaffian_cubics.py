exec(open('work/explore596_full_pfaffian_generators.py').read().split("p=pf(tuple(range(6)))")[0])
from flint import fmpq_mat,fmpq
mons=sorted({mon for pp in polys for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};rows=[]
for j,pp in enumerate(polys):
 row=[0]*(len(mons)+len(polys));row[len(mons)+j]=1
 for mon,co in pp.terms():row[mi[mon]]=fmpq(str(co))
 rows.append(row)
print('SHAPE',len(rows),len(rows[0]),flush=True);mat=fmpq_mat(rows);echelon,rank=mat.rref();assert rank==495;out=[];cubs=[]
for j in range(rank):
 first=next(k for k in range(len(mons))if echelon[j,k]);deg=sum(mons[first])
 if deg<4:
  pp=RR.from_dict({mons[k]:RR.domain.from_sympy(s.Rational(str(echelon[j,k])))for k in range(len(mons))if echelon[j,k]});co=[RR.domain.from_sympy(s.Rational(str(echelon[j,len(mons)+k])))for k in range(len(polys))];assert sum((v*p for v,p in zip(co,polys)),RR.zero)==pp;cubs.append(pp);out.append({'polynomial':fmt(pp),'coefficients':[(k,str(v))for k,v in enumerate(co)if v]})
print('CUBICS',len(cubs),[(len(p),fmt(p))for p in cubs],flush=True);Path('work/600_cubic_derivations.json').write_text(json.dumps(out,indent=2)+'\n');script=Path('work/598_full_pfaffians_rational.sing').read_text();script=script.replace('ideal J=','ideal J='+','.join(fmt(p)for p in cubs)+',').replace('598_full_pfaffians_rational_basis','600_rational_cubics_basis');Path('work/600_rational_cubics.sing').write_text(script)
