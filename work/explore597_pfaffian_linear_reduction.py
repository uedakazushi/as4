exec(open('work/explore596_full_pfaffian_generators.py').read().split("p=pf(tuple(range(6)))")[0])
from flint import nmod_mat
mons=sorted({mon for pp in polys for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};prime=1009;rows=[]
for pp in polys:
 row=[0]*len(mons)
 for mon,co in pp.terms():row[mi[mon]]=int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime
 rows.append(row)
print('SHAPE',len(rows),len(mons),flush=True);mat=nmod_mat(rows,prime);echelon,rank=mat.rref();out=[];degrees={}
for j in range(rank):
 row=[int(echelon[j,k])for k in range(len(mons))];first=next(k for k,v in enumerate(row)if v);deg=sum(mons[first]);degrees[deg]=degrees.get(deg,0)+1
 if deg<=2:out.append([(mons[k],str(v))for k,v in enumerate(row)if v])
print('RANK',rank,'DEGREES',degrees,'LOW',len(out),flush=True);Path('work/597_low_degree_pfaffians.json').write_text(json.dumps({'rank':rank,'degrees':degrees,'low_degree_rows':out},indent=2)+'\n')
