#!/usr/bin/env python3
"""Exact five-dimensional H4 kernel and bounded integer P*m1 input.

Source preparation is separate from the unchanged field-degree64 Dixon
backend. No positive membership or AS conclusion is inferred here.
"""
import argparse,hashlib,itertools,json,math,time
from flint import fmpq,fmpq_poly,fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly
from sympy import prevprime
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import Field,SOURCE
from first_I_cyclotomic_closed_point_lift import pivots

def prepare(curve=15):
    start=time.monotonic();rec=next(r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H4'and r['curve']==curve);f=Field(rec);p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);scratch=ROOT/f'work/first_I_H4_kernel_F{curve}';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'integer_sources.json').exists(),'do not repeat completed input stage';geom=archive(SOURCE);k=f.k;A,B=f.A,f.B;D=f.mul(k,(f.mul(k+f.one,A)-f.mul(8*k+4,B))%f.G);N=-f.mul(8*k-2,B);u=f.at(N,p)*pow(f.at(D,p),-1,p.p)%p.p;E=[]
    for row in geom['matrix_E6x8']:
        rr=[]
        for text in row:
            q=f.homogeneous(text,5);q+=[f.zero]*(2-len(q));rr.append((f.mul(q[0],D)+f.mul(q[1],N))%f.G)
        E.append(rr)
    em=nmod_mat([[f.at(v,p)for v in row]for row in E],p.p);assert em.rank()==3;rows=pivots(em.transpose());Tpoint=nmod_mat([[em[i,j]for j in range(8)]for i in rows],p.p);cols=pivots(Tpoint);free=[j for j in range(8)if j not in cols];T=[[E[i][j]for j in cols]for i in rows];Delta=f.determinant(T);assert f.at(Delta,p);kernel=[[f.zero for j in range(5)]for i in range(8)]
    for h,variable in enumerate(free):
        kernel[variable][h]=Delta
        for j,pivot in enumerate(cols):kernel[pivot][h]=-f.determinant([[E[row][variable]if c==j else T[i][c]for c in range(3)]for i,row in enumerate(rows)])
    for row in E:
        for h in range(5):assert not sum((f.mul(row[j],kernel[j][h])for j in range(8)),f.zero)%f.G
    def integer_clear(values):
        den=math.lcm(*(int(v.denom())for v in values));nums=[fmpz_poly(v.numer())*(den//int(v.denom()))for v in values];content=math.gcd(*(abs(int(v.content()))for v in nums))or 1
        return[v//content for v in nums],str(fmpq(den,content))
    column_scales=[]
    for h in range(5):
        col,scale=integer_clear([kernel[i][h]for i in range(8)]);column_scales.append(scale)
        for i in range(8):kernel[i][h]=fmpq_poly(col[i])
    print('EXACT_H4_KERNEL_READY',curve,'degree',rec['field_degree'],'seconds',time.monotonic()-start,flush=True)
    n=5;zero_m=(0,)*n;m2=[tuple(ix.count(j)for j in range(n))for ix in itertools.combinations_with_replacement(range(n),2)];m4=[tuple(ix.count(j)for j in range(n))for ix in itertools.combinations_with_replacement(range(n),4)];mi={m:i for i,m in enumerate(m4)};images=[{tuple(int(i==j)for i in range(n)):v for j,v in enumerate(row)if v}for row in kernel];names=('m0','m1')+tuple('s'+str(i)for i in range(6));qc=fmpq_mpoly_ctx.get(names+('k','tau'));cache={(0,)*8:{zero_m:f.one}}
    def multiply(P,Q):
        out={}
        for a,c in P.items():
            for b,d in Q.items():m=tuple(x+y for x,y in zip(a,b));out[m]=out.get(m,f.zero)+f.mul(c,d)
        return{m:v%f.G for m,v in out.items()if v%f.G}
    def monomial_image(ex):
        if ex not in cache:
            j=next(i for i,v in enumerate(ex)if v);old=list(ex);old[j]-=1;cache[ex]=multiply(monomial_image(tuple(old)),images[j])
        return cache[ex]
    def restrict(text):
        poly=fmpq_mpoly(text,qc);TD=max(int(e[-1])for e in poly.to_dict());groups={}
        for e,c in poly.to_dict().items():groups[e[:8]]=groups.get(e[:8],f.zero)+c*f.parameter(int(e[8]),int(e[9]),TD)
        out={}
        for m,c in groups.items():
            for at,v in monomial_image(m).items():out[at]=out.get(at,f.zero)+f.mul(c,v)
        return{m:v%f.G for m,v in out.items()if v%f.G},TD
    # Select a small positive subset using only a finite lower-rank choice.
    qpoint=[]
    for text in geom['adapted_quadrics']:
        pp,_=restrict(text);qpoint.append({m:f.at(v,p)for m,v in pp.items()})
    order=sorted(range(15),key=lambda j:len(geom['adapted_quadrics'][j]));q2point=nmod_mat([[qpoint[j].get(m,0)for j in order]for m in m2],p.p);quadric_ids=[order[j]for j in pivots(q2point)];Q=[];scales=[];tau_powers=[]
    for j in quadric_ids:
        value,td=restrict(geom['adapted_quadrics'][j]);ordered=list(value);integers,scale=integer_clear([value[m]for m in ordered]);Q.append({m:v for m,v in zip(ordered,integers)if v});scales.append(scale);tau_powers.append(td)
    P,ptau=restrict(geom['adapted_P']);target=multiply(P,images[1]);assert target;ordered=list(target);integers,target_scale=integer_clear([target[m]for m in ordered]);target={mi[m]:v for m,v in zip(ordered,integers)if v};sources=[];layout=[]
    for j,q in enumerate(Q):
        for shift in m2:sources.append({mi[tuple(a+b for a,b in zip(m,shift))]:v for m,v in q.items()});layout.append({'original_Q':quadric_ids[j],'quadratic_monomial':list(shift)})
    g=fmpz_poly(rec['field_polynomial']);d=g.degree();maxbits=max(abs(int(c)).bit_length()for s in sources for v in s.values()for c in v.coeffs());data={'status':'EXACT_H4_KERNEL_INTEGER_INPUT_NOT_MEMBERSHIP','curve':curve,'field_polynomial':rec['field_polynomial'],'tau_numerator':rec['tau_numerator'],'tau_denominator':rec['tau_denominator'],'kernel_selected_rows':rows,'kernel_selected_columns':cols,'kernel_images':[[f.encode(v)for v in row]for row in kernel],'kernel_column_constant_scales':column_scales,'all30_kernel_components_exact':True,'source_quadric_ids':quadric_ids,'source_constant_scales':scales,'source_tau_B_powers':tau_powers,'target_constant_scale':target_scale,'target_tau_B_power':ptau,'source_layout':layout,'sources':[{str(i):list(map(int,v.coeffs()))for i,v in s.items()}for s in sources],'target':{str(i):list(map(int,v.coeffs()))for i,v in target.items()},'max_coefficient_bits':maxbits,'witness':rec['witness']};(scratch/'integer_sources.json').write_text(json.dumps(data)+'\n');print('H4_INTEGER_SOURCES',curve,'d',d,'quadrics',quadric_ids,'bits',maxbits,'seconds',time.monotonic()-start,flush=True)
    assert time.monotonic()-start<600,'600-second exact-source preparation gate'
    return data

def export(data,scratch=None):
    start=time.monotonic();curve=data['curve'];scratch=scratch or ROOT/f'work/first_I_H4_kernel_F{curve}';g=fmpz_poly(data['field_polynomial']);d=g.degree();assert d<=64,'unchanged original generic-NF degree64 gate';Z=fmpz_poly([]);S=[{int(i):fmpz_poly(v)for i,v in s.items()}for s in data['sources']];T={int(i):fmpz_poly(v)for i,v in data['target'].items()};p0=data['witness']['prime'];k0=data['witness']['reflected_point'][0];M=nmod_mat([[int(s.get(i,Z)(k0))%p0 for s in S]for i in range(70)],p0);weights=[sum(sum(bool(c)for c in v.coeffs())for v in s.values())for s in S];order=sorted(range(len(S)),key=lambda j:(weights[j],j));A=nmod_mat([[M[i,j]for j in order]for i in range(70)],p0);cols=[order[j]for j in pivots(A)];n=len(cols);assert n==59 and nmod_mat([row+[int(T.get(i,Z)(k0))%p0]for i,row in enumerate(M.tolist())],p0).rank()==n;rows=pivots(nmod_mat([[M[i,j]for i in range(70)]for j in cols],p0));trial=2**23;best=None
    for ix in range(64):
        trial=int(prevprime(trial));q=nmod_poly(g.coeffs(),trial)
        if q.degree()!=d:continue
        fs=list(q.factor()[1])
        if any(e!=1 for h,e in fs):continue
        score=max(h.degree()for h,e in fs)
        if best is None or score<best[0]:best=score,trial
        if score<=6:break
    assert best and best[0]<=64 and best[0]*n<=6000 and best[0]*n-5000<=1000
    prime=best[1];G=nmod_poly(g.coeffs(),prime);G*=pow(int(G.leading_coefficient()),-1,prime);factors=[h for h,e in G.factor()[1]];crt=[]
    for h in factors:
        q=G//h;gg,s,t=q.xgcd(h);assert gg.degree()==0;E=q*s*pow(int(gg[0]),-1,prime)%G
        for j in range(h.degree()):crt.append([int((E*nmod_poly([0]*j+[1],prime)%G)[a])for a in range(d)])
    terms=[];bounds=[0]*70
    for j,c in enumerate(cols):
        for i,v in S[c].items():
            for a,x in enumerate(v.coeffs()):
                if x:terms.append((i,j,a,int(x)));bounds[i]+=abs(int(x))
    assert len(terms)<=1000000;bound=max(sum(abs(int(c))for c in v.coeffs())for v in T.values())+2*prime*(max(bounds)+sum(abs(int(v))for v in g.coeffs()));assert bound.bit_length()<=4096,'unchanged GMP4096bit residual gate';out=scratch/'native';out.mkdir(exist_ok=True);md=2*d-2
    (out/'header.txt').write_text(f'{prime} 70 {n} {d} {md} 5000 4096 600 {len(terms)} {len(factors)}\n');(out/'g.txt').write_text(' '.join(map(str,g.coeffs()))+'\n');(out/'rows.txt').write_text(' '.join(map(str,rows))+'\n');(out/'source.txt').write_text(''.join(f'{i} {j} {a} {v}\n'for i,j,a,v in terms));(out/'rhs.txt').write_text(''.join(str(len(T.get(i,Z).coeffs()))+' '+' '.join(map(str,T.get(i,Z).coeffs()))+'\n'for i in range(70)));(out/'factors.txt').write_text(''.join(str(h.degree())+' '+' '.join(str(int(h[a]))for a in range(h.degree()+1))+'\n'for h in factors));(out/'crt.txt').write_text('\n'.join(' '.join(map(str,row))for row in crt)+'\n');meta={'status':'BOUNDED_H4_NF_INPUT_ONLY','selected_sources':cols,'selected_rows':rows,'prime':prime,'factor_degrees':[h.degree()for h in factors],'source_terms':len(terms),'integer_bound_bits':bound.bit_length(),'source_input_sha256':hashlib.sha256((scratch/'integer_sources.json').read_bytes()).hexdigest()};(scratch/'native_input.json').write_text(json.dumps(meta,indent=2)+'\n');print('H4_NATIVE_READY',meta,'seconds',time.monotonic()-start,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--curve',type=int,choices=[15,38],default=15);ap.add_argument('--export-cached',action='store_true');a=ap.parse_args();data=json.loads((ROOT/f'work/first_I_H4_kernel_F{a.curve}/integer_sources.json').read_text())if a.export_cached else prepare(a.curve);export(data)
