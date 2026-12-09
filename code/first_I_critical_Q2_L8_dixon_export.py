#!/usr/bin/env python3
"""Integer input for a new degree2 critical PA0 field solve,all710 sources.

The field is Q[k]/(3k2+4k-1),tau=12k+4. Every source is specialized exactly,
cleared by a rational integer column unit,and represented in basis1,k.
Native theta is identically0 (ell0=0,ell1=1);no parameter is approximated.
"""
import hashlib,json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,nmod_poly,nmod_mat
from sympy import prevprime
from first_I_reflected_regular_points import ROOT
from first_I_degree4_rank_syzygies import sources,MONS,MI
from first_I_pencil_boundary_field import Field
from first_I_other_curves_rank_bound import extra_pfaffians
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive


def export():
    start=time.monotonic();scratch=ROOT/'work/first_I_critical_Q2_L8_dixon';scratch.mkdir(exist_ok=True)
    assert not(scratch/'input.json').exists(),'do not repeat completed/stopped critical Dixon input'
    def expired(a,b):raise TimeoutError('120-second critical Dixon input')
    signal.signal(signal.SIGALRM,expired);signal.alarm(120);spec,data=sources(scratch/'raw')
    F=Field({'field_polynomial':[-1,4,3],'tau_numerator':[4,12],'tau_denominator':[1]});cache={}
    def coefficient(ts):
        if ts not in cache:cache[ts]=sum((c*F.mul(F.power(F.k,int(a)),F.power(F.A,int(b)))for a,b,c in ts),F.zero)%F.G
        return cache[ts]
    columns=[{at:coefficient(ts)for at,ts in source.items()if coefficient(ts)}for source in data[:708]]
    ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
    for text in extra_pfaffians(scratch/'raw'):
        grouped={}
        for e,c in fmpq_mpoly(text,ctx).to_dict().items():grouped.setdefault(MI[4][e[:9]],[]).append((e[9],e[10],c))
        columns.append({at:coefficient(tuple(ts))for at,ts in grouped.items()if coefficient(tuple(ts))})
    assert len(columns)==710
    target={}
    for text,source in zip(spec['A0']['linear_coefficients'],data[708:717]):
        p=fmpq_mpoly(text,F.qc);a=coefficient(tuple((i,j,c)for(i,j,u),c in p.to_dict().items()if not u))
        assert not any(u for i,j,u in p.to_dict())
        for at,ts in source.items():target[at]=(target.get(at,F.zero)+F.mul(a,coefficient(ts)))%F.G
    target={at:c for at,c in target.items()if c}
    def primitive(source):
        den=math.lcm(*(int(v.denominator)for q in source.values()for v in q.coeffs()))if source else 1
        values={at:[int(q[i]*den)for i in range(2)]for at,q in source.items()};content=math.gcd(*(v for pair in values.values()for v in pair))if values else 1
        assert content>0
        return {at:[v//content for v in pair]for at,pair in values.items()},[den,content]
    normal=[];scales=[]
    for source in columns:
        q,s=primitive(source);normal.append(q);scales.append(s)
    rhs,target_scale=primitive(target);order=sorted(range(710),key=lambda j:(sum(bool(c)for pair in normal[j].values()for c in pair),j))
    def matrix(cols,k,p):
        M=nmod_mat(495,len(cols),p)
        for jj,col in enumerate(cols):
            for at,(a,b)in normal[col].items():M[at,jj]=(a+b*k)%p
        return M
    trial=2**23;found=None;g=fmpz_poly([-1,4,3])
    for _ in range(64):
        trial=int(prevprime(trial));ff=nmod_poly(g.coeffs(),trial).factor()[1]
        if len(ff)!=2 or any(h.degree()!=1 or e!=1 for h,e in ff):continue
        roots=sorted(-int(h[0])*pow(int(h[1]),-1,trial)%trial for h,e in ff)
        M=matrix(order,roots[0],trial);R,rank=M.rref();assert rank<=495
        cols=[order[next(j for j in range(710)if R[i,j])]for i in range(rank)]
        T=matrix(cols,roots[0],trial);RR,rr=T.transpose().rref();assert rr==rank;rows=[next(j for j in range(495)if RR[i,j])for i in range(rank)]
        witnesses=[];ok=True
        for k in roots:
            Q=matrix(cols,k,trial);A=nmod_mat([[Q[i,j]for j in range(rank)]for i in rows],trial);det=int(A.det())
            if not det:ok=False;break
            b=nmod_mat([[(rhs.get(i,[0,0])[0]+rhs.get(i,[0,0])[1]*k)%trial]for i in rows],trial);w=A.inv()*b
            actual=Q*w;expected=[(rhs.get(i,[0,0])[0]+rhs.get(i,[0,0])[1]*k)%trial for i in range(495)]
            if any(int(actual[i,0])!=expected[i]for i in range(495)):ok=False;break
            witnesses.append({'prime':trial,'k':k,'tau':(12*k+4)%trial,'selected_rank':rank,'actual_square_minor':det,'all495_target_rows_consistent_modp':True})
        if ok:found=trial,roots,cols,rows,witnesses;break
    assert found,'bounded64-prime consistent native profile not found'
    p,roots,cols,rows,witnesses=found;n=len(cols);terms=[];rowbound=[0]*495
    for jj,col in enumerate(cols):
        for at,pair in normal[col].items():
            for a,c in enumerate(pair):
                if c:terms.append((at,jj,a,0,c));rowbound[at]+=abs(c)
    assert n<=500 and len(terms)<=1000000
    rhsbound=max(sum(map(abs,pair))for pair in rhs.values());bound=rhsbound+2*p*(max(rowbound)+sum(map(abs,[-1,4,3]))+1);assert bound.bit_length()<=4096
    native=scratch/'native';native.mkdir(exist_ok=True)
    (native/'header.txt').write_text(f'{p} 495 {n} 2 3 5000 4096 600 {len(terms)} 2\n');(native/'g.txt').write_text('-1 4 3\n');(native/'ell.txt').write_text('1 0\n1 1\n');(native/'rows.txt').write_text(' '.join(map(str,rows))+'\n')
    (native/'source.txt').write_text(''.join(' '.join(map(str,t))+'\n'for t in terms));(native/'rhs.txt').write_text(''.join('2 '+' '.join(map(str,rhs.get(i,[0,0])))+'\n0\n'for i in range(495)))
    (native/'factors.txt').write_text(''.join(f'1 {(-k)%p} 1\n'for k in roots));crt=[]
    for k,other in[(roots[0],roots[1]),(roots[1],roots[0])]:iv=pow((k-other)%p,-1,p);crt.append([(-other*iv)%p,iv])
    (native/'crt.txt').write_text('\n'.join(' '.join(str(crt[j][i])for j in range(2))for i in range(2))+'\n')
    report={'status':'EXACT_INTEGER_CRITICAL_DIXON_INPUT_ONLY_NOT_MEMBERSHIP','field_record':F.record,'actual_source_count':710,'selected_source_indices':cols,'selected_rows':rows,
      'all_source_integer_unit_scalings':scales,'target_integer_unit_scaling':target_scale,'selected_integer_sources':[{str(at):pair for at,pair in normal[j].items()}for j in cols],
      'integer_target':{str(at):pair for at,pair in rhs.items()},'finite_consistency_only':witnesses,'native_theta_relation':[0,1],
      'source_terms':len(terms),'integer_residual_bound_bits':bound.bit_length(),'fresh_original_source_sha256':spec['fresh_source_sha256'],
      'input_file_sha256':{q.name:hashlib.sha256(q.read_bytes()).hexdigest()for q in native.iterdir()if q.is_file()}}
    signal.alarm(0);assert time.monotonic()-start<120;(scratch/'input.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_critical_Q2_L8_dixon_input.json.gz',report)
    print('CRITICAL_DIXON710_INPUT_READY','rank',n,'terms',len(terms),'boundbits',bound.bit_length(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':export()
