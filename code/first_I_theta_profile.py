#!/usr/bin/env python3
"""Original columns in the monic quadratic theta presentation.

theta=a*tau, theta^2+b*theta+a*c=0. Keep two INTEGER polynomial
components instead of reducing every coefficient to a dense number-field
polynomial. Only contents coprime to the actual g may be removed.
"""
import argparse,itertools,json,math,struct,time
from flint import fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,prepare
from first_I_other_curves_rank_bound import extra_pfaffians
from first_I_quadratic_scalar_norms import intersection,parameters

def profile(scratch,pole='C1',curve=38,aggregate=False):
    start=time.monotonic();record,A,B,norm=intersection(pole,curve)
    g=fmpz_poly(next(f['polynomial']for f in record['factors']if f['degree']>3));assert g.degree()<=(128 if aggregate else 64),'field input degree gate'
    a,b,c=parameters(pole);x=fmpz_poly([0,1]);Z=fmpz_poly([]);O=fmpz_poly([1]);powers=[(O,Z)];cache={}
    spec=prepare(scratch/'raw');base=scratch/'raw';payload=(base/'work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16
    mons=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)];mi={m:i for i,m in enumerate(mons)}
    def param(i,j,D):
        key=i,j,D
        if key not in cache:
            while len(powers)<=j:
                u,v=powers[-1];powers.append((-a*c*v,u-b*v))
            h=x**i*a**(D-j);u,v=powers[j];cache[key]=(h*u,h*v)
        return cache[key]
    def make(terms,D):
        out={}
        for row,i,j,coef in terms:
            u,v=param(i,j,D);q,t=out.get(row,(Z,Z));out[row]=q+coef*u,t+coef*v
        return {row:pair for row,pair in out.items()if any(pair)}
    original_terms=[];clears=[]
    for index in range(717):
        key,cells=struct.unpack_from('<II',payload,pos);pos+=8;terms=[]
        for _ in range(cells):
            word,nt=struct.unpack_from('<QI',payload,pos);pos+=12;m=tuple((word>>(4*j))&15 for j in range(9));row=mi[m]
            for _ in range(nt):
                ex,ln=struct.unpack_from('<II',payload,pos);pos+=8;i,j=ex&255,ex>>8;coef=int(payload[pos:pos+ln]);pos+=ln;terms.append((row,i,j,coef))
        original_terms.append(terms);clears.append(max((j for row,i,j,coef in terms),default=0))
    assert pos==len(payload);sources=[make(ts,D)for ts,D in zip(original_terms[:708],clears[:708])];source_clears=clears[:708]
    wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
    for text in extra_pfaffians(base):
        f=fmpq_mpoly(text,wc);assert all(int(c.denominator)==1 for c in f.coeffs())
        terms=[(mi[e[:9]],e[9],e[10],int(c))for e,c in f.to_dict().items()];D=max(t[2]for t in terms);sources.append(make(terms,D));source_clears.append(D)
    pc=fmpq_mpoly_ctx.get(('k','tau'));target_terms=[]
    for text,ts in zip(spec['A0']['linear_coefficients'],original_terms[708:]):
        for (u,v),coef in fmpq_mpoly(text,pc).to_dict().items():
            assert int(coef.denominator)==1
            target_terms.extend((row,i+u,j+v,int(coef)*cc)for row,i,j,cc in ts)
    DT=max(t[2]for t in target_terms);target=make(target_terms,DT)
    def primitive(dd):
        content=Z
        for pair in dd.values():
            for f in pair:content=content.gcd(f)
        assert content and content.gcd(g).degree()==0,'content is not a unit in selected field'
        return {row:(u//content,v//content)for row,(u,v)in dd.items()},list(map(int,content.coeffs()))
    ss=[];contents=[]
    for dd in sources:
        q,cj=primitive(dd);ss.append(q);contents.append(cj)
    tt,ct=primitive(target)
    result={'status':'THETA_INTEGER_PRESENTATION_INPUT_ONLY_NOT_MEMBERSHIP','pole':pole,'original_curve':curve,
        'field_polynomial':list(map(int,g.coeffs())),'ell0':record['F_theta_remainder'][0],'ell1':record['F_theta_remainder'][1],
        'substitution':{'a':list(map(int,a.coeffs())),'source_a_clear_degrees':list(map(int,source_clears)),'target_a_clear_degree':int(DT),
            'source_unit_contents':contents,'target_unit_content':ct,'only_contents_coprime_to_g_removed':True},
        'sources':[{str(i):[list(map(int,u.coeffs())),list(map(int,v.coeffs()))]for i,(u,v)in dd.items()}for dd in ss],
        'target':{str(i):[list(map(int,u.coeffs())),list(map(int,v.coeffs()))]for i,(u,v)in tt.items()}}
    scratch.mkdir(parents=True,exist_ok=True);(scratch/'theta_sources.json').write_text(json.dumps(result)+'\n')
    terms=sum(sum(sum(bool(c)for c in q)for q in pair)for dd in result['sources']for pair in dd.values());bits=max(abs(c).bit_length()for dd in result['sources']for pair in dd.values()for q in pair for c in q)
    print('THETA_INTEGER_SOURCE_PROFILE',pole,curve,'degree',g.degree(),'all710_terms',terms,'maxbits',bits,'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pole',choices=['C1','C2'],default='C1');ap.add_argument('--curve',choices=[15,38],type=int,default=38);ap.add_argument('--aggregate-fields',action='store_true');args=ap.parse_args();profile(ROOT/('work/first_I_theta_'+args.pole+'_F'+str(args.curve)),args.pole,args.curve,args.aggregate_fields)
