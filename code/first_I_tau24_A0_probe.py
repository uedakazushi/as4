#!/usr/bin/env python3
"""Bounded one-variable sparse elimination for original P*A0 at tau=24.

One495-row membership only. Stop at120s, fill4096, or a residual square
larger than40. A failed gate is WIP, never a nonmembership assertion.
"""
import argparse,itertools,json,math,os,struct,subprocess,time
from pathlib import Path
from flint import fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_other_curves_rank_bound import extra_pfaffians
from exact_parameter_fraction import RF,PC

Z=fmpz_poly([]);ONE=fmpz_poly([1])
def ep(f):return PC.from_dict({(i,0):int(c)for i,c in enumerate(f.coeffs())if c})
def up(f):
    assert all(e[1]==0 for e in f.to_dict())
    return fmpz_poly([int(f.to_dict().get((i,0),0))for i in range(max(0,int(f.degrees()[0]))+1)])if f else Z

def source_data(scratch):
    spec=prepare(scratch/'source');base=scratch/'source';payload=(base/'work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16
    mons=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)];mi={m:i for i,m in enumerate(mons)};polys=[]
    for index in range(717):
        key,cells=struct.unpack_from('<II',payload,pos);pos+=8;dd={}
        for _ in range(cells):
            word,nt=struct.unpack_from('<QI',payload,pos);pos+=12;m=tuple((word>>(4*j))&15 for j in range(9));co={}
            for _ in range(nt):
                ex,ln=struct.unpack_from('<II',payload,pos);pos+=8;a,b=ex&255,ex>>8;co[a]=co.get(a,0)+int(payload[pos:pos+ln])*24**b;pos+=ln
            f=fmpz_poly([co.get(i,0)for i in range(max(co,default=0)+1)])
            if f:dd[mi[m]]=f
        polys.append(dd)
    sources=polys[:708];qc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
    for s in extra_pfaffians(base):
        f=fmpq_mpoly(s,qc);lcd=math.lcm(*(int(c.denominator)for c in f.coeffs()));dd={}
        for e,c in f.to_dict().items():
            i=mi[e[:9]];dd[i]=dd.get(i,Z)+int(c*lcd)*fmpz_poly([0,1])**e[9]*24**e[10]
        sources.append(dd)
    pc=fmpq_mpoly_ctx.get(('k','tau'));target={}
    for text,Pw in zip(spec['A0']['linear_coefficients'],polys[708:]):
        f=fmpq_mpoly(text,pc);co={}
        for (a,b),c in f.to_dict().items():assert c.denominator==1;co[a]=co.get(a,0)+int(c)*24**b
        ff=fmpz_poly([co.get(i,0)for i in range(max(co,default=0)+1)])
        for i,v in Pw.items():target[i]=target.get(i,Z)+ff*v
    return sources,target,spec

def source_data_substitution(scratch,A,B):
    """Original integer sources at tau=A(k)/B(k), with common clears.

    Every source has its own whole-polynomial B-clear. The PA0 target
    uses one common clear after summing all nine P*w_j contributions.
    No parameter content is divided here.
    """
    spec=prepare(scratch/'source');base=scratch/'source';payload=(base/'work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16
    mons=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)];mi={m:i for i,m in enumerate(mons)};x=fmpz_poly([0,1]);cache={}
    def param(a,b,D):
        key=a,b,D
        if key not in cache:cache[key]=x**a*A**b*B**(D-b)
        return cache[key]
    def make(terms,D):
        dd={}
        for i,a,b,c in terms:dd[i]=dd.get(i,Z)+c*param(a,b,D)
        return {i:v for i,v in dd.items()if v}
    pols=[];clears=[]
    for index in range(717):
        key,cells=struct.unpack_from('<II',payload,pos);pos+=8;terms=[];D=0
        for _ in range(cells):
            word,nt=struct.unpack_from('<QI',payload,pos);pos+=12;m=tuple((word>>(4*j))&15 for j in range(9));i=mi[m]
            for _ in range(nt):
                ex,ln=struct.unpack_from('<II',payload,pos);pos+=8;a,b=ex&255,ex>>8;c=int(payload[pos:pos+ln]);pos+=ln;D=max(D,b);terms.append((i,a,b,c))
        pols.append(make(terms,D));clears.append(D)
    sources=pols[:708];source_clears=clears[:708];wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
    for s in extra_pfaffians(base):
        f=fmpq_mpoly(s,wc);lcd=math.lcm(*(int(c.denominator)for c in f.coeffs()));terms=[];D=0
        for e,c in f.to_dict().items():D=max(D,e[10]);terms.append((mi[e[:9]],e[9],e[10],int(c*lcd)))
        sources.append(make(terms,D));source_clears.append(D)
    pc=fmpq_mpoly_ctx.get(('k','tau'));aa=[];ad=[]
    for text in spec['A0']['linear_coefficients']:
        f=fmpq_mpoly(text,pc);D=max((b for (a,b)in f.to_dict()),default=0);v=Z
        for (a,b),c in f.to_dict().items():assert c.denominator==1;v+=int(c)*param(a,b,D)
        aa.append(v);ad.append(D)
    DT=max(ad[j]+clears[708+j]for j in range(9));target={}
    for j in range(9):
        scale=aa[j]*B**(DT-ad[j]-clears[708+j])
        for i,v in pols[708+j].items():target[i]=target.get(i,Z)+scale*v
    metadata={'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'source_B_clear_degrees':list(map(int,source_clears)),'target_B_clear_degree':int(DT),'no_parameter_content_divided':True}
    return sources,{i:v for i,v in target.items()if v},spec,metadata

def run(scratch):
    start=time.monotonic();sources,target,spec=source_data(scratch)
    p=1009;k=4;M=nmod_mat([[int(s.get(i,Z)(k))%p for s in sources]for i in range(495)],p);R,rk=M.rref();cols=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)]
    aug=nmod_mat([row+[int(target.get(i,Z)(k))%p]for i,row in enumerate(M.tolist())],p);assert aug.rank()==rk
    N=nmod_mat([[M[i,j]for i in range(495)]for j in cols],p);RR,r=N.rref();assert r==rk;ids=[next(j for j in range(495)if RR[i,j])for i in range(rk)]
    rows=[{j:RF(ep(sources[c].get(i,Z)))for j,c in enumerate(cols)if sources[c].get(i,Z)}for i in ids];rhs=[RF(ep(target.get(i,Z)))for i in ids]
    active=set(range(rk));available=set(range(rk));support=[{i for i,row in enumerate(rows)if j in row}for j in range(rk)];history=[];elim=time.monotonic();gate=None
    print('TAU24_SPARSE_START',rk,'seconds',elim-start,flush=True)
    while len(active)>40:
        if time.monotonic()-elim>120:gate='PREBUDGET120';break
        cand=[]
        for i in sorted(active,key=lambda i:len(rows[i]))[:24]:
            for j in rows[i]:cand.append(((len(rows[i])-1)*(len(support[j])-1),i,j))
        for j in sorted(available,key=lambda j:len(support[j]))[:24]:
            for i in sorted(support[j],key=lambda i:len(rows[i]))[:2]:cand.append(((len(rows[i])-1)*(len(support[j])-1),i,j))
        fill,i,j=min(cand)
        if fill>4096:gate='FILL4096';break
        pivot=rows[i][j];rr={c:v/pivot for c,v in rows[i].items()if c!=j};tt=rhs[i]/pivot
        if any(v.complexity()>4096 for v in list(rr.values())+[tt]):gate='RF_COMPLEXITY4096';break
        for h in list(support[j]):
            if h==i:continue
            factor=rows[h].pop(j);rhs[h]-=factor*tt
            for c,v in rr.items():
                nv=rows[h].get(c,RF())-factor*v
                if nv:rows[h][c]=nv;support[c].add(h)
                elif c in rows[h]:del rows[h][c];support[c].discard(h)
        for c in rows[i]:support[c].discard(i)
        support[j].clear();available.remove(j);active.remove(i);history.append((j,tt,rr))
        if len(history)%25==0:print('TAU24_PIVOTS',len(history),'residual',len(active),'seconds',time.monotonic()-elim,flush=True)
    if gate:
        report={'status':'WIP_NO_MEMBERSHIP_PROOF','gate':gate,'pivots':len(history),'remaining':len(active),'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True);return report
    ai=sorted(active);ac=sorted(available);n=len(ai);assert n==len(ac)
    inp=scratch/'residual.txt';out=scratch/'residual_solution.txt'
    def line(f):return str(len(f.coeffs()))+'  '+' '.join(map(str,f.coeffs()))+'\n'
    AA=[];BB=[]
    for i in ai:
        D=PC.constant(1)
        for v in list(rows[i].values())+[rhs[i]]:D=D//D.gcd(v.den)*v.den
        AA.append([up(rows[i].get(j,RF()).num*(D//rows[i].get(j,RF()).den))for j in ac]);BB.append(up(rhs[i].num*(D//rhs[i].den)))
    with inp.open('w')as fp:
        fp.write(str(n)+'\n')
        for row in AA:
            for f in row:fp.write(line(f))
        for f in BB:fp.write(line(f))
    lib=os.environ.get('AS4_FLINT_LIBRARY','/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0');inc=os.environ.get('AS4_FLINT_INCLUDE','/tmp/as4-singular/usr/include');env=os.environ.copy();env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'solve'
    subprocess.run(['g++','-O2','-I'+inc,str(ROOT/'code/univariate_polynomial_solve.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env);subprocess.run([str(binary),str(inp),str(out)],check=True,timeout=180,env=env)
    lines=out.read_text().splitlines();assert lines[0]=='1'
    def read(s):v=list(map(int,s.split()));assert v[0]==len(v)-1;return fmpz_poly(v[1:])
    den=ep(read(lines[1]));Y={j:RF(ep(read(s)),den)for j,s in zip(ac,lines[2:])}
    for j,t,row in reversed(history):Y[j]=t-sum((v*Y[c]for c,v in row.items()),RF())
    D=PC.constant(1)
    for y in Y.values():D=D//D.gcd(y.den)*y.den
    DD=up(D);ys=[up(Y[j].num*(D//Y[j].den))for j in range(rk)]
    for i in range(495):assert sum((sources[c].get(i,Z)*y for c,y in zip(cols,ys)),Z)==target.get(i,Z)*DD,('all495 original polynomial rows',i)
    g=DD
    for y in ys:g=g.gcd(y)
    DD//=g;ys=[y//g for y in ys]
    report={'status':'EXACT_ALL495_ORIGINAL_TAU24_PA0','selected_sources':cols,'denominator':list(map(int,DD.coeffs())),'weights':[list(map(int,y.coeffs()))for y in ys],'all_rows':495,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Ddegree',DD.degree(),'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--scratch',default='work/first_I_tau24_A0_probe');a=ap.parse_args();run(ROOT/a.scratch)
