#!/usr/bin/env python3
"""Small QQ(k) collision marker membership, with fresh full-row replay.

This driver solves only one explicitly restricted 35-row identity, not a
global Pfaffian ideal. Native solve is capped and never certifies rows by
itself. Parameter denominators and primitive contents are recorded.
"""
import argparse,itertools,json,math,os,subprocess,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,prepare

def run(scratch,expected=None,model_path=None,kind='13'):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    literals=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')['records'];literal=literals[2]
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    if model_path is None:
        prepare(scratch/'source');model_path=scratch/'source/work/5889_double_surface_conditional_model.json'
    model=json.loads(model_path.read_text())
    # Reflected f1=f3: tau=-2(k-1)/(k(k+1)), common u=1/(k+1).
    wc=fmpq_mpoly_ctx.get(('z0','z1','z2','z3','k'));z=list(wc.gens()[:4]);k=wc.gens()[4]
    zero=wc.constant(0);one=wc.constant(1);A=-2*(k-1);B=k*(k+1)
    assert kind in ('12','13')
    if kind=='12':A=1-k;B=k
    pc=fmpq_mpoly_ctx.get(('k',));kp=pc.gens()[0]
    def group(f):
        dd={}
        for e,c in f.to_dict().items():dd.setdefault(e[:4],{})[(e[4],)]=c
        return {m:pc.from_dict(d) for m,d in dd.items()}
    def primitive(f):
        gs=group(f);content=pc.constant(0)
        for c in gs.values():content=content.gcd(c)
        if not content:return f,pc.constant(1)
        e=wc.from_dict({(0,0,0,0,m[0]):c for m,c in content.to_dict().items()})
        f=f//e;lcd=math.lcm(*(int(c.denominator)for c in f.coeffs()))
        f*=lcd;g=math.gcd(*(abs(int(c))for c in f.coeffs()));f/=g
        return f,content*g/lcd
    caches={}
    def pull(text,names,images):
        ctx=fmpq_mpoly_ctx.get(tuple(names)+('k','tau'));f=fmpq_mpoly(text,ctx)
        D=int(max((e[-1]for e in f.to_dict()),default=0))
        ident=tuple(map(str,images));cache=caches.setdefault(ident,{})
        out=zero
        for e,c in f.to_dict().items():
            m=e[:-2]
            if m not in cache:
                v=one
                for image,a in zip(images,m):
                    if a:v*=image**a
                cache[m]=v
            out+=c*cache[m]*k**e[-2]*A**e[-1]*B**(D-e[-1])
        return out,D
    # Column contents can be divided because the resulting polynomial frame
    # is checked in the kernel and its full rank is a separate field gate.
    pulled=[pull(s,tuple('v'+str(i)for i in range(4)),z)for s in literal['kernel_images']]
    DX=max(d for f,d in pulled);Xraw=[f*B**(DX-d)for f,d in pulled]
    X=[zero for _ in range(8)];column_contents=[]
    for h in range(4):
        col=[]
        for f in Xraw:
            col.append(wc.from_dict({e:c for e,c in f.to_dict().items() if e[h]}))
        g=pc.constant(0)
        for f in col:
            for c in group(f).values():g=g.gcd(c)
        assert g
        embed=wc.from_dict({(0,0,0,0,m[0]):c for m,c in g.to_dict().items()})
        for j,f in enumerate(col):X[j]+=f//embed
        column_contents.append(str(g))
    if kind=='12':
        candidates=[];column_contents=[]
        for rec in literals[:2]:
            pp=[pull(s,tuple('v'+str(i)for i in range(3)),z[:3])for s in rec['kernel_images']]
            DD=max(d for f,d in pp);raws=[f*B**(DD-d)for f,d in pp]
            for h in range(3):
                col=[]
                for f in raws:
                    col.append(pc.from_dict({(e[4],):c for e,c in f.to_dict().items()if e[h]}))
                g=pc.constant(0)
                for f in col:g=g.gcd(f)
                assert g;candidates.append([f//g for f in col]);column_contents.append(str(g))
        p=1009
        def val(f):c=f(4);return int(c.numerator)*pow(int(c.denominator),-1,p)%p
        mm=nmod_mat([[val(col[j])for col in candidates]for j in range(8)],p);rr,rk=mm.rref();assert rk==4
        chosen=[next(j for j in range(6)if rr[i,j])for i in range(4)]
        X=[sum((wc.from_dict({(0,0,0,0,e[0]):c for e,c in candidates[j][i].to_dict().items()})*z[h]for h,j in enumerate(chosen)),zero)for i in range(8)]
    ad=('m0','m1')+tuple('s'+str(i)for i in range(6))
    ec=fmpq_mpoly_ctx.get(('k','tau','u'))
    DE=max(int(fmpq_mpoly(s,ec).degrees()[1])for row in geom['matrix_E6x8']for s in row)
    for i,row in enumerate(geom['matrix_E6x8']):
        total=zero
        for j,s in enumerate(row):
            f=fmpq_mpoly(s,ec);D=max((e[1]for e in f.to_dict()),default=0)
            # E is affine in u, so common denominator B^D(k+1).
            ej=sum((c*k**a*A**b*B**(DE-b)*(k+1)**(1-u)for (a,b,u),c in f.to_dict().items()),zero)
            total+=ej*X[j]
        assert not total,('exact full collision kernel',i)
    print('KERNEL_READY',time.monotonic()-start,flush=True)
    Q=[];contents=[]
    for j,s in enumerate(geom['adapted_quadrics']):
        raw,d=pull(s,ad,X);f,c=primitive(raw);Q.append(f)
        contents.append({'kind':'Q','index':j,'B_clear':d,'content':str(c)})
    P,dp=pull(geom['adapted_P'],ad,X);target,ct=primitive(P*X[1])
    mons2=list(itertools.combinations_with_replacement(range(4),2))
    sources=[q*z[i]*z[j]for q in Q for i,j in mons2]
    uimages=[pull(s,ad,X)[0]for s in geom['original_eight_images']]
    # These coordinate images have no tau. Check the omitted B denominator.
    assert all(pull(s,ad,X)[1]==0 for s in geom['original_eight_images'])
    pp=[pull(s,tuple('u'+str(i)for i in range(8)),uimages)for s in eight['images']]
    DY=max(d for raw,d in pp);nine=[raw*B**(DY-d)for raw,d in pp]
    pf_ids=[0,1,5]if kind=='13'else [0,1,2,3,5,6,15,16,17]
    pf_texts=model['border_Phi']
    if kind=='12':
        from first_I_other_curves_rank_bound import raw_pfaffians
        pf_texts=raw_pfaffians(model_path.parent.parent)
    for j in pf_ids:
        raw,d=pull(pf_texts[j],tuple('w'+str(i)for i in range(9)),nine)
        f,c=primitive(raw);sources.append(f);contents.append({'kind':'Pf','index':j,'B_clear':d+4*DY,'content':str(c)})
        print('PF_READY',j,'terms',len(f),'seconds',time.monotonic()-start,flush=True)
    mons=[tuple(ix.count(j)for j in range(4))for ix in itertools.combinations_with_replacement(range(4),4)]
    ss=[group(s)for s in sources];tg=group(target)
    def unipoly(c):
        assert all(v.denominator==1 for v in c.coeffs())
        return fmpz_poly([int(c.to_dict().get((a,),0))for a in range(max(0,int(c.degrees()[0]))+1)]) if c else fmpz_poly([])
    C=[[unipoly(s.get(m,pc.constant(0)))for s in ss]for m in mons];T=[unipoly(tg.get(m,pc.constant(0)))for m in mons]
    p=1009;a=4;M=nmod_mat([[int(c(a))%p for c in row]for row in C],p);R,rank=M.rref()
    cols=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)]
    N=nmod_mat([[M[i,j]for i in range(M.nrows())]for j in cols],p);RR,rk=N.rref();assert rk==rank
    rows=[next(j for j in range(N.ncols())if RR[i,j])for i in range(rank)]
    if expected:
        assert cols==expected['selected_sources']and rows==expected['selected_rows']
        D=fmpz_poly(expected['denominator']);weights=[fmpz_poly(y)for y in expected['weights']]
    else:
        inp=scratch/'system.txt';out=scratch/'solution.txt'
        def line(f):return str(len(f.coeffs()))+'  '+' '.join(map(str,f.coeffs()))+'\n'
        with inp.open('w')as fp:
            fp.write(str(rank)+'\n')
            for i in rows:
                for j in cols:fp.write(line(C[i][j]))
            for i in rows:fp.write(line(T[i]))
        binary=scratch/'solve';inc=os.environ.get('AS4_FLINT_INCLUDE','/tmp/as4-singular/usr/include');lib=os.environ.get('AS4_FLINT_LIBRARY','/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0')
        native_env=os.environ.copy();native_env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+native_env.get('LD_LIBRARY_PATH','')
        subprocess.run(['g++','-O2','-I'+inc,str(ROOT/'code/univariate_polynomial_solve.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=native_env)
        print('SOLVE_START','rank',rank,'maxdegree',max(c.degree()for row in C for c in row),'seconds',time.monotonic()-start,flush=True)
        subprocess.run([str(binary),str(inp),str(out)],check=True,timeout=180,env=native_env)
        lines=out.read_text().splitlines();assert lines[0]=='1'
        def read(s):v=list(map(int,s.split()));assert v[0]==len(v)-1;return fmpz_poly(v[1:])
        D=read(lines[1]);weights=[read(s)for s in lines[2:]];assert len(weights)==rank
    for i in range(len(mons)):assert sum((C[i][j]*y for j,y in zip(cols,weights)),fmpz_poly([]))==T[i]*D,('original full row',i)
    common=D
    for y in weights:common=common.gcd(y)
    D//=common;weights=[y//common for y in weights]
    assert D and any(T)
    assert sum((C[0][j]*y for j,y in zip(cols,weights)),fmpz_poly([]))!=(T[0]+1)*D
    record={'status':'EXACT_ALL35_CHAR0_COLLISION13_MARKER_MEMBERSHIP','parameterization':'tau=-2*(k-1)/(k*(k+1))','kernel_images':list(map(str,X)),'kernel_column_contents':column_contents,'source_contents':contents,'P_B_clear':dp,'target_content':str(ct),'selected_sources':cols,'selected_rows':rows,'rank_mod1009':int(rank),'denominator':list(map(int,D.coeffs())),'weights':[list(map(int,y.coeffs()))for y in weights],'all_rows':35,'seconds':time.monotonic()-start}
    if kind=='12':record.update(status='EXACT_ALL35_CHAR0_COLLISION12_MARKER_MEMBERSHIP',parameterization='tau=(1-k)/k',Pf_indices=pf_ids,kernel_union_columns=chosen)
    (scratch/'report.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],'den_degree',D.degree(),'seconds',time.monotonic()-start,flush=True)
    return record

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--scratch',default='work/first_I_collision_marker');ap.add_argument('--kind',default='13',choices=['12','13']);args=ap.parse_args();run(ROOT/args.scratch,kind=args.kind)
