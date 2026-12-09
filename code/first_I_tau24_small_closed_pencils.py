#!/usr/bin/env python3
"""Bounded exact small-field pencils and positive affine unit identities.

Discovery only until a separate fresh certificate replay is adopted.
Each native lift has30seconds/degree8/100000terms;whole stage600seconds.
All input coefficients roundtrip and all positive identities multiply
independently in Q[k]/g,including the inversion of P on its actual chart.
"""
import argparse,hashlib,json,math,os,signal,subprocess,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_pencil_boundary_field import Field,fresh_quotients


class Polys:
    def __init__(self,F,n):self.F,self.n=F,n;self.zero=(0,)*n
    def scalar(self,c):return {self.zero:c}if c else{}
    def add(self,a,b):
        out=dict(a)
        for m,c in b.items():
            q=(out.get(m,self.F.zero)+c)%self.F.G
            if q:out[m]=q
            else:out.pop(m,None)
        return out
    def scale(self,a,c):return {m:v for m,x in a.items()if(v:=self.F.mul(x,c))}
    def mul(self,a,b):
        out={}
        for m,c in a.items():
            for t,d in b.items():
                e=tuple(x+y for x,y in zip(m,t));v=(out.get(e,self.F.zero)+self.F.mul(c,d))%self.F.G
                if v:out[e]=v
                else:out.pop(e,None)
        return out
    def power(self,a,n):
        out=self.scalar(self.F.one)
        for i in range(n):out=self.mul(out,a)
        return out
    def text(self,text,names,images):
        q=fmpq_mpoly(text,fmpq_mpoly_ctx.get(tuple(names)+('k','tau')));powers={};out={}
        for e,c in q.to_dict().items():
            cf=(c*24**int(e[-1])*self.F.k**int(e[-2]))%self.F.G;term=self.scalar(cf)
            for j,a in enumerate(e[:-2]):
                if a:
                    key=j,int(a)
                    if key not in powers:powers[key]=self.power(images[j],int(a))
                    term=self.mul(term,powers[key])
            out=self.add(out,term)
        return out
    def encode(self,q):return [[list(m),self.F.encode(c)]for m,c in sorted(q.items())]
    def coefficient(self,c):
        D=math.lcm(*(int(a.denominator)for a in c.coeffs()))if c else 1
        terms=[str(int(a*D))+('*k^'+str(i)if i else'')for i,a in enumerate(c.coeffs())if a]
        return 'number('+('+'.join(terms)or'0')+')/number('+str(D)+')'
    def native(self,q,names):return '+'.join('('+self.coefficient(c)+')'+''.join('*'+names[i]+('^'+str(e)if e>1 else'')for i,e in enumerate(m)if e)for m,c in sorted(q.items()))or'0'


def trim(q):
    q=q[:]
    while q and not q[-1]:q.pop()
    return q


def divrem(a,b,F):
    a=trim(a);b=trim(b);assert b;out=[F.zero]*max(0,len(a)-len(b)+1);iv=F.inv(b[-1])
    while len(a)>=len(b):
        d=len(a)-len(b);c=F.mul(a[-1],iv);out[d]+=c
        for i,v in enumerate(b):a[i+d]=(a[i+d]-F.mul(c,v))%F.G
        a=trim(a)
    return trim(out),a


def gcd(a,b,F):
    a=trim(a);b=trim(b)
    while b:_,r=divrem(a,b,F);a,b=b,r
    return [F.mul(c,F.inv(a[-1]))for c in a]if a else[]


def rref_kernel(A,F):
    B=[row[:]for row in A];rank=0;piv=[]
    for j in range(8):
        at=next((i for i in range(rank,len(B))if B[i][j]),None)
        if at is None:continue
        B[rank],B[at]=B[at],B[rank];iv=F.inv(B[rank][j]);B[rank]=[F.mul(x,iv)for x in B[rank]]
        for i in range(len(B)):
            if i==rank or not B[i][j]:continue
            a=B[i][j];B[i]=[(x-F.mul(a,y))%F.G for x,y in zip(B[i],B[rank])]
        piv.append(j);rank+=1
        if rank==len(B):break
    free=[j for j in range(8)if j not in piv];N=[[F.zero]*len(free)for j in range(8)]
    for h,j in enumerate(free):N[j][h]=F.one
    for i,j in enumerate(piv):
        for h,k in enumerate(free):N[j][h]=-B[i][k]
    for row in A:
        for h in range(len(free)):assert not sum((F.mul(c,N[j][h])for j,c in enumerate(row)),F.zero)%F.G
    return N,piv,free


def native_lift(I,P,folder,names):
    folder.mkdir(parents=True,exist_ok=True);out=folder/'weights.txt';check=folder/'input.txt';nn=P.n
    script='ring R=(0,k),('+','.join(names)+'),dp;minpoly='+str(P.F.record['field_polynomial'][0])
    for i,c in enumerate(P.F.record['field_polynomial'][1:],1):script+='+'+str(c)+'*k^'+str(i)
    script+=';short=0;ideal I='+','.join('('+P.native(q,names)+')'for q in I)+';\n'
    script+='poly pp;number cc;int i;int h;int chosen=0;int termcount=0;\n'
    export='write(out,string(size(pp)));while(pp!=0){termcount++;if(termcount>100000){print("TERM_CAP100000");quit;}write(out,string(leadexp(pp)));cc=leadcoef(pp);write(out,string(numerator(cc)));write(out,string(denominator(cc)));pp=pp-lead(pp);}\n'
    script+='link check=":w '+str(check)+'";write(check,string(size(I)));for(i=1;i<=size(I);i++){pp=I[i];'+export.replace('write(out,','write(check,')+'}close(check);\n'
    script+='degBound=8;matrix T;ideal G=liftstd(I,T);for(h=1;h<=size(G);h++){if(G[h]!=0 && deg(G[h])==0){chosen=h;break;}}if(chosen==0){print("NO_UNIT_WITHIN_DEGREE8");quit;}\n'
    script+='matrix W[nrows(T)][1];for(i=1;i<=nrows(T);i++){W[i,1]=T[i,chosen]/leadcoef(G[chosen]);}matrix II[1][size(I)]=I;matrix err=II*W-matrix(ideal(1));if(size(ideal(err))!=0){print("NATIVE_IDENTITY_FAILED");quit;}\n'
    script+='link out=":w '+str(out)+'";write(out,string(nrows(W)));for(i=1;i<=nrows(W);i++){pp=W[i,1];'+export+'}close(out);print("POSITIVE_UNIT_PROPOSED");quit;\n'
    path=folder/'input.sing';path.write_text(script)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def read(path):
        lines=path.read_text().splitlines();pos=1;result=[];assert len(lines)<400000
        for j in range(int(lines[0])):
            count=int(lines[pos]);pos+=1;q={}
            for h in range(count):
                m=tuple(map(int,lines[pos].split(',')));a,b=lines[pos+1:pos+3];pos+=3;assert len(m)==nn
                def number(s):
                    d=fmpq_mpoly(s,fmpq_mpoly_ctx.get(('k',))).to_dict();return fmpq_poly([d.get((i,),0)for i in range(max((e[0]for e in d),default=0)+1)])%P.F.G
                c=P.F.mul(number(a),P.F.inv(number(b)));assert c and m not in q;q[m]=c
            result.append(q)
        assert pos==len(lines);return result
    try:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=30)
    except subprocess.TimeoutExpired as e:
        if check.exists():assert read(check)==I,'native input roundtrip'
        return {'status':'BOUNDED_30_SECOND_LIFT_TIMEOUT'}
    (folder/'output.txt').write_text(r.stdout+r.stderr)
    assert check.exists(),r.stdout[:1000];assert read(check)==I,'native input coefficient roundtrip'
    if not out.exists():return {'status':'NO_UNIT_CERTIFICATE_WITHIN_DEGREE8','native_output':r.stdout[-1000:]}
    W=read(out);assert len(W)==len(I);total={}
    for q,w in zip(I,W):total=P.add(total,P.mul(q,w))
    assert total==P.scalar(P.F.one),'independent complete number-field identity'
    return {'status':'EXACT_AFFINE_UNIT_IDENTITY','inputs':[P.encode(q)for q in I],'weights':[P.encode(w)for w in W],
        'all_coefficient_identity':True,'native_input_roundtrip':True,'weight_terms':sum(map(len,W)),'max_weight_degree':max((sum(m)for w in W for m in w),default=0)}


def run(resume_zero_entry=False):
    start=time.monotonic();scratch=ROOT/'work/first_I_tau24_small_closed_pencils';scratch.mkdir(exist_ok=True)
    if resume_zero_entry:
        previous=json.loads((scratch/'report.json').read_text());assert previous['status']=='BOUNDED_SMALL_TAU24_PENCILS_STOP'and previous['error']=='list index out of range'and not previous['records']
        assert not list(scratch.glob('field*_root*/input.sing')),'no native lift may be repeated'
        (scratch/'report.json').rename(scratch/'stopped_before_zero_entry_fix.json')
    assert not(scratch/'report.json').exists(),'do not repeat a completed or stopped small-pencil discovery'
    def expired(a,b):raise TimeoutError('600-second small-field-pencil discovery')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    closed=archive('certificates/first_I_tau24_closed_A0_and_regular_fields.json.gz');geom,tab,fresh=fresh_quotients();records=[]
    names8=('m0','m1')+tuple('s'+str(i)for i in range(6))
    oldf=['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']
    try:
        for r in closed['remaining_fields']:
            record=dict(r,tau_numerator=[24],tau_denominator=[1]);F=Field(record);index=r['field_index'];isD4=index==13
            if isD4:
                d4=archive('certificates/first_I_D4_closed_exclusion.json.gz')['certificate'];Etexts=d4['positive_pencil']['new_matrix_E6x8'];factor_texts=d4['pencil_minors']['known_primitive_ratio_factors'];qtexts=[q['quotient']for q in d4['pencil_minors']['records']]
                assert all(q['linear_row_content']=='1'for q in d4['positive_pencil']['positive_quadric_relations'])
                A=fmpq_poly([1,2,-6,2,1]);B=fmpq_poly([0,1,0,1]);assert not(A-24*B)%F.G and B%F.G
                for q in d4['positive_pencil']['source_quadric_scalings']:assert fmpq_poly(list(map(fmpq,q['polynomial_content'])))%F.G
            else:Etexts=geom['matrix_E6x8'];factor_texts=oldf;qtexts=[q['raw_integer_quotient']for q in tab['records']]
            def univ(text):return trim(F.homogeneous(text,int(fmpq_mpoly(text,F.qc).degrees()[1])if text!='0'else 0))
            E=[[univ(s)for s in row]for row in Etexts];factors=[univ(s)for s in factor_texts];roots=[]
            def addroot(N,D,label):
                assert N or D
                N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
                old=next((q for q in roots if q['N']==N and q['D']==D),None)
                if old:old['origins'].append(label)
                else:roots.append({'N':N,'D':D,'origins':[label]})
            for i,f in enumerate(factors):assert len(f)<=2 and f;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(i))
            gg=[]
            for s in qtexts:gg=gcd(gg,univ(s),F)
            assert gg,'all actual maximal minors vanish;another pencil required'
            extra=gg[:]
            for root in roots:
                if not root['D']:continue
                while len(extra)>1:
                    quotient,rem=divrem(extra,[-root['N'],F.one],F)
                    if rem:break
                    extra=quotient
            assert len(extra)<=2,('nonlinear extra pencil field',index,len(extra)-1)
            if len(extra)==2:addroot(-extra[0],extra[1],'extra_maximal_minor_gcd')
            addroot(F.one,F.zero,'infinity')
            out={'field_index':index,'field_polynomial':r['field_polynomial'],'degree':r['degree'],'pencil':'D4_new'if isD4 else'original',
                'exact_quotient_gcd':[F.encode(c)for c in gg],'remaining_extra_factor':[F.encode(c)for c in extra],'roots':[]}
            for ri,root in enumerate(roots):
                N,D=root['N'],root['D'];Er=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in row]for row in E]
                frame,piv,free=rref_kernel(Er,F);n=len(free);rr={'N':F.encode(N),'D':F.encode(D),'origins':root['origins'],'pencil_pivot_columns':piv,'free_columns':free,'kernel':[[F.encode(c)for c in row]for row in frame]}
                marker=1 if D else 0;mp=next((j for j,c in enumerate(frame[marker])if c),None)
                if mp is None:rr['status']='EXACT_KERNEL_FORCES_REQUIRED_MARKER_ZERO'
                else:
                    other=[j for j in range(n)if j!=mp];nv=len(other)+1;P=Polys(F,nv);images=[];iv=F.inv(frame[marker][mp]);consts=[]
                    for i in range(8):
                        const=F.mul(frame[i][mp],iv);q=P.scalar(const);consts.append(const)
                        for h,j in enumerate(other):
                            c=(frame[i][j]-F.mul(const,frame[marker][j]))%F.G;m=tuple(int(a==h)for a in range(nv))
                            if c:q[m]=c
                        images.append(q)
                    assert images[marker]==P.scalar(F.one)
                    if not D:assert not images[1]
                    Q=[P.text(s,names8,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names8,images)
                    zz={tuple(int(a==nv-1)for a in range(nv)):F.one};target=P.add(P.mul(PP,zz),P.scalar(-F.one));I=[q for q in Q if q]+[target]
                    print('SMALL_TAU24_LIFT_BEGIN',index,ri,'degree',r['degree'],'kernel',n,'variables',nv,'sources',len(I),'seconds',time.monotonic()-start,flush=True)
                    lift=native_lift(I,P,scratch/f'field{index}_root{ri}',tuple('z'+str(a)for a in range(nv)))
                    rr.update(status=lift['status'],marker_index=marker,marker_pivot=mp,variables=nv,affine_images=[P.encode(q)for q in images],lift=lift)
                out['roots'].append(rr)
                (scratch/f'field{index}.json').write_text(json.dumps(out,indent=2)+'\n')
                print('SMALL_TAU24_ROOT',index,ri,rr['status'],'seconds',time.monotonic()-start,flush=True)
            records.append(out)
        report={'status':'BOUNDED_SMALL_TAU24_PENCILS_DISCOVERY','records':records,'fresh_old_quotient_identities':fresh,'seconds':time.monotonic()-start}
    except BaseException as e:
        report={'status':'BOUNDED_SMALL_TAU24_PENCILS_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');raise
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--resume-zero-entry',action='store_true');run(ap.parse_args().resume_zero_entry)
