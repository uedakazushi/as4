"""Bounded native degree4 positive membership in one exact coefficient field.

Every actual input and target roundtrips and the whole identity is multiplied
independently. Native30seconds/degree4/100000terms;no original source omitted.
"""
import os,subprocess
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly


def native_membership(I,target,P,folder,names):
    folder.mkdir(parents=True,exist_ok=True);out=folder/'weights.txt';check=folder/'input.txt';nn=P.n
    assert not(folder/'input.sing').exists(),'do not repeat a completed/stopped membership lift'
    script='ring R=(0,k),('+','.join(names)+'),dp;minpoly='+str(P.F.record['field_polynomial'][0])
    for i,c in enumerate(P.F.record['field_polynomial'][1:],1):script+='+'+str(c)+'*k^'+str(i)
    script+=';short=0;ideal I='+','.join('('+P.native(q,names)+')'for q in I)+';poly target=('+P.native(target,names)+');ideal J=I,target;\n'
    script+='poly pp;number cc;int i;int h;int chosen=0;int termcount=0;\n'
    export='write(out,string(size(pp)));while(pp!=0){termcount++;if(termcount>100000){print("TERM_CAP100000");quit;}write(out,string(leadexp(pp)));cc=leadcoef(pp);write(out,string(numerator(cc)));write(out,string(denominator(cc)));pp=pp-lead(pp);}\n'
    script+='link check=":w '+str(check)+'";write(check,string(size(J)));for(i=1;i<=size(J);i++){pp=J[i];'+export.replace('write(out,','write(check,')+'}close(check);\n'
    script+='degBound=4;matrix T;ideal G=liftstd(I,T);matrix C=lift(G,ideal(target));matrix GG[1][size(G)]=G;matrix e0=GG*C-matrix(ideal(target));if(size(ideal(e0))!=0){print("NO_MEMBER_WITHIN_DEGREE4");quit;}matrix W=T*C;\n'
    script+='matrix II[1][size(I)]=I;matrix err=II*W-matrix(ideal(target));if(size(ideal(err))!=0){print("NATIVE_IDENTITY_FAILED");quit;}\n'
    script+='link out=":w '+str(out)+'";write(out,string(nrows(W)));for(i=1;i<=nrows(W);i++){pp=W[i,1];'+export+'}close(out);print("POSITIVE_MEMBERSHIP_PROPOSED");quit;\n'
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
        if check.exists():assert read(check)==I+[target],'native input roundtrip'
        return {'status':'BOUNDED_30_SECOND_LIFT_TIMEOUT'}
    (folder/'output.txt').write_text(r.stdout+r.stderr)
    assert check.exists(),r.stdout[:1000];assert read(check)==I+[target],'native input coefficient roundtrip'
    if not out.exists():return {'status':'NO_MEMBERSHIP_CERTIFICATE_WITHIN_DEGREE4','native_output':r.stdout[-1000:]}
    W=read(out);assert len(W)==len(I);total={}
    for q,w in zip(I,W):total=P.add(total,P.mul(q,w))
    assert total==target,'independent complete number-field membership identity'
    return {'status':'EXACT_POSITIVE_MEMBERSHIP_IDENTITY','inputs':[P.encode(q)for q in I],'target':P.encode(target),'weights':[P.encode(w)for w in W],
        'all_coefficient_identity':True,'native_input_roundtrip':True,'weight_terms':sum(map(len,W)),'max_weight_degree':max((sum(m)for w in W for m in w),default=0)}

