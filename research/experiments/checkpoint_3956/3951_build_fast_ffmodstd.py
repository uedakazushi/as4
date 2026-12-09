from pathlib import Path
def proc_end(s,a):
 start=s.index('{',a);depth=0
 for j in range(start,len(s)):
  if s[j]=='{':depth+=1
  elif s[j]=='}':
   depth-=1
   if depth==0:return j+1
 raise AssertionError('unbalanced procedure')
s=Path('/workspace/as4-cas/root/usr/share/singular/LIB/ffmodstd.lib').read_text()
a=s.index('static proc Testlist_all(');b=proc_end(s,a)
s=s[:a]+'''static proc Testlist_all(list L)
{
    ideal I=0;
    if(size(L)==0){return(I);}
    I[size(L)]=0;
    int count;
    for(int j=1;j<=size(L);j++)
    {
        if(deg(L[j])>0){count++;I[count]=L[j];}
    }
    if(count==0){return(ideal(0));}
    ideal J=I[1..count];
    J=simplify(J,6);
    return(J);
}
'''+s[b:]
a=s.index('static proc Evaluate_givenI(');b=proc_end(s,a)
s=s[:a]+'''static proc Evaluate_givenI(ideal J,list pr,int i,int n)
{
    // Each substitution acts on the WHOLE ideal. Constants are substituted once.
    for(int k=n+1;k<=n+size(pr);k++)
    {
        J=subst(J,var(k),number(pr[k-n])**i);
    }
    return(J);
}
'''+s[b:]
a=s.index('static proc collect_coeffs(');b=proc_end(s,a)
s=s[:a]+'''static proc collect_coeffs(ideal I)
{
    list J1;
    int total,i,j;
    poly g;
    for(i=1;i<=ncols(I);i++){total=total+size(I[i]);}
    if(total==0){return(J1);}
    J1[total]=0;
    int count;
    for(i=1;i<=ncols(I);i++)
    {
        g=I[i];
        for(j=1;j<=size(g);j++)
        {
            count++;
            J1[count]=numerator(leadcoef(g[j]));
        }
    }
    return(J1);
}
'''+s[b:]
a=s.index('proc ffmodStd(ideal I');b=s.index('\nexample',a);main=s[a:b]
replacements={
'    I = simplify(I,2);':'    print("FAST_FF_SIMPLIFY_BEGIN "+string(timer));\n    I = simplify(I,2);\n    print("FAST_FF_SIMPLIFY_END "+string(timer));',
'    I = normalize(I);':'    I = normalize(I);\n    print("FAST_FF_NORMALIZE_END "+string(timer));',
'    I = scalIdeal(I);':'    I = scalIdeal(I);\n    print("FAST_FF_SCALE_END "+string(timer));',
'    list L = collect_coeffs(I);':'    list L = collect_coeffs(I);\n    print("FAST_FF_COLLECT_END "+string(timer)+" count="+string(size(L)));',
'    list L = imap(G_t,L);':'    list L = imap(G_t,L);\n    print("FAST_FF_MAP_COEFF_END "+string(timer));',
'    ideal I = imap(G_t,I);':'    ideal I = imap(G_t,I);\n    print("FAST_FF_MAP_IDEAL_END "+string(timer));',
'    ideal cI = Testlist_all(L);':'    ideal cI = Testlist_all(L);\n    print("FAST_FF_TESTLIST_END "+string(timer));',
'    list shft = test_the_shift(cI,n,pa);':'    print("FAST_FF_SHIFT_BEGIN "+string(timer));\n    list shft = test_the_shift(cI,n,pa);\n    print("FAST_FF_SHIFT_END "+string(timer));'
}
for old,new in replacements.items():
 assert old in main,old
 main=main.replace(old,new)
s=s[:a]+main+s[b:];s+='\nproc ffFast_testlist(list L){return(Testlist_all(L));}\nproc ffFast_evaluate(ideal I,list values,int i,int n){return(Evaluate_givenI(I,values,i,n));}\n';root=Path('work/ff_fast');root.mkdir(exist_ok=True);(root/'ffmodstd.lib').write_text(s)
control='''LIB "/workspace/as4/work/ff_fast/ffmodstd.lib";
ring checks=0,(u,v,a,b,c),dp;
list L=a+b,3,a*b-c,0,a+b;
ideal old=0;
for(int j=1;j<=size(L);j++){if(deg(L[j])>0){old=old+L[j];}}
ideal fresh=ffFast_testlist(L);
if(ncols(old)!=ncols(fresh)){print("ERROR_LIST_SIZE");quit;}
for(int j=1;j<=ncols(old);j++){if(old[j]!=fresh[j]){print("ERROR_LIST_ENTRY");quit;}}
ideal I=(a^2+b)*u+c*v,a*b*u^2+c^2;
ideal expected=I;
list values=2,3,5;
for(int j=1;j<=ncols(expected);j++){for(int k=3;k<=5;k++){expected=subst(expected,var(k),number(values[k-2])^2);}}
ideal actual=ffFast_evaluate(I,values,2,2);
for(int j=1;j<=ncols(expected);j++){if(expected[j]!=actual[j]){print("ERROR_EVALUATION");quit;}}
print("PASS_EXACT_HELPER_EQUIVALENCE");
ring r=(0,a,b,c),(u,v),dp;
short=0;
ideal I=u^2+a*v-b,u*v-c;
ideal proposed=ffmodStd(I);
ideal raw=ideal(proposed);
attrib(raw,"isSB",0);
ideal H=std(raw);
ideal RR=reduce(I,H);
if(size(RR)!=0){print("ERROR_FORWARD_INCLUSION");quit;}
print("CONTROL_DIM="+string(dim(H)));
print("CONTROL_LENGTH="+string(vdim(H)));
print("CONTROL_DONE");
quit;
'''
Path('work/3951_fast_ffmod_control.sing').write_text(control);print('FAST_FFMOD_LOCAL_COPY_PREPARED')
