from pathlib import Path
import struct,io,json,time,sys
name=sys.argv[1]if len(sys.argv)>1 else'boundary';inputfile='work/4338_boundary_QQ_M4.bin'if name=='boundary'else'work/4348_full_QQ_linear_M4.bin';f=io.BytesIO(Path(inputfile).read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,unused,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B;cols=[];rows=set()
for j in range(ns+nt):
 key,n=r32(),r32();col={}
 for _ in range(n):
  row,nn=r64(),r32();ts=[]
  for _ in range(nn):
   e,ln=r32(),r32();assert e<256;c=f.read(ln).decode();ts.append('('+c+')'+('*qq^'+str(e)if e else''))
  col[row]='+'.join(ts)or'0';rows.add(row)
 cols.append(col)
assert not f.read();rows=sorted(rows);ids={r:j+1 for j,r in enumerate(rows)};nr=len(rows);lines=['ring r=0,qq,(c,dp);','short=0;option(redSB);','matrix MM['+str(nr+nt)+']['+str(ns+nt)+'];']
for j,col in enumerate(cols,1):
 for r,p in col.items():lines.append('MM['+str(ids[r])+','+str(j)+']='+p+';')
for j in range(nt):lines.append('MM['+str(nr+j+1)+','+str(ns+j+1)+']=1;')
lines+=['module M=MM;','print("ORIGINAL_QQ_Q_MODULE_READY");','module G=std(M);','matrix GM=matrix(G);','list keep;','int good;','for(int j=1;j<=ncols(GM);j++){good=1;for(int i=1;i<='+str(nr)+';i++){if(GM[i,j]!=0){good=0;break;}}if(good){keep[size(keep)+1]=j;}}','int nc=size(keep);','matrix K['+str(nt)+'][nc];','for(int a=1;a<='+str(nt)+';a++){for(int b=1;b<=nc;b++){K[a,b]=GM['+str(nr)+'+a,int(keep[b])];}}','print("TARGET_RELATION_MATRIX_BEGIN");','print(string(nrows(K))+","+string(ncols(K)));','for(int a=1;a<=nrows(K);a++){for(int b=1;b<=ncols(K);b++){print(string(K[a,b]));}}','print("TARGET_RELATION_MATRIX_END");','if(nrows(K)==ncols(K)){print("TARGET_RELATION_DETERMINANT");print(det(K));}','print("ORIGINAL_QQ_Q_MODULE_DONE");','quit;'];path=Path('work/4365_'+name+'_polynomial_module.sing');path.write_text('\n'.join(lines)+'\n');Path('work/4365_'+name+'_polynomial_module_metadata.json').write_text(json.dumps({'source':inputfile,'original_rows':nr,'source_columns':ns,'target_columns':nt,'module_order':'position over degree; first original components greater than target components','bytes':path.stat().st_size},indent=2)+'\n');print(path,path.stat().st_size,flush=True)
