# 最後の平面長さ四模型: 正則候補と証明草稿

18:48UTC更新: この草稿の全coverage・regularity・通常iso・Autは、正式verifier894/896でPASSし、SCALAR_QUARTER_PLANAR_DOUBLE211_COMPLETE.tex と PLANAR_SIMPLE4_COMPLETE.tex、CLAIMS、三PDFへ統合済。以下は18:26時点の探索記録として残す。

2026-10-28 18:26 UTC checkpoint。WIP、正式verifier/TeXへの統合前。
以下は今回の厳密探索と証明の具体的草稿であり、全体完全分類の完了宣言ではない。
独立数学監査・新規性調査は未了。同型/Autの群構造は特に正式有限検証を追加する。

## 四単純点: 全係数の帰着

U=(a²-b²,b²-c²,ad,bd,cd,d²)、全kernel18、unique8Pf459。
872の全QQ計算は3.33秒、GB73/DIM6 proper。全必要式を正式strict replayすること。
特に v11=v12=v13=v16=0、次の12二次式が零:

v4v6,v5v6,v1v4,v2v4,v1v5,v2v5,v0v1,v0v2,
v4(v0-v4),v5(v0-v4),v2(v2-v6),v1(v2-v6)。さらにv4v8=0。

これからfront(v0,v1,v2,v4,v5,v6,v11)は三つの2-planeに被覆される:
A=(lambda,0,0,lambda,mu,0,0)、
B=(0,lambda,mu,0,0,mu,0)、
C=(lambda,0,0,0,0,mu,0)。
front全zeroではSSPfaffianzero。879は全六S3置換を全66kernel成分で検証した。
AはS3によりB/Cへ移り、a/b交換はAのlambda/muを交換するのでlambda非零にできる。
T2(abc共通alpha,d独立delta)でlambda1とする。

mu!=0ならGa3(D,F,H)でv3=v9=v7=0、その後P=-mu*v17でv17nonzeroを得て、T2残余でv17one。
880/881のgenericQQchartはGB(v5*h+1,v15,v14,v10)、従って全候補は
v0=v4=v17=1,v5=t!=0、他zero。
mu=0ならP=-v14*v7で両方nonzero、GaD/Hでv3/v9zero、torusでv7one、GaFでv15zero。
880/881のboundaryQQchartはunitで全排除。

## 四単純点: 明示族と全値の正則性

上の族の関係は

a²=b²=c²,
ca-ac+t(cb-bc)=i d²,
da=i ad, db=i bd, dc=-i cd。

x=a+t b,y=a-t b と置き、mu=2(1-t²),nu=2(1+t²) とすれば

yx=-xy+mu c², y²=-x²+nu c², cx=xc+i d²,
xd=-i dx, yd=-i dy, cd=i dc。

追加三次規則 ycc=ccy は既存二次関係の帰結である。
元のa,b,cでc²はa²=b²=c²によりa,b,cと可換、dとは反可換。
従ってc²はyと可換。889は7規則の全8overlapsを全tで検証PASS。
標準語 d^r x^s c^n (yc)^m (1又はy)、H=(1-z)^-4。
q=c²は標準語のc-prefixを2増やし符号だけ変えるため左右正則。
A/(q)はcc=0を加えた7二次規則で全8overlaps PASS、従ってPBW/Koszul。
**これだけから逆向きの正規二次拡大Koszul定理を仮定しない。**

正則性の独立した十分性証明:
theta=diag(1,1,-1,i) on(x,y,c,d)はAの自己同型。
Zhang twist A^thetaの関係は

yx+xy+mu c²=0, y²+x²+nu c²=0, cx+xc-d²=0,
dはx,y,cと可換。

その二次双対は E=S[D;sigma]/(D²+XC)、
S=k[X,Y,C]/(X²-Y²,YC,C²-mu XY-nu X²)、sigma=-Id on S1。
891は原始Rからx/y変換(det=(1+i)/(64t³))とこの10双対関係の完全一致を検証する。

Sの三二次式は全t!=0で正則列:
YC=0でY=0ならX=C=0。C=0ならY=+/-Xで、
nu+mu=4、nu-mu=4t²が単元なのでX=Y=0。
従って射影共通零点無し、Sは二次完全交差、Koszul/Frobenius、H=(1+z)^3。
S[D;sigma]はKoszul。D²+XCはcentral、Dについてmonicなので左右正則。
正方向の正規正則二次商のKoszul下降によりEもKoszul。
E=S⊕SDはFrobenius(トップtraceはS3Dの係数)でH=(1+z)^4。
従ってA^theta、さらにAはASregular4。元の巡回topからNak+iI、c0、指定plane4simple。

## 四単純点: 同型とAutの草稿(正式検証待ち)

plane4simpleのPGL安定化群S4は符号付き座標置換(24個)で実現。
GL全安定化群はこのS4、abc共通scalar/d独立scalar、d方向Ga3。
frontの三planeは原点以外互いに交わらないため、canonicalAを保つ有限部分は8個。
Ga3の正規化はt!=0で一意なのでcanonical間のGaはzero。
従って通常isoは t'=+/-t 又は +/-1/t。
明示map:b->-bはt->-t、a/b交換とd->sqrt(t)dはt->1/t。
iso類集合はu=t²+t^-2の全k。

Aut案:一般t4!=1はGm×C4、generator g:a,b固定,c->-c,d->i d。
t²=1ではさらにh:a/b交換,c->t c,d固定がorder2で可換、Gm×C4×C2。
t²=-1ではr:a->-b,b->a,c固定,d->delta d(delta²=t)がorder8、Gm×C8。
r4はd->-d、gはr²と共通scalarから生成される。

## 二重点+二単純点: 全候補帰着と二つの正則点

U=(a(b-c),bc,ad,bd,cd,d²)、kernel18、unique8Pf458。
L=v1+v2+v11,rho=-v12-v13+(v8+v9)/2。
K_ab+K_acのSS行は(0,0,0,L-v4/2,-L-v4/2,rho)。
v4=L=rho=0ならb=c,d=0の平方商が指数増大する。
Ga3(dせん断)でrho'=rho+F(L-v4/2)-H(L+v4/2)。
v4!=0ならv4one、GaF/Hでrhozero(両係数は同時zeroにならない)、GaDでv7zero。
v4zero/LnonzeroならLone/Gaでrhozero。
v4=Lzero/rhononzeroならrhoone。
882/883のLoneとrhooneはQQunit、v4oneだけproper(GB13)。

v4one properの全係数:
v1=-1/2,v2=1/2,v3=-2A,v4=1,v5=-B,v6=B,
v10=-4A²,v12=A,v13=-A,v15=C-8BA²,v17=C、他zero。
P=-C+4BA²nonzero。
残余F=-2A,H=2A,D=-4BAはAをzeroにしCをC'=C-4BA²nonzeroにする。
T3(a alpha,b/c beta,d delta)でv4/C'をone、BnonzeroならBもone。
従って標準候補はepsilon=0,1の二点:
v1=-1/2,v2=1/2,v4=1,v5=-epsilon,v6=epsilon,v15=v17=1、他zero。
888は両点でorder d<b<c<aの全四PBWdiamonds PASS。
891は両点のtop左4minor非零とSSdet=1を確認する(未展開Gaussian式の修正後のログを使用)。
PBW/Koszul/Hpolyとtop4/6/4 pairingsから両点ASregular4/Nak+iI。

同型/Aut草稿:全plane安定化群はT3×Ga3とb/c交換。
Bzero/nonzeroは不変なので二点非同型。canonical間Gaは一意にzero。
epsilon0はdelta²=alpha beta、Aut=Gm²×C2(b/c交換)。
epsilon1はalpha=beta,delta=+/-beta、交換を伴うとalpha=-beta,delta=+/-i beta。
Aut=Gm×C4、generator a->-a,b/c交換,d->i d。

## 次の作業

1. 891の最終PASSと二つのtopminorを確認。
2. helperへplanar_simple4(T2)/planar_double211(T3)を追加(count459/458)。
3. 各全coverageをstrictCAS replayへ統合:4simple global必要式+generic+boundaryの3回、211の3回。
4. regularityの有限証明書、全scheme安定化群・iso/Autを正式verifierで検証。
5. TeX/PDF、CLAIMS、監査記録を更新。これで全6planar-length4模型が完了する見込み。
6. 全finite4のnondegenerate九模型は既に完了。次はfinite退化length<=3、empty、positivebase。

注意:875/876の初回front-minor実験は係数serializer誤りと未生成inputのため無効。
877で修正し876再実行は有効だが、7変数front-minorはdim5で十分な帰着を与えなかった。
以前のHANDOFFのrankB<=2ならGS指数という案は不正確:
Cのd次数zero5空間からpositive全7空間へのblock E=[B|g]のrankを使うべきで、
B(rank低dpart)だけではd²列gがrankを補える。まだこの構造補題を定理として使わない。
