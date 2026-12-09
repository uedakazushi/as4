# 有限長さ三、K補空間模型のcheckpoint

2026-10-28 19:18UTC。WIP。有限length4全分類はc29f2bfで完了。今回のlength3は未完。

901は五具体Uの全巡回核を生成、いずれもdimension15(rank51):
三simpleのlambda support1/2/3 (ab-lambda1*d²,ac-lambda2*d²,bc-lambda3*d²,ad,bd,cd)、
squarezero3のlambda rank1/2 (b²-d²,bc,c²-rank2*d²,ad,bd,cd)。
入力と生成903モデルはworkに保存。全length3の網羅模型一覧ではない。

902/906/909で量子Weyl型十分族の全値PBW/トップを検証:
W_(p,q): ba=pab+(1-p)d², ca=qac, cb=-bc/q,
da=i ad/(pq),db=-i pq bd,dc=-i cd。
p,q非零なら全四diamonds、Hpoly、cyclici top、middle detp²/leftminor-i p³でASreg4。
finite3simple/c0の域はp q(p-1)(q²-1)(pq-i)!=0。
canonicalU=ab-d²,ac,bc,ad,bd,cdへ正確に一致。
通常iso候補(未正式化):恒等または(p,q)->(1/p,-1/q)、後者はa/b交換,d固定。
Aut候補genericGm³、唯一fixed(-1,i)でGm³ semidirect C2(a/b交換)。

W2_p: q=1/p,さらにca=qac+(1-q)d²とした族。
baの曲率は1-p、cb=-pbc、da=i ad,db=dc=-i (対応変数)d。
p!=0で同じuniformPBW/top検証、finite3simple/c0はp²!=1。
canonicalU=ab-d²,ac-d²,bc,ad,bd,cd。
通常iso候補p~1/p(b/c交換)、Aut候補Gm²、iso集合p+1/pのkから±2を除く。
どちらも全rank6候補の網羅性は未証明。正式verifier/TeX/Aut証明はまだ未追加。

905 fullQQ:lambda1は17.51secでGB72 DIM5 proper。
lambda2/lambda3は各55sec timeout、結論無し。
907/908 lambda1の正規chart:
v11one/v13oneはGB6 DIM1、v12oneはGB25 DIM4、v14oneはGB11 DIM3、coreはGB11 DIM3。
使ったglobal必要式はv5=2v13,v6=v10=0,2v0+v12=0,2v1+v14=0、
v11v12=v11v14=v11v3=v11v4=v11v9=0。
これらも正式strictCAS replayを追加すること。
coreはv11=v12=v14=v0=v1=v6=v10=0,v5=2v13。
その必要式はv4=v9=0,P=2v2v8v13nonzero、
v7v8-2v2v13-2v7v13-v8v13-2v13²=0、およびv3(v8²+4v13²)=0。
ここから良い中心weight族を上記W_(p,q)へ戻す有理式候補:
q=(v8+2i v13)/(v8-2i v13),
pq=(v13+i v7)/(v7+i v13)。
分母/境界とv3nonzero成分の全成長検証は未完。

v11nonzeroではv13nonzeroを得てtorusでv11=v13=1、他global零を適用。
v7=m=±i、v8=x、v2=((m-1)x-2(m+1))/2、v5=2、P=2v2xnonzero。
全x族のM3rankをQQ(i)(x)またはv11自由パラメータ付きで確認する候補。
m²+1はQQ(i)で可約なので±iは両方明示的に扱うこと。

訂正:中間推論でplanarcurv31の式v3v12+2v12v13=0等をlambda1 globalGBからの式と取り違えた。
それらは実際のglobalGBに存在しない。910のmembership testは非所属を確認しただけで、
CAS backendの異常ではない。全490 inputPfaffianのtorus weight純粋性は確認済。
この誤った中間推論を使わない。907v12oneのGBにはv3が現れず自由パラメータである。
公開済finite4の証明はこの新しい誤読に依存しない。


## 19:43UTC 正式化と追加帰着

fbbe937ff71fc9610e4292b5d228f9019d3864d2はremote mainと19:26UTCに照合済。
二つのW/W2族は正式finite verifier、TeX、CLAIMSへ昇格済、独立監査pending。
code/verify_scalar_quarter_finite_three_quantum_weyl.pyが913PASS。
全p/q非零のPBW4/cyclici256/middledetp²/leftminor-ip³、c0域、fullordinaryiso/Autを含む。
全長さ三網羅性は含まない。
925 complement verifierは五模型の全kernel15/rank51、weight純粋性をPASS。
fat3squarezero rank2は369原始PfaffianとhP-1のstrictQQunitをPASS、全補空間同階数2を排除。
rank1は924fullQQGB39 DIM8 proper、未分類。

921 lambda1 reduction verifierは全域+core+v11one+v14one+bothaxesoneの五strictQQ再実行PASS、
v11/core/v14各二符号の六全パラメータ三次rank43因子分解PASS。
よってv11nonzero、coreのv8²+4v13²=0/v7²+v13²=0、v12/v14一方のみnonzeroを排除。
core良い部分はWへ戻せる有理式をworkで確認、正式全coverageは未追加。
両軸oneの必要形はu=v2,t=v4,y=u+2v7+v8として
u²+y²+1=0、v7=t(2u(y-u)-1)/2、v8=y-u-2v7、
v13=tu²+tuy+t/2-(u+y)/2、v9=t、v3=z自由。
P=2u(u²+1)(2tu-1)²なのでu,y,2tu-1は非零。

917はこのconicをu=i(1-r²)/(1+r²),y=2ir/(1+r²)でparametrizeし、
QQ(i)(r,t,z)上の48x64三次行列rankを計算中。通常DomainMatrix.rankとSSdetは膨張し手動停止、
現在は最小terms pivotの疎行消去へ変更、19:43UTCでpivot26。
最終RANKを確認するまで全conic排除を主張しない。欠落点u=-i,y0はP0で元々不可。
920はu=3i/5,y=4i/5固定、t,z任意のrank43のみ。全conicの証明ではない。
919のu0,y i標本はP0で不適切、結論に使わない。
920初回のコピーが917reportへ出力したため、17reportを削除し20reportへ移してscope訂正済。
現在917reportが現れれば実際の917最終実行の出力か必ずlogで確認。

923 lambda3は飽和を外したhomogeneous quartic idealもQQ/F1009とも55sec timeout。
単にtimeoutを繰返すのでなく、次は射影正規化/低次数行空間/構造的成長条件へ進む。
926は三PDF更新中。新二つの証明をnotes/paperへ、最新要約をplanへ統合。
全体分類は未完、全通常iso/Autは今回十分族の全域のみで、candidate全体への誇張をしない。
