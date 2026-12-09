# 部分結果と全体の被覆

**第471版で対象全体の分類を証明した。** [全体定理・族の使い方](CLASSIFICATION.md)。以下の経路と課題の記述は各段階の研究記録として保持する。


[負恒等の全終端表](proofs/SCALAR_MINUS_TERMINAL_COVER.tex)が純交換子全次元と混合階数全十四型の被覆を与える。

[四単根の中心対称スペクトル](proofs/SCALAR_MINUS_ZERO_SIMPLE_CENTERED_COMPLETE.tex)を全係数・全支持で分類した。[非中心対称四辺](proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_PROJECTION.tex)でも最後の七支持を排除した。[非中心対称の五辺十支持](proofs/SCALAR_MINUS_ZERO_SIMPLE_FIVE_BINARY_COMPLETE.tex)は有限集合の全ファイバーで排除した。[非中心対称の六辺五支持](proofs/SCALAR_MINUS_ZERO_SIMPLE_DENSE_SPECTRAL_REDUCTION.tex)のうち[九矢の支持55](proofs/SCALAR_MINUS_ZERO_SIMPLE_SIX_BINARY_CYCLE.tex)を排除した。ここまでで十矢以上の四支持に帰着する。[十矢の61・62](proofs/SCALAR_MINUS_ZERO_SIMPLE_SIX_BINARY_TEN_SPECTRAL.tex)はそれぞれスペクトル平面の真閉部分集合に限られる。四支持は[特異な星の四形](proofs/SCALAR_MINUS_ZERO_SIMPLE_SINGULAR_STARS.tex)で覆われる。[十矢二支持の全排除](proofs/SCALAR_MINUS_ZERO_SIMPLE_TEN_COMPLETE.tex)により、その後の[十一矢の全排除](proofs/SCALAR_MINUS_ZERO_SIMPLE_ELEVEN_COMPLETE.tex)で未決は[十二矢66の例外スペクトル](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_GENERIC.tex)のみに限られる。 [十二矢の階数低下の全排除](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_DROP.tex)により、階数二の特異な星は重心外かつ四行独立の場合だけを残す。 [重心を含む場合の階数一の全排除](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_ONE_CENTROID.tex)も得た。 [重心が四根中にある場合の全排除](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_CENTROID_COMPLETE.tex)により、この支持の未決スペクトルはどの根も重心と異なる。 [階数一の導関数一致曲線](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_ONE_CONIC.tex)の二つの非空ファイバーは次数六の次元86で非該当となる。 [三つの階数一の星を排除](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_TWO_COVER.tex)した結果、十二矢の全正則候補は四行独立な稠密階数二の星で覆われる。 [二つの可逆な星の排除](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_TWO_INVERTIBLE.tex)により、全平坦点に三つ以上の特異な星がある。 そのうち[一つか二つは階数一](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_ONE_REQUIRED.tex)である。 [最後の十二矢の全平坦点](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_COMPLETE.tex)は頂点を取り直せば二つの既知の四次ファイバーに限られ、すべて次数六で外れる。

[五・六辺の被覆](proofs/SCALAR_MINUS_ZERO_SIMPLE_FIVE_SIX_BINARY.tex)により、中心対称四単根で未分類の支持は六辺十二矢の一つだけである。非中心対称の四辺は八支持、五・六辺の未分類部分は九矢以上である。

四辺では[中心対称全域と非中心対称の八矢以下](proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_SUPPORTS.tex)を分類した。非中心対称で三文字係数が非零の残部は九矢以上の15支持に限る。

四単根では[二文字交互係数が高々三辺の全域](proofs/SCALAR_MINUS_ZERO_SIMPLE_THREE_BINARY_COMPLETE.tex)を分類した。一〜三辺では符号不変部分で尽くされ、零辺では非中心対称スペクトルの二同型類が加わる。四辺では[中心対称・二周期の正則二同型類](proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_PAIRED_CYCLES.tex)も分類した。三文字項が非零の未分類部分は四辺以上である。

2026-11-11 JST / v17。これは現在の研究地図であり、全主張の独立監査済み一覧ではない。各結果の正確な仮定・証明・有限証明書は CLAIMS.json と対応する research/proofs を参照する。

| 領域・対象 | 原稿にある到達点 | 既存監査の確認範囲 | 残る区別・義務 |
|---|---|---|---|
| Q/V二族 | 全非零パラメータの非同型、族内同型、自己同型 | 証明の所在・既処理特殊値を確認 | 全証明の独立監査、新規性、他族との関係 |
| 四次非共鳴 | 量子アフィン四次元空間への認識 | 正確な追加非共鳴仮定を保持 | 全モジュライでの稠密性は主張しない |
| 重複固有値・Jordan型 | 多数の部分分類・排除・Ore帰着 | 主張台帳と証明を保持 | 有限型の列挙だけで全被覆を結論しない |
| スカラー中山の諸層 | 射影形式・基点支持ごとの部分分類 | 主張台帳と証明を保持 | 他の射影形式、特別係数、各チャートの被覆 |
| 第一形式の一般係数 | 三Pfaffianブロック、CM、次元3、次数125 | 新しい解消の形式計算と論理依存を確認 | 正則な十八切断の元証明書の独立再実行 |
| 第一形式の可換必要条件環 | Gorenstein、標準加群 R(3)、全Betti表 | 一般五次交代複体とBetti整合を独立実行 | AS代数の解消とは別。重根への延長は別課題 |
| 三次被覆の重根、t非零 | 係数対合による十五必要式 | 元390恒等式、全係数、具体的階数15対10 | xy非零では別の新表示で可逆同定が完成。xy零とAS十分性は残る |
| 第一形式 t=0 | 全閉分類の原稿がある | 現行成果として保持 | 今回は全証明書を再実行していない |
| K二パラメータ変形 | 全閉AS条件・同型類の原稿がある | 現行成果として保持 | 一般第一形式や全AS4への網羅性とは異なる |
| 二重根のrank0、xy(κ−1)(t²−4)P非零 | 元の二つのPfaffianによる選択Pチャートの全閉排除 | 線形条件rank8、三小行列式への変換、三平面、元Pfaffian恒等式と改変入力の拒否 | rank2、P零、xy零、t²=4、三重根はこの結果の範囲外 |
| 二重根面のその他の部分 | 一般排除、多数の閉曲線・固定係数排除 | 未解決の加群所属と構造上の障害を区別 | S21局所化環上の必要性、未処理閉係数、P零部分との関係 |
| 非Koszul二次Frobenius例 | Hilbert級数(1+t)^4、非線型Torの例 | 12規則・35重なり、41項/52項の証明書、標数2以外への拡張、標数零Tor次元2を確認 | 正標数での正確なTor次元は未主張、文献比較、AS分類との別問題性 |

新結果は xy非零上の元Q15を、重根とt=0を含め非エタールPfaffian係数イデアルへ可逆に同定する。特殊ファイバーの高さや元の全Pfaffianの十分性は含まない。

## 二対二符号対合の可逆鉛筆

可逆接線の正則域は b(2b²+1)(b²−1)≠0。可逆割線は候補域で a²≠1 が必要十分で、全自己同型群と単冪中央化群も決定した。半単純基底の未完参照は負恒等に限られる。[可逆割線と全分岐](proofs/SEMISIMPLE_DIRECT345_SECANT_SURFACE.tex)。負恒等の半単純混合階数三では三元正則商に対する導分安定性仮定を除いた。[三次欠損等式](proofs/SCALAR_MINUS_ZERO_RANK_THREE_SEMISIMPLE_TERNARY_CORE.tex)。同じ三元核の[平方なし全係数](proofs/SCALAR_MINUS_ZERO_RANK_THREE_NONSQUARE.tex)と[三平方方向の全表示・同型・全群](proofs/SCALAR_MINUS_ZERO_RANK_THREE_THREE_SQUARES.tex)を決定した。二方向で[横断平方係数非零の全係数・全群](proofs/SCALAR_MINUS_ZERO_RANK_THREE_TWO_SQUARE_TRANSVERSE.tex)を決定し、純二文字部分を排除した。[横断線形の全排除](proofs/SCALAR_MINUS_ZERO_RANK_THREE_LINEAR_WINDOW.tex)により二方向の全分類が揃い、この三元核では一方向だけが残る。[一方向の射影定理](proofs/SCALAR_MINUS_ZERO_RANK_THREE_ONE_SQUARE_PROJECTION.tex)により三種の直線・五形の鉛筆の持ち上げに絞り、さらに[交代直線の全排除](proofs/SCALAR_MINUS_ZERO_RANK_THREE_ALTERNATING_LINE.tex)で直線を階数一の二型に限った。その[積型](proofs/SCALAR_MINUS_ZERO_RANK_THREE_PRODUCT_LINE.tex)と[平方型](proofs/SCALAR_MINUS_ZERO_RANK_THREE_SQUARE_LINE.tex)も全排除し、二次元射影の五型に限った。[共通因子の全排除](proofs/SCALAR_MINUS_ZERO_RANK_THREE_COMMON_FACTOR.tex)により現在は三型が残る。[二平方射影の三次条件](proofs/SCALAR_MINUS_ZERO_RANK_THREE_SECANT_SQUARE_PENCIL.tex)に続き、[二平方型の全係数正則性・同型・群](proofs/SCALAR_MINUS_ZERO_RANK_THREE_SECANT_SQUARE_REGULAR.tex)を得た。[交差積型の排除](proofs/SCALAR_MINUS_ZERO_RANK_THREE_CROSSED_PENCIL.tex)・[接線型の排除と全分岐の系](proofs/SCALAR_MINUS_ZERO_RANK_THREE_TANGENT_PENCIL.tex)により、零交換子・混合階数三の存在判定が全域で揃った。 一交換子・混合階数三では[非水平束の混合対称ブロック零](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_ZERO_BLOCK.tex)の全対が存在し、全群と単冪共役も決まった。[特異鉛筆の全分類](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SINGULAR_PENCIL.tex)・[結合零の排除と必要条件](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_UNCOUPLED.tex)により未被覆は水平鉛筆が非退化形式を含む場合。結合 V=0 の指定線から[全係数の必要十分判定・同型・群](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_UNCOUPLED_COMPLETE.tex)を得た。[交代ブロック間の曲率零の全排除](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_ZERO_CROSS.tex)により、未被覆は非退化な水平形式を含む V≠0・rank F=1 に限る。このうち[平方結合・特異第二形式の全対象](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SQUARE_SINGULAR.tex)は λ∈k× で尽くした。[非退化第二形式](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SQUARE_SMOOTH.tex)では接触する二成分を全排除し、横断曲線 p²K=1 も次数五で排除して横断二係数の全同型を条件付きで決定した。[横断族の八階数判定](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SQUARE_TRANSVERSE_REGULAR.tex)で全閉点の正則性を判定し、(1,0) の実在を確定した。これで階数一の平方結合は完了。非平方結合では [第二束方向の自己対零](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_BINARY_NULL_PAIRING.tex)と、[自己対非零かつ G=0](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_BINARY_ZERO_VERTICAL.tex)を全係数で分類した。[G≠0・第一自己対零](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_BINARY_NULL_FIRST.tex)も全係数で分類し、残余の必要十分な平坦化条件 (BR) を得て t₀=0 を全排除した。[最終五表示と横断非等方の八階数](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_BINARY_INVERTIBLE.tex)で一方向結合を全分類した。[階数二結合での平面内曲率の排除](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_RANK_TWO_IN_PLANE.tex)により、非水平束は rank V=2 の横断表示 (RT) に限られる。[横断階数方程式と特異束の二族](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_RANK_TWO_TRANSVERSE.tex)で J が特異な全域を分類し、可逆 J の二行を得た。[可逆束の同型と例外直線](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_INVERTIBLE_ORBITS.tex)で全同型と単冪中央化群を決定し、(ID) の A=B=D=0 の正則性も全係数で決定した。[符号固定部分](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_INVERTIBLE_FIXED.tex)は B=D=0 の全域で g≠0 が正則性に等しい。[対角の第二垂直係数零の全分類](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_INVERTIBLE_BINARY_SLICE.tex)で B=0 の全域を判定した。[反対角の第二垂直係数零の全分類](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_ANTIDIAGONAL_SLICE.tex)により反対角 D=0 も確定した。[反対角表の完成](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_ANTIDIAGONAL_NONZERO.tex)で D=1 も全係数を判定した。[対角表の完成と半単純星型の被覆](proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_DIAGONAL_NONZERO.tex)で B≠0 の全域も判定した。一交換子・混合階数三の[冪零旗の必要条件](proofs/SCALAR_MINUS_ONE_ODD_NIL_FLAG_VERTICAL.tex)により縦平方のない五平面と射影階数一を排除した。符号対合で u=0 も排除した。[混合方向の横断性と係数行列の可逆性](proofs/SCALAR_MINUS_ONE_ODD_NIL_FLAG_PAIRING.tex)を証明した。[冪零旗の全正則表示](proofs/SCALAR_MINUS_ONE_ODD_NIL_FLAG_COMPLETE.tex)で横断・可逆の場合を全閉点で決定し、一交換子・混合階数三の全分岐を完結した。零交換子・混合階数五では[単固有値 Jordan (3,1) 型](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_NIL_THREE.tex)の全係数の正則性・同型・群を決定した。[二固有値 (2,1)+1 の十三表](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_XP.tex)では Qxp を主項とする四表の全係数・群が決定済みであり、[四表の全排除](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_EMPTY.tex)、[線形三表の全分類](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_LINEAR.tex)によって残りは二表である。[二表の u=0 軌跡](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_BOUNDARY.tex)で候補と第六次の除外軌跡が決定し、[自己対合零の二表の全正則点](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_BOUNDARY_FINAL.tex)で残りが全て正則と判明した。[非零自己対合かつ t=0](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_AXIS.tex)で得た全平坦化のうち三曲線を除く全点は[正則であり同型と群も決定した](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_AXIS_FINAL.tex)。[ut≠0 の全平坦化](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_OPEN.tex)を合わせ、残り二表の係数候補と正則時の群が全点で明示された。[両対合非零で j=0 の全点](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_OPEN_ZERO_J.tex)も分類し、[ε=0 の残る全二次曲線](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_OPEN_SINGLE_SQUARE.tex)では各基底で三点だけが非正則となる。[ε=1 の全二次曲線と階数五の統合定理](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_OPEN_TWO_SQUARES.tex)で四断面以外の全点を正則と決定し、零交換子・混合階数五の全型を完結した。[重複固有面の二型](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_PURE.tex)は十一表・八表で、補面だけに載る五表が決定した。[固有面次数零・二の証明](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_EVEN.tex)は半単純補面の残る八表で r²≠−1 の同範囲を全分類する。[四乗根の証明と Jordan 補面の障害](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_FOURTH.tex)を合わせ、同範囲は全固有値比で完結した。[固有面内四表の全分類](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_U_ONLY.tex)により、十九表のうち両平面に成分を持つ十表が残っていた。[Jordan 補面の全分類](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_JORDAN_FINAL.tex)で四表が解決し、半単純補面の六表が残っていたが、[固有面成分が階数一の三表](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_RANK_ONE.tex)の全排除で、十九表中十六表が完成した。未完は半単純補面の階数二混合支持三表である。これらでも[四混合対合の一成分だけが非零の部分](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_SINGLE_ENTRY.tex)と[同じ列だけが非零の部分](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_SAME_COLUMN.tex)と[同じ行だけが非零の部分](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_SAME_ROW.tex)は全排除した。[対角二成分](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_DIAGONAL.tex)は四乗根の二次曲線に限られ、全点正則性は未決。[自己対合零の三・四成分](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_ZERO_SELF.tex)も全候補を被覆した。[自己対合非零の不変等方旗](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_FLAGS.tex)で全支持の階数条件候補を構成できる。[三成分の二次曲線](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_ENTRY.tex)で交差対合零を排除し、非例外比の全候補を明示した。[三成分の原始四乗根](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_FOURTH.tex)では二境界を除いた有理曲面だけを残した。[負一比の三成分](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_MINUS_ONE.tex)は自己対合ごとの直線で尽きる。[二次曲線の二境界の次数障害](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_CONIC_BOUNDARY.tex)で二符号と負一比の原点を排除した。[三成分の負一比](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_KOSZUL.tex)は全係数AS正則性、全同型、群まで分類し、比が二にも実在点を得た。[三成分の原始四乗根](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_FOURTH_REGULAR.tex)も全点AS正則性と全同型が決まった。[三成分の一般比](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_THREE_GENERIC_REGULAR.tex)も四点の指数成長と余集合の正則性で全分類した。三成分は全固有値比の全係数で完結。[対角二成分の分類](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_DIAGONAL_REGULAR.tex)で二成分も全配置・全係数の正則性、同型、群まで完結した。四成分のうち[自己対合零・負一比](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_OPPOSITE.tex)も全係数の正則性と同型を分類した。[自己対合零・他の比の交差対合零](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_CROSS.tex)も全点正則で、自己対合零の全同型作用は既知。[一平方零境界](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_SQUARE.tex)で各曲線の一点を除く全点を分類した。[等平方と四乗根比](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_RESONANCES.tex)も全点を分類した。[自己対合零の全固有値比](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_GENERIC.tex)は一つの二次式と負一比の既分類で完成。[四成分の自己対合非零・交差対合零](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NONZERO_SELF_ZERO_CROSS.tex)では二つの混合比以外は空。[混合比正一](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_EQUAL_MIXED_GROWTH.tex)を二つの平坦化候補の指数成長で全排除。[混合比負一・固有値比負一](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_OPPOSITE.tex)も全点で分類した。[原始内部係数の双曲線](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_PRIMITIVE.tex)では非四乗根比の全点が正則。[原始固有値比の例外面](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_CRITICAL.tex)も四曲線を除いた全点が正則であり、原始内部係数を完結した。[非四乗根内部係数の固有値共鳴と逆比](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_RESONANT.tex)は全排除した。[非共鳴二次曲線](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_REGULAR.tex)では二極・二障害の外が正確に正則となり、自己対合非零・交差対合零の四成分は全分類された。[両対合非零の混合比負一](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_NEGATIVE.tex)は全比で排除した。[両対合非零・負一固有値比の k+1=tu](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_OPPOSITE.tex)も全直線の存在・正則性・同型・群を決定した。[釣り合う四成分の平方係数と二共鳴](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_RESONANT.tex)で全固有値比の入力を縮約し、非原始比の二共鳴を排除した。[原始四乗根で合流する二共鳴面](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_SURFACE.tex)で無限遠直線まで分類し、二共鳴は全比で完結した。[非共鳴の全候補曲線](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_CONICS.tex)を二つの例外射影まで決定した。[二つの例外射影](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_POLES.tex)の正則点と同型を全分類した。[通常射影の全乗法群座標と同型](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_TORUS.tex)を決定した。[通常射影の混合比一](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_EQUAL.tex)で全基底の正則性を決定した。[原始四乗根の通常射影](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_PRIMITIVE.tex)も全分類した。[釣り合わない負一固有値比](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_UNBALANCED_OPPOSITE.tex)を全排除した。[釣り合わない残る混合比一](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_UNBALANCED_FINAL.tex)も全排除した。[通常射影で平方が一方だけ零の全点](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_SINGLE_SQUARE.tex)の正則性と同型も決まった。[両平方非零の残りの全候補と傾き曲線の全退化](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_TWO_SQUARES_COVER.tex)を決定した。[等しい非零平方とその行交換](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_EQUAL_SQUARES.tex)では正則性と同型を決定した。[通常射影全体の有理基底と第一対の全階数低下](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_RATIONAL_BASE.tex)を決定した。[第二対の指数成長二次式とその全退化](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_ELLIPTIC_FLAGS.tex)を決定し、四平面の階数を満たす稠密開集合で正則性を証明した。[明示基底開集合上の全正則点](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_BASE_OPEN.tex)では二つの一次式と二次式で十分性まで判定できる。[全基底での判定と四成分両対合非零の場合の分類](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_ALL_ORDINARY.tex)で特殊基底を含めて決着した。偶次数のうち[偶次数で両対合が非零の部分](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_EVEN_WEYL.tex)では全係数で存在・正則性・同型を決定した。[交差対合零の境界](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_EVEN_ISOTROPIC.tex)の二族も[全係数の正則性・同型・全群](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_EVEN_ISOTROPIC_FINAL.tex)を決定した。同じ証明末尾の系で重複固有面の半単純補面十一表と Jordan 補面八表を全て照合した。

## 全体を読むための骨格

| 層・帰着 | 正確な現状 | 次の義務 |
|---|---|---|
| 全対象→半単純基底Bと単冪G | UNIPOTENT_UNTWISTの一般帰着を今回本文監査。組の同型、Aut中央化群まで含む | Bの全分類とAut_gr(B)内の単冪共役。任意基底の相対stack同値は未主張 |
| ν=Iの全CY層 | CY_COMPLETEに交換子次元0〜6を覆う統合証明あり | 重要依存、全特殊値AS十分性、全族間同型の独立監査。これを単なる未分類に戻さない |
| 混合非共鳴 | MIXED_NONRESONANCEの30混合条件による量子多項式認識あり | 適用域外の被覆。全モジュライで稠密とは言わない |
| scalar -I, ±iIと残余共鳴 | 完全な部分層と未処理部分が併存 | 正確な固有値条件と境界接合。既処理特殊値の再発見を避ける |

CYの有限atlasには代表の重複があり得るが、全族間同型の必要十分条件があれば分類として有効。族数・box数・証明数は成分数でも完成率でもない。

第一形式はscalar ±iIの一部にある局所必要条件の問題である。rank2の処理は重要な局所課題だが、全体の次の課題を自動的に決めない。選択時にAS十分性・既知族同定・被覆縮小のどれを目指すか記す。

## 誤りを避ける境界

- Pfaffian必要式を満たすことと AS 正則性は同値と確認されていない。
- 分裂体上の一般同定は、判別式零における同定を与えない。通常トレースは非被約成分を失う。
- 一点の非零小行列式はその点および対応する開集合の下界を与える。全閉値の一定性は別の定理。
- 全候補での一次式消滅、AS軌跡上の消滅、Pで飽和した根基への所属、次数を指定した加群所属は強さが異なる。
- 二つの分母が互いに素でも、二変数環でそのイデアルが単位とは限らない。

## 主張の検索

主張 ID の共通接頭辞は `C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-I-`。末尾 `THREE-PFAFFIAN-BLOCKS`、`TZERO-ALL-CLOSED-CLASSIFICATION`、`K-DEFORMATION-ALL-CLOSED-AS`、`DOUBLE-CUBIC-...` で検索できる。新しい構造結果は `C-FIRST-I-COEFFICIENT-FROBENIUS-DESCENT`、`C-FIRST-I-GENERIC-GORENSTEIN-RESOLUTION`、`C-FIRST-I-FINITE-CUBIC-EXACT-PFAFFIAN-DESCENT`、`C-FIRST-I-DOUBLE-ROOT-RANK-ZERO-EXCLUSION`。

全体の完了には、上表の領域が全対象を覆うこと自体の証明と、族間の重複・同型の処理を要する。

## 2026-11-10：rank2の構造帰着

選択A01チャートでQ15を値3+jet3+単根5式へ、P非零で元495主8-Pfaffianを15本へ厳密に帰着。
証明はresearch/proofs/FIRST_I_RANK_TWO_CHART.tex、適用域照合はresearch/audits/SEMISIMPLE_ATLAS_003.md。
これは局所イデアル一致であり、未分類域の新しい排除やAS十分性ではない。

## 反射反変一次式の閉値拡張

S21域でZ=3L1+2yL2の必要性を明示有限集合Eの外へ延長した。
Eは反射商上の各735項・全次数48の二式で与え、係数点数は高々4608、tau=3に例外なし。
証明はFIRST_I_FINITE_LINEAR_EXCEPTIONS.tex。既存所属と反射が依存である。
当初の個別一次式の曲線残余は、後段の基底置換により有限集合へ縮小した。AS十分性・全被覆は未解決。

## 残余L2曲線の検証状態

親の元入力再構成・828消去・両標的494行は固定バイト検証用コピーで完全再実行し、元一次式の36反射成分も確認した。
新しい閉係数域の排除は得ていない。L0=Z=0,L2=1の9変数入力を保存し、3つの係数体消去はtimeoutとして記録した。
304列の有限体階数300は標数零の階数上界ではない。詳細はresearch/audits/FIRST_I_L2_CURVE.md。

## 例外係数の数体と共通小行列式（現行）

許容例外は1184次既約終結式で分離され、kappa被覆上2368点、r,t標識付きで14208点。
それぞれ一つの数体で、Q(i)拡大後も標識付き係数は一つのGalois軌道になる。
共通の300小行列式を証明し、全例外上の標的所属を194行・四源の判定へ帰着した。
証明はFIRST_I_EXCEPTION_LENGTH.tex。Galois共役を次数付きk代数同型と同一視しない。
例外上のZ必要性、他の曲線上のL2、AS十分性や全分類は未完。

## 源階数による有限例外上の必要性

四つの明示整数源関係を全494行で検査し、選択304源の一般階数300を確定した。
例外数体上の共通300小行列式で所属を延長し、従来の2368例外点でもL0=L1=L2=0が必要となる。
Z必要性はS21の全閉係数に拡張された。証明はFIRST_I_SOURCE_RANK_EXTENSION.tex。
D=0,Dref!=0のL2と反射側L0の残余は、さらに後段の基底置換で有限集合へ縮小した。AS排除・十分性・全被覆は未完。

## 個別一次式も有限係数集合へ縮小

親分子と四源関係の差を全2400成分でDにより整数整除した。
新しい四分母G0..G3を用い、L1=L2の残余はF=V(D,G0,G1,G2,G3)、三一次式の残余はFと反射像に含まれる。
DとG0の共通曲線はなく、Fの幾何学的(kappa,tau)点数は高々3159。
FIRST_I_CURVE_LINEAR_EXTENSION.texを参照。有限集合の排除、AS十分性、全同型は未完。

## S21の三構成一次式は全閉値で必要

FIRST_I_ALL_CLOSED_LINEARS.texで28係数多項式の単位イデアルを証明し、有限係数残余も解消した。
L0=L1=L2=0は元P可逆rank6候補のS21全閉値で必要。全根と両中山符号を含む。
境界長さ下界3と195+1、厳密な最高次数の上界、二つの90次多項式行列式の互いに素性が証拠。
次は追加A0の全閉必要性、または固定六表示への全閉包含である。AS排除・十分性・全被覆・同型は未完。

## 三乗根係数枝の一般A0必要性

kappa^2+kappa+1=0、幾何学的一般tauで、元P可逆rank6候補のA0=0を新たに証明した。
FIRST_I_CYCLOTOMIC_A0.tex。追加の元Pf35を含む34本、41除去式のQ所属、全62標数零恒等式による。
当該枝の一般A1/A2は次の新証明で解消。全閉tauと四点数は未証明。旧33本の有限体欠損はAS反例ではない。

## 三乗根係数枝の一般元候補をAS排除

FIRST_I_CYCLOTOMIC_GENERIC_EXCLUSION.tex。A0核でPA1/PA2の二次イデアル所属を標数零で証明した。
固定G6への包含を全18係数、kI6の自由行、minor012=k^4H^3で導く。
既存の固定六表示全閉排除により、当該枝の幾何学的一般tauの元候補は全て非AS。
当該枝の有限閉tau、他の二分母曲線、全S21の追加一次式、全AS4分類は未完。

## 三乗根枝の18/32重み極の全閉AS排除

FIRST_I_CYCLOTOMIC_CLOSED_POLES.tex。旧34-Pf重みの残余18次・32次因子上の全100係数対をAS排除した。
共役9次二数体・16次二数体の全係数を扱い、剰余体点は正階数下界にだけ用いる。
新Pf36と別のPf35基底で全62成分を検証し、全実逆元の可逆性を確認した。
これら100点を未解決として再起動しない。他のG先頭係数・Q階数小行列式等の極は残る。

## 三乗根枝の全閉A0核と追加10閉係数対

FIRST_I_CYCLOTOMIC_UNIFORM_KERNEL.texで、三乗根S21の全許容係数についてA0=0から固定G6への包含とAS排除を証明した。
575元源、次数4以下・整数定数分母だけの重みの全660多項式恒等式で、G41の先頭係数・三次階数・正除算の極への依存を除去した。
さらにtau24と二つの二次極の全10係数対で元A0必要性を全495行で導き、既存100点と合わせ110閉係数対を排除した。
当該枝の残る含意は全S21元候補のA0必要性。A0を仮定せずに全枝を排除したとはまだ主張しない。

## 全量子基底の単冪共役・持上げ・中央化群

QUANTUM_UNIPOTENT_LIFTS.texで全非零qの量子基底を処理した。実Autは行一致類のGL積と有限類置換群で、単冪は恒等成分に入り整数分割の組で尽くされる。
全特殊値AS十分性、全族内外同型（二十四置換）、全中央化群まで同じデータで決定した。元の持上げが量子表示を持つことは仮定しない。
同じGL4中山Jordan型でも非同型の二つの持上げがあり、実Aut内共役を省略できない。
Q/V全非零係数では全Autの恒等成分がトーラスなので、単冪持上げは恒等だけである。重複スペクトル点も含む。
量子・Q/V以外の半単純基底と、その単冪共役・中央化群、全体被覆は未完。

## 非量子CY基底 [u,v]=bc の全単冪持上げ

b,c中心のbc基底について、全7正規形・全特殊値AS十分性・全同型・全中央化群と成分を決定した。
U=IではdetCの非零値modulo±、U=Jでは中心第一列の非零二次値dが連続不変量となる。
Jordan型22/31だけから同型を決めず、実Aut内の共役を解いた。量子/Q/V基底の全持上げとの非交差も証明。
CENTRAL_BC_UNIPOTENT_LIFTS.tex。次はb²基底の全単冪、他の非量子基底、全体被覆。

## b²基底と純交換子五次元以上の標準基底を完了

CENTRAL_SQUARE_UNIPOTENT_LIFTS.texで中心二平面b²基底の全12単冪型、3符号パラメータ族、全AS十分性・全同型・全中央化群と全成分を決定した。
量子可換基底・bc基底と合わせ、標準半単純基底がスカラー中山で純交換子関係が五次元以上の全対象を完成した。これは元A自身の交換子次元を仮定する主張ではない。
純交換子四次元以下や非スカラーの他の半単純基底、元A0と全体被覆は未完。次は有限の実群内共役判定atlasを構成する。

## 一様な有限単冪atlasと中山半単純部分Iを完了

FINITE_UNIPOTENT_ATLAS.texは、証明済み半単純基底の実関係を保つ全単冪を76以下の明示式で覆い、全同型を最大17変数61式の可換Groebner計算で有限判定する。
同一点の全零点と行列群演算が全中央化群を与える。実AutをGL4で置き換えず、全rank/pivot chartを保ち全閉係数を覆う。
本研究が許す「有限許容条件と全同型比較」によるatlasという意味でUNIPOTENT-ORBITS-003を完了した。基底ASの証明自体をこの条件へ読み替えない。
既存CY_COMPLETEの全有限AS条件をそのまま保って適用し、中山半単純部分Iの全対象を有限atlasとして完成した。旧CY群の独立監査はpendingを保持。
残る全体の核心は他の半単純中山基底のAS軌跡・全被覆。三乗根の元A0も未完。

## v18：三乗根S21の元候補の全閉AS排除

FIRST_I_CYCLOTOMIC_ALL_CLOSED_EXCLUSION.texにより、元710源の次数19多項式恒等式で元A0必要性を全許容係数に拡張した。
元495多項式係数の別再生成・厳密再乗算、定数分母とU単元、全閉核/G6認識を検査した。
当該枝の元候補は全てNON-ASであり、先のA0未完・旧極未処理は解消した。全標識付き根と両符号を含む。
一般A0の他の二分母曲線、S21境界、他の半単純スペクトルのAS被覆は未完。全AS4完成ではない。

## v19：F15/F38二曲線の一般AS排除

FIRST_I_REFLECTED_CURVE_EXCLUSION.tex。元生成元反射と全正則性の整数証拠により、二曲線の各幾何学的一般点の元候補はNON-AS。
原Q/Pの16正規化、一般比率核、三例外全65係数、固定G6と元反射を新しく照合した。
各曲線で残るのは有限閉部分集合であり、その明示・排除は未完。反射前A0必要性や全半単純AS被覆は主張しない。

## v20：比率根∞の全閉AS排除

F15/F38とkappa*tau=1+2kappa-3kappa²または(1+kappa)*tau=8+4kappaのS21内の全交点はNON-AS。
三乗根既証とS21外を除く四既約数体の次数は21,44,20,50で、相異なる135係数対。
斉次pencil、正規化標識の両多項式倍、元A0と全65正所属を合成して全埋込みを証明。
他の有限閉残余と全体被覆は未完。次は比率根衝突の交点。

## v21：二比率根12/13衝突の全閉AS排除

F15/F38とtau=kappa-1、(1+kappa)tau=2kappa(kappa-1)の交点は、S21外/三乗根を除き次数17,42,1,21,57の五既約数体、全138係数対で尽くされNON-AS。四次元核の元Pf3/9本による全35係数正所属、有理点の元PA0全495係数を新しく証明。FIRST_I_COLLIDING_ROOTS_CLOSED_POINTS.tex。23衝突と他の閉残余は未完。

## v22：最後の比率根23衝突を全閉AS排除

二次ノルムの全因数分解から、S21内のF15/F38との交点は次数36/90の二既約数体、全126係数対で尽くされNON-AS。除去は0,+/-1係数だけ。全65係数の正所属、旧f3全四列核と分母正則性を検査。FIRST_I_COLLISION23_CLOSED_POINTS.tex。三種類の根衝突は全て処理済み。他の実分母/階数の有限閉残余は未完。

## v23：tau24極のF15全15係数対を解決

F15(kappa,24)の次数15数体で元PA0の全495係数正所属を新しく証明。整数定数分母のみの次数14以下重みを保存し、旧先頭係数の極を使わず元A0必要性と全15係数対のAS排除を得た。FIRST_I_TAU24_F15_CLOSED_POINTS.tex。F38側38係数対と他の閉残余は未完。

## v24：tau24のF38全38対、二曲線の全53対を解決

非モニックgの整数残差を保つfactored-prime Dixonで2048桁復元。全495行の整数多項式整除と別再生成の数体恒等式でF38側全38係数対をAS排除し、tau24全53係数対を解決した。FIRST_I_TAU24_F38_CLOSED_POINTS.tex。次は反射後L2分母の次数9/27数体（一次因子は既証有理点）。他の閉残余は未完。

## v25：反射後L2分母の全37閉係数対

元tau=2(kappa+1)と二曲線の交点を次数1/9/27で尽くし、全37係数対をAS排除。1は既証有理点、36は新しい元PA0恒等式。発見時B払いを戻して元binary全495成分を直接数体評価した。FIRST_I_L2_SCALAR_POLE_CLOSED_POINTS.tex。他のL8/Q2等の閉残余は未完。

## v26：L8/Q2二実分母の全107閉係数対

元(1+kappa)tau=8、(1+2kappa)tau=6+4kappa+2kappa²と二曲線の交点は、次数15/39/15/38の四数体、全107係数対で尽くされNON-AS。単元内容とB払いを全て戻し、元binaryを直接数体評価して495成分を検査した。FIRST_I_L8_Q2_SCALAR_POLES_CLOSED_POINTS.tex。次は二次scalar C1/C2の23/59/39/94数体、AS判定未完。

## v27：二次C1/F15の全23閉係数対

二次実分母C1/F15の全23係数対をAS排除。GMP整数残差で1024桁復元・元495行整除477.743s、独立RAW再生成22.554sと固定証明書22.324s PASS。四二次ノルムとa=0の元F退化fiberを完全再計算。残る59/39/94数体と他の閉残余、全AS4は未完。 FIRST_I_QUADRATIC_SCALAR_POLES.tex。C2入力上限停止は未完として保存し、証明に読み替えない。

四二次normの全215対も、元Fと二次式の数体上直接評価・両S21非零性により完全列挙。23対AS排除、残る192対のAS判定は未完。

## v28：二次極の三数体・全121閉係数対

二成分整数表示と非展開Fq行列によりC2/F15全39対とC1/F38全59対を追加AS排除。元RAW495成分の独立検算41.984s/139.028s PASS。これでC1両曲線全82対、F15二極全62対、和集合121対を解決。二次全215対中の残94対と他の閉残余、全AS4は未完。

## v29：全閉四次rank上界447とG7全215交点

三次rank117の局所核基底変換と228独立syzygyにより、全閉値の元Q4 rank<=447、元708源とPA0のaugmented rank<=480を証明。鋭い433/466には追加14本が必要。G7の全交点も61/154既約数体、計215対として厳密列挙。既存AS排除121対を保持し、C2/F38全94対の共通分母同時復元へ進む。 AS排除集合の121対は増やしていない。


## v30：特定残差の正則枠による全430係数対のAS排除

FIRST_I_REGULAR_QUARTIC_FRAME.tex。旧除算が使う429三角列と四つの正則な旧恒等式左辺で433列枠を作り、特定の一般残差だけの所属を全閉値へ延長した。六つの非零433minorと元Dの単元性により、C1/C2全215対、G7全215対を全埋込み・両中山符号でAS排除。相異なる430係数対、既証121対から新309対。全Q4上界433を前提としない。旧全495行一般残差/四恒等式は書かれた依存、独立監査状態を保持。新生成/固定検算は約23/22秒、旧65標数零と原座標/G6も再検査。

次はG18(18,12)との全交点と正則枠。G24、rank/pencilの別残余、全半単純AS被覆は未完。C2/F38の独立RAW数値証明書は別途検証中であり、未採用の数値候補をこの定理の証拠に使わない。


## v31：G18の全632係数対をAS排除

FIRST_I_G18_CLOSED_POINTS.tex。180/452既約数体、二つの19/27次整数多項式Sylvester余因子から一意のτを得て元の二式を全整数係数で直接検算した。元D74/837と正則433枠minor383/818、全15/117minor、使用単元とpost-A0/G6条件により全632対をAS排除。前の六数体と次数が異なり、和集合は相異なる1062係数対。生成/固定再検算は全交点約22/21秒、枠約27/26秒。NF Dixonの数体次数上限を上げていない。

次は三次leadingのG24(24,14)。旧433枠の正則性はそこで失われるので、新しい三次/source枠が必要。他のrank/pencil例外と全半単純AS被覆も未完。


## v32：G24の多項式三次正則化・全790係数対のAS排除

FIRST_I_G24_REGULAR_CUBIC_FRAME.tex。H K_j=g P_j-h_j Pを全3630係数/971132項で検算し、元三次rank117の延長から閉値でもK_jが元Qの三次イデアルに入ることを証明。旧429枠rank364を新433多項式枠へ取り替え、一般spanを保ったまま227/563数体の全790対をAS排除。新minor172/438、D511/437、全15/117minor・使用単元・実改変・旧65と原座標/G6を確認。前1062対との和集合は相異なる1852係数対。全Q4上界433は使わない。

次は追加Pf二本の一般正所属だけを解き、元Pf分母の両反射交点でPA0を延長する。別のrank/pencil境界と全半単純被覆も未完。原53検証は通しPASS、追加5件は個別PASS、現行58必要コマンドを保持する。


## v33：元Pf分母の両反射交点の五数体への厳密帰着

FIRST_I_PF_DOUBLE_REFLECTION_INTERSECTIONS.tex。三つの完全resultantと14/22/30次整数Sylvester余因子、元二式への全係数代入で全1366相異係数対を確定。二有理点は既証排除。残る1364対は五数体28/62/298/298/678で、二298次因子の逆多項式gcdが1。新しいAS排除は主張せず、1852対の既証排除は保持する。追加Pf二本の一般正所属を解いて全閉PA0延長へ進む。別のrank/pencil境界と全AS4は未完。

自己反射28/62/678数体はs=k+1/kで14/31/339次固定数体へ二次降下。tauの明示分数を全整数引き戻しと元表示の交差積で確認し、係数改変を拒否。交差298片側とその実反射により残余1364対を682反射軌道として覆う。両k根は保持し、新AS排除には数えない。


## v34：追加Pf二本の一般正所属と両反射旧分母零の全1364対AS排除

FIRST_I_EXTRA_PF_AND_DOUBLE_REFLECTION_EXCLUSION.tex。特定433三角列の線型射影と全124 QQ恒等式から追加Pf二本を旧33Pfのspanへ戻し、特定468列+PA0の上界466を得る。五数体28/62/298/678/298の466minor1000/605/82/842/409と元15/117、全pencil/G6により、旧Dが両反射で零でも全1364対をAS排除。対象十五数体の和集合は相異なる3216係数対。生成/固定の所属約26/27秒、閉値約41/42秒。初回35商列の独立全再生成はせず、元源hashを新しく照合して全124恒等式を再検算する。全Q4上界433は使わない。

次は4x4四次係数行列Cのdetを正確に因数分解し、その零因子と二曲線の全交点を現在の468列枠で調べる。別のrank/pencil境界と全AS4被覆は未完。


## v35：四次係数行列の新零因子と全1002対のAS排除

FIRST_I_C4_DETERMINANT_CLOSED_EXCLUSION.tex。detC=-2048*既知19因子冪*H27*(k^2-k*tau+2*k+1)^7、二次因子はS21単元。新(27,17)因子と反射二曲線の全289/713数体を24/32次Sylvester余因子と元式全係数で尽くす。旧枠rank432/旧+33Pf465だが新466minor824/953、元15/117と全pencil/G6により全1002対をAS排除。対象十七数体の和集合4218対。det約9/10秒、全交点約74/74秒、閉排除約40/39秒で生成/固定PASS。

次は単一A0後E6x8の全15小行列式商に残る(4,3)/(6,4)と、別の(4,1)座標退化。前者のF15側59/56、F38側154/141の消去因子は発見入力であり、AS排除や過去数体との同一性を主張しない。全AS4は未完。


## v36：追加比率根の標識行と全197対のAS排除

FIRST_I_H6_PENCIL_MARKER_EXCLUSION.tex。全15商と欠標識6minorを元pencilから再検算し、H6の56/141数体で追加共通根を一意に表示。Cramer余因子の正の行結合が全8成分でDelta*e_m1に一致し、追加核はm0=m1=0。元A0と既知三核、全正規化/G6を合わせ全197対をAS排除。対象十九数体4415対。標識行生成/固定約459/460秒、閉排除約18/17秒PASS。次はH4の5次元核でのPm1正所属とD4座標退化。全AS4は未完。

## 第37版：H4/F15の全59閉係数対

FIRST_I_H4_F15_FIVE_KERNEL_EXCLUSION.tex。多項式五列核の全30元成分と正規化を検算し、既存上限を保持した別の擬剰余入力でPm1の正所属を得た。元70整数行を独立再乗算し、元A0・全15商・旧二核と新五核・原座標/G6の閉橋渡しで59対をAS排除。前の同次数C1/F38因子とのgcd1も確認し、対象二十数体4474対。生成25.520秒・固定24.523秒PASS。次はH4/F38の154数体。低次数一様ansatz二範囲は関係を得られず停止、D4座標退化と全AS4も未完。

## 第38版：H4全213対の二段階標識排除

FIRST_I_H4_TWO_STEP_MARKER_EXCLUSION.tex。二つの正の元二次式結合が標識倍の一次式となる恒等式を全係数で証明。共通三次元核上で全七二次式が新標識倍の一次式となり、商の3minor539/604が非零。標識非零点は存在しない。元A0・全15商・旧二核・原座標/G6を結合して59/154全213対をAS排除し、対象二十一数体4628対。各同次数の旧因子とのgcd1、生成/固定7秒と27/26秒PASS。次はD4上で一般rank2となる別のpencil退化。34/73主因子の予備resultantは未採用、全閉列挙・核排除・全AS4は未完。

## 第39版：D4全107対の新pencilによるAS排除

FIRST_I_D4_RANK_TWO_PENCIL_EXCLUSION.tex。34/73数体の全交点で旧rank2pencilを元Qの五正関係から取り直し、全28minorと商Sylvester518/719により全比率を覆う。三核3/3/4を正の標識関係で処理し、第一根の唯一の残点は元Pf0が659/679で非零なので除外。Cdet467/528、元15/117・全原始化・原座標/G6を結合し全107対AS排除。対象二十三数体4735対。生成13.400/固定13.061秒PASS。次は元Q2rank15の全S21閉ゲートを13単元pivotの残二列minorイデアルから検証する。全AS4は未完。

## 第40版：両反射曲線のQ2全閉rank15

FIRST_I_Q2_REFLECTED_UNIFORM_RANK.tex。元13単元pivot・34残余行・選択16minorを新しく再計算。最初のminorの二成分(2,1)/(19,7)上で全resultant/gcdを取り、各反射Fとの共通投影をk0/1だけへ帰着。最高次係数の逆元は使わず全退化fiberも含む。全S21許容閉値のQ2rank15が確定。生成12.137秒/固定12.220秒、独立40det対照PASS。AS排除点数は二十三数体4735対で不変。次は既知AS排除済み19極を除いた開集合のQ3rank117。全AS4は未完。

## 第41版：全閉三次階数の95+rank(M)帰着

FIRST_I_Q3_CUBIC_RANK_REDUCTION.tex。元15二次forward恒等式と全50正S標準表示・厳密head条件から、両反射曲線の既知19極非零域で元三次rank=95+rank(M)を各閉値で証明。Mは22x50整数行列、各変数次数12以下。行階段化した三次像と次数三Buchberger criterionによる点ごとの証明で、rank一定を先に仮定しない。生成56.964/固定54.806秒PASS。M全閉rank22は未証明。

## 第42版：pencil例外支持の全閉確定

FIRST_I_PENCIL_EXCEPTION_SUPPORT.tex。全15元商恒等式・14二次resultant・12H8-cofactor消去を正確再計算し、残余一変数gcdはk^2(k+1)(k-1)^3のみ。従って全S21で正規化商の共通射影根はH4/H6上だけ。共通曲線gcdだけで終わらず、H8孤立点も全除去した。元商内容の非S21因子はD4だけ。両反射曲線のH4/H6/D4全517対は既証AS排除。生成2.923/固定2.983秒、独立56det対照PASS。対象AS排除数4735と全AS4 OPENは維持。次は反射曲線方程式を加えた小行列の正のunit-product rank22証明。

## 第43版：反射二曲線の全閉三次rank117（既知19極非零）

FIRST_I_Q3_REFLECTED_UNIFORM_RANK.tex。Mの二つの22minorを次数197/196・219/196と整数係数上界731/782bitから25/27素数・全格子で厳密復元。第一残余の三成分(0,2)/(0,4)/(2,2)と第二残余(14,16)、各反射Fのresultant/gcdは1/1/k^2。従ってS21T非零域の全閉rankM22・元三次117が確定した。生成36.260秒/固定36.311秒、六整数detと18独立Sylvester対照PASS。全S21平面のrankやAS4完了とは区別。次はT零集合と全座標・比率核正規化の既存全閉排除への接続。対象数4735不変。

## 第44版：三比率核の内在的な全閉次元（無限遠を含む）

FIRST_I_PROJECTIVE_UNIFORM_KERNEL_RANKS.tex。全15最大minorの斉次因子積f1*f2*f3^2と二次商、共通根の全S21除去から、三根で正確なminor位数1/1/2を得る。rank rなら位数>=6-rなので、全60多項式核恒等式による上界と合わせ全閉rank5/5/4。対象はS21,D4/H4/H6,三衝突を除いた全平面で、最高次係数・Tを逆にせず射影無限遠を含む。生成5.068秒/固定4.979秒PASS。旧核表示が各閉値で張るとはしない。新しい低次数m1冪の正所属は探索中であり、全反射AS排除には未処理12因子を通る延長が必要。AS数4735不変、全AS4 OPEN。

## 第45版：内在的三次上界・共通二極全348対AS排除

共通lineY/ZとpointXから全閉の核三次source+P+m1^3上界9/9/16を証明。第一/第二の旧weight極は二つの正所属表示の43resultant atlasにより第一は全除去、第二は(2,1)/(9,5)だけへ縮小。その全交点は12/30/88/218四数体348対で、局所Cramer核・三次minorと第二根の正標識線型二関係/元Pf0非零322/975で全AS排除した。C95第二三次は8であり9としない。生成21.938/固定21.760秒PASS。対象和集合は二十七数体5083対。次は三frame+第三根三weightの六因子。全AS4 OPEN。

## 第46版：残る六支持全2823対

残る三核枠・第三比率三極の六支持で十二既約係数体・全2823対を局所Cramer核の三次9/9/16判定によりAS排除。相異なる対象和集合は三十九数体7906対。次は19極・全正規化と既存全閉定理を接合し両反射曲線全域を閉じる。 生成91.209秒/固定91.739秒PASS。全87必要検証を維持。全AS4 OPEN。

## 第47版：二本の分母曲線全域をAS排除

19極・全実正規化・座標minor・pencil全支持と既存全閉境界を接合し、第一形式二重根の選択P可逆S21域でF15/F38および両反射曲線の全閉AS排除を証明。有限例外を残す一般点の結論を全域へ拡張した。全AS4は未完。 元173スカラー、全源/座標正規化、実8minor/4minorと全65行、C4行列式、反射前後の境界支持を新しく検査。全88必要検証を保持。次はS21平面のQ2階数15と元A0残余。

## 第48版：S21全平面のQ2rank15

13単元pivot後の全投影を五既約数体4/4/8/16/18へ帰着し、S21一次因子の標数零分母払除去と全次数Sylvester非零により、元Q2rank15をS21平面全域へ拡張。曲線仮定を除去した。全AS4未完。 全89必要検証を保持。次はQ3の28/56/58残余を別22minorで処理する。

## 第49版：S21T全平面のQ3rank117

元Q3rank117をS21T非零平面全域へ拡張。二整数minor共通零の全残余28/56/58数体で、一意tauと両元式全整数係数を確認し、実22minor非零939/576/670で階数低下を排除した。全AS4未完。 次は元37モニック式・全50正S表示・単元倍の実分母を調べ、三次階数に不要なT因子を除く。V=(tau-24)*Q2*G24*L8で足りるか検査し、第一22minorだけに現れるL2と第二残余の追加24数体を実22minorで処理する。元A0全域と全AS4は別にOPEN。

## 第50版：三次階数117の余分な局所化条件を除去

元37式・全50正S表示・単元倍の実分母を監査し、三次rank117の追加非零条件を19因子からV=(tau-24)Q2G24L8の四因子へ縮小。L2と第二minor残余の全24体も実22minor619で処理した。全AS4未完。
次は元候補のAS必要支持を全実分母から列挙し、実生成元反射との共通支持を求める。F15/F38と三乗根の全AS排除を先に使うと、33因子のうち反射に共通する曲線はtau24,L2,L2反射,D4,L21の五つだけという発見結果がある。各支持の由来と全closed含意を正確に検証し、残余を五曲線と明示有限集合へ縮小する。

## 第51版：AS係数支持を五曲線と明示有限集合へ縮小

元候補で実際に使う全スカラーを33原始因子へ集約し、実生成元反射との共通支持を厳密照合した。選択S21/P可逆chartのAS係数対はtau24,L2,L2反射,D4,L21の五曲線、または28因子積Pと反射積の明示有限交点Eに限られる。Eの上界は84208係数対。全AS4未完。
次は五曲線の幾何学的一般点を元必要式で排除する。L2は正則433枠で元A0を延長し、L2反射/L21は局所Cramer三核と共通点/直線のcubic9/9/16で処理する。D4は既存の全Q[k]新pencil・正標識恒等式と非零証拠を関数体へ延長できるか監査する。tau24の元A0は依然独立課題。必要な有限例外因子を記録し、五曲線を未処理のまま完了扱いしない。

## 第52版：四支持曲線の一般AS排除と最後の係数直線

L2/L2反射/L21の元A0を正則433枠で延長し、局所Cramer三核のcubic9/9/16で一般AS候補を排除。D4は全Q[k]新pencil・正標識・元Pf0を関数体へ延長して一般排除した。選択chartのAS係数支持はtau24と明示有限例外Fへ縮小。F全体の84208上界は主張しない。全AS4未完。
次の核心はtau24直線の関数体QQ(k)上で元PA0の正所属を証明すること。新しい15Qだけのdegree3(30秒)→degree4(60秒)正truncationはCAS入力の有理係数をnumberで強制し、全入力roundtripを加えて同じ上限で計算中。旧全源stdと同じ疎fill法は再起動しない。停止時は次数別の線型商（15Qの二次基底、95三角三次列後の小さい残余）へ切り替える。四曲線上の有限例外F、他chart、AS十分性・全同型も未完。

## 第53版：tau24一般AS排除と全係数支持の有限化

tau24の元PA0所属を、元15Qからの15/23/4正基底・全35Pfと標的の495係数空間trace・全62整数残余行で厳密に証明。全post-A0比率と固定G6へ接続し一般AS排除を得た。選択S21/P可逆chartの可能なAS係数対は明示有限集合へ縮小。有限例外の排除や全AS4は未完。
次はtau24の全閉有限例外。新42基底の全次数3/4 S対228本を固定indexed除算・300秒/complexity16384で厳密検査し、tau24全閉Q4rank上界433と元708+PA0のrank上界466を証明する。その後、正所属の実分母・span rank因子を一変数で因数分解し、S21外/三乗根/F15/F38を除いた各既約係数体で元708の466minorとpost-A0核を検査する。一般点排除を全閉へ勝手に昇格せず、他四曲線の有限例外・他chart・AS十分性と全同型も保持する。

## 第54版：tau24全閉四次階数上界と元必要式の閉延長

tau24新42正基底の全228臨界S対を厳密に零へ戻し、関数体Q4rank433を証明。全多項式minorの消滅から、tau24全閉値で元Q4rank<=433、元708源+PA0のrank<=466を得た。元466minorが非零の閉係数体ではPA0所属が分母の極にも延長する。全AS4未完。
次はtau24の全閉残余。実基底逆変換のC*A=D*Iを全整数係数で検査するcode/verify_first_I_tau24_inverse_denominator_controls.py は生成59.075秒PASS、固定照合中。実制御因子とpost核の全極を一変数因数分解した発見結果は、S21外/三乗根/両向きPf曲線を除いて30既約体386対。全30体で元708の466minorが非零、通常三核で処理できないのは衝突1/2/4次、H4の4次、D4の4次、H6の6次、C95の9次の七体計30対。逆変換支持と閉A0を採用し、残る七体を元Q/Pfと射影pencilで全閉排除する。

## 第55版：tau24全閉必要式と六小係数体への帰着

tau24正基底の実逆変換770成分を厳密検査し、全実分母とpost-A0支持を35既約体447対へ集約。全35体の元466minorと増大上界でAS候補のA0必要性を全閉へ延長した。内在的三次核と元Pfにより29体426対をAS排除し、残余は六小体21対へ縮小。全AS4未完。
次は六小体21対の全閉排除。新しい射影pencilと正のaffine恒等式でH4/D4/H6/衝突23の四体は発見済み。衝突12/13の二核はQとP可逆だけで証明書が得られず、元Pfを加えた別の必要系を調べる。新helperはpin済みで変更せず、全単項式の独立再乗算とpencil全比率被覆を採用条件とする。残る有限支持、他chart、AS十分性・全同型も保持する。

## 第56版：tau24の全閉AS排除

六小体21対の射影pencil全比率を厳密に被覆し、15核の正のaffine単位恒等式と七つの標識零核で残余を排除した。衝突12/13では元15境界Pfを実際に引き戻した。選択S21/P可逆chartのtau24全閉係数でAS候補は存在しない。全AS4未完。
次は他四曲線の有限例外を全閉化する。L2/L2反射/L21/D4の各有理グラフで、既存の正37式と実lower四次4行から一変数の正基底を作り、次数4までのindexed S対を300秒/complexity16384内で検査する。一般四次rank433を全閉上界へ延長できれば、例外体の元466minorとpost核へ進む。旧二変数222対や失敗した所属計算を延長しない。反射有限交点、他chart、AS十分性・全同型も保持する。

## 第57版：三有理支持曲線の全閉四次階数上界

L2/L2反射/L21の正37式と四実下位結合から新41族を作り、各全222S対・元15/117minorと全264整数変換で元Q4rank433を証明。全閉上界433、元708+PA0上界466、固定Pf残差を加えた上界433を得た。D4の鋭い上界は300秒停止のまま未証明。全AS4未完。
次はL2と実生成元反射曲線の全閉AS排除。実新基底/正変換/post支持の全因子は27体198対で、全元466minorが非零。三次通常核だけでは覆えないH6三次体を再検証が検出し、追加比率を含む正の数体pencil証明を別入力へ保存した。完全な五小体16対と次数六の第二核を独立再検証し、閉A0と全比率を接続する。D4の停止済S計算を延長せず、L21/D4有限残余、反射有限交点、他chartと全AS4を保持する。

## 第58版：L2と実生成元反射曲線の全閉AS排除

L2の新正基底と元post全支持を27既約体198対へ集約し、全元466minorで閉A0を延長。通常21体176対、第二核rank8の六次体、H6追加比率を含む五小体16対を全係数正恒等式/元Pfで排除した。実生成元反射によりL2反射も全閉AS排除。全AS4未完。
次はL21の第二比率核。旧Q10正規化が曲線全体で零なので使わず、元15Qの三次一次倍から9独立行列を選び、実Pの正所属を一変数の有界Cramerで構成する。全10三次係数を整数で再乗算し、新分母/枠/正規化と全post因子を閉係数体へ列挙する。L21の元466minor、特殊pencilと元Pfへ接続する。D4鋭い四次上界は四方式で300秒停止のまま、延長しない。D4有限例外、反射有限交点、他chartと全AS4も保持する。

## 第59版：L21の第二核置換と全閉AS排除

L21で恒等的に零の旧Q10を使わず、元Q三次の9x9系からPの正所属を全10整数行で証明。全制御34体392対を、元466minor、通常26体347対、元Pf必要点の十次体、六退化体25対と別十次体の正恒等式で全閉AS排除した。選択chart五曲線の全閉残余はD4のみ。全AS4未完。
次はD4の全閉接続。旧直接S計算を延長せず、同一basis hashの既証50三次標準表示を明示依存として再利用する。新手順は最初の37式だけを一変数分母因子poolで除算し、残る66列を四RREF行の整数多項式包へ戻す。三次の再監査と914次分母の反復gcdを除いた四次判定を、同じS300秒/全600秒内で検証中。成功時のみD4上界433/466を採用し、旧A0/postと新D4正標識の全因子を閉体へ接続する。反射有限交点、他chart、AS十分性・全同型も保持する。

## 第60版：D4全閉四次階数上界と閉必要式延長

D4の新41正族に対し、既証三次50対を同一basis hashで再利用し、四次129対を符号付き因子coreで新しく厳密検証、43対を連鎖判定で処理した。元15/117minorと全264整数変換からQ4rank433を証明し、全閉上界433/増大466を得た。元466minorで閉A0を延長できる。全AS4未完。
次はD4の全閉接続。旧A0全支持と新pencil/標識/Pf0の全実因子は45体935対に集約され、全元466minorが非零。新標識の実制御が零となる28体401対では、実数体の局所pencil核に元Qを制限し、二次部分を消す正のaffine一次関係を反復して必要点または矛盾を得る。新制御が単元の17体534対は既証全Q[k]のD4正旗を適用する。残余を無断でAS排除せず、実Pと全元Pfで判定し、必要なら元代数の成長へ進む。反射有限交点、他chartと全AS4も保持する。

## 第61版：D4全閉AS排除と明示有限交点Eへの帰着

D4の全旧A0/新正旗制御を45体935対へ集約し、全元466minorで閉A0を延長。通常17体534対と、28例外体401対の全110射影核を正affine旗・元Q/Pf・最後の二次衝突単位恒等式で全閉AS排除した。五支持曲線が全て閉じ、選択chartのAS係数支持は明示Eだけ、係数対上界84208となった。全AS4未完。
次は明示有限交点E。全Eの閉A0に再利用できる補題として、二変数平面の元Q4rank上界433を調べる。停止済の全RF除算を延長せず、最初の37式を既証の符号付き因子表示VFで除算し、四次RREFの四行だけで残余66列の包を判定する。既証三次50対を同一basisで再利用し、元四つの正四次関係は495係数で再乗算する。S300秒/全600秒と因子次数・core上限を明示する。難航時はEの具体的一セルB1と反射B1の厳密消去・原式cofactor・局所三次核へ移り、同じ計算を名前だけ変えて再開しない。他chart、AS十分性と全同型も保持する。

## 第62版：有限残余の第一核枠自己反射セルを全閉AS排除

明示有限残余EのB1と実反射B1のセルを全resultantと74次既約係数体へ厳密帰着。退化する旧核枠を使わず、元A0実ゲート・局所Cramer・三次9/9/16実minorで全74係数対をAS排除した。二変数Q4上界の新試行はS300秒停止の未証明WIPとして保存。全AS4未完。
次はEの核枠三因子B1,B2,B3と実反射の交点セル。B1/反射B2を元二式の全resultant・整数cofactor・一意tauから処理し、元A0実ゲートと局所三次核へ接続する。全closedを確認できない体は残余として明示し、一般点や有限体零をAS排除へ昇格しない。停止済二変数S法は延長しない。残るEセル、他chart、AS十分性と全同型を保持する。

## 第63版：旧核枠三因子の九セル全696係数対をAS排除

B1,B2,B3と実反射の九セルを、六つの全resultant・整数cofactor・元二式全係数へ帰着し、元A0と内在的三次9/9/16で全閉AS排除。反射三体を加えた九つの最小k多項式が互いに素で、相異なる696係数対と確定した。他のEセルと全AS4は未完。
次はEの旧四次weight由来の自己反射セル。元全resultantに現れる主要数体を、元A0実ゲート・一意tau・局所三次核へ接続する。小因子も捨てず、二次数体では元二式の正確なtau-gcdを求め、空fiberと実在fiberを区別する。最初の実在小fiberはk二乗+1=0,tau=-2であり、元Q/Pfと正旗で判定する。停止済二変数S法は延長せず、他Eセル、他chart、AS十分性と全同型を保持する。

## 第64版：十weight自己反射セル1470対の排除と残余上界82042

旧四次実weight由来の十自己反射セルを全閉AS排除。通常九体1420対、第二核rank8の二体48対を元Pf必要点で処理し、k二乗+1/tau=-2の衝突二対を正affine旗と元Phi差の明示単位恒等式で解決した。三つの追加小resultant因子は元tau-gcd1で空fiber。既存696対と合わせ相異なる2166対をEから除き、未排除係数対上界82042を得た。全AS4未完。
次は三旧核枠B1/B2/B3と十weight因子の交差セルを実生成元反射込みで閉じる。B1行の十セルは元resultant・cofactor・内在的三次の発見が済み、独立固定再検証と本文が採用条件。B2/B3行も同じ元必要式へ進み、第二核rank8では正の必要点と元Pfを使う。全閉を確認できない小fiber・主要体は明示残余とし、有限体零から除外しない。残るE、他chart、AS十分性と全同型も保持する。

## 第65版：核枠weight六十交差セル6248対の排除と残余上界75794

三核枠と十weightの三十元セルを全resultant・元二式cofactor・局所三次9/9/16で全閉AS排除。実反射三十セルを加え、全81最小k多項式の非交差から新6248対、計8414対をEから除いた。残る可能なAS係数対数は高々75794。他Eセル・全AS4は未完。
次はweight因子どうしの残る四十五元セルと実反射。全45主要体6122対の発見は189.841秒で完了し、追加二次因子は元tau-gcd1の空fiber。独立固定再検証と非交差・本文統合だけを採用条件とする。その後は十三post因子と十五元A0/pencilゲート因子の交差を、post側の元A0実分母と局所三次/元Pfで処理する。未証明二変数上界を仮定せず、全E・他chart・AS十分性と全同型を保持する。

## 第66版：十三post因子全169セルの排除とcritical支持上界54624

残るweight四十五元セルを全閉AS排除し、実反射と既証結果を合わせ十三post因子間の169セル全20658対を閉じた。五体は第二核必要点の元Pf0で処理、追加二次因子は元tau-gcd1で空fiber。残余積をcritical C(105,66)とpost W(172,86)へ分割し、AS支持をCC/C反射W/W反射Cの三交点へ帰着。係数対上界54624を得た。全AS4未完。
次は十三post対十五criticalの195元混合セルと実反射。現行discoveryは行14/15/16/18/19/23の主要体で必要式を確認済みで、第三核枠行の追加二次数体は別の正affine旗で解決した。全13行を元resultant・一意tau・A0単元・内在的三次/元Pfへ進め、未確認小fiberは明示残余にする。最大tau次数16+17の一セルは既存native32行上限を広げず、31行32列の一次subresultantと31次整数minorの別表示で調べる。critical/critical、他chart、AS十分性と全同型も保持する。

## 第67版：全混合390セルの排除とcritical共通零の上界13860

十三post行と十五critical列の全195元セルと実反射195セルを全閉AS排除。195主要体と二つの実在二次fiberを、元A0実単元・局所三次/元Pf・小NF正旗で処理した。663次体は31行32列一次subresultantで既存native上限内に復元。AS支持は明示C=反射C=0かつW反射W非零へ縮小し、係数対上界13860を得た。全AS4未完。
次は十五critical因子の225セル。まずQ2と反射L8の二次係数体で、元PA0の正所属を全710必要源から復元する。degree4 stdは30秒停止で未証明として保存し、別の整数Dixon法はCRT入力の誤転置を保存・修正後、64桁/932係数/全495行を1.040秒で検証、独立正乗算込み6.732秒PASSした。採用条件は元RAW全710源の再生成・全495行再乗算・P/A0正規化単元・post全核/G6への接続と本文。未証明Q4上界を使わず、C4の新しい正四次枠等も実必要命題として調べる。他chart、AS十分性と全同型も保持する。

## 第68版：critical二次体の元710源PA0正所属と全四対AS排除

Q2と反射L8の全二次係数体で、追加二Pfを含む元710源の正所属を新整数Dixonで復元。発見1.040秒/64桁/932係数の全495行、独立RAW全710再生成12.599秒/固定14.976秒で元495行を検査し、Praw=64PとA0分母単元からQ2極のA0必要性を回復した。post全65関係・三核・G6へ接続し、実反射込みの四対を排除。残余上界13856、全AS4未完。
次は残るcritical/criticalセル、特にC4四次係数行列式の極を、標的固有の正の四次枠で処理する。元37式と四つのmonic四次RREFはC4で正則かを実分母から確認し、旧四正結合のrank3を補う最小の実S対を有限点で選ぶ。選んだ少数対の正所属とRREF包だけを新しく厳密再乗算し、未証明の全平面Q4上界を使わずPA0残差の正則延長へ進む。停止済全172対S法やQ2曲線23x94 rref120秒を延長せず、後者は別の有界modular-grid法なら再開可能なWIPとして保持。他critical、他chart、AS十分性と全同型も未完。

## 第69版：C4自己セルの反転309次帰着と新正四次枠による全618対排除

C4と実反射C4の全交点を618次既約体へ集約し、z=kappa+kappa逆数で309次体へ厳密半減。新S(17,5)の全495係数恒等式を52.954秒/固定55.120秒で証明し、旧rank3に一行加えた新正四次枠で特定Pf残差を延長した。旧C4単元や未証明の全平面Q4上界を用いず、元二式全整数係数・三核9/9/16・G6により全618対をAS排除。残余上界13238、全AS4未完。
次はC4と他の十四critical因子の反射との全交点、および実反射セルを、新S(17,5)正四次枠で処理する。まず全resultantで元tau-fiberと主要既約体を確定し、旧C4detの逆を使わず新433枠の実単元・元D・三核を検査する。C4自己セル618は完了。停止済全172対S法・Q2曲線rref120秒・C4行列前処理次数42/4096bitを延長しない。他critical、他chart、AS十分性と全同型は未完。

## 第70版：C4全十四交点・反射を閉じ十四因子支持と上界7640へ縮小

C4と他の十四critical因子の全交点を各一既約体40/516/34/55/86/149/416/50/44/42/57/90/135/139次へ帰着し、新正四次枠・元二式cofactor・局所三核により全閉AS排除した。実反射と618自己セルを加えた29最小多項式が互いに素で計4324対。C4を両critical支持から除去し、残る十四因子積の二変数次数78/49と反射coprimeから上界7644、既排除四対を引き7640を得た。全AS4未完。
次は残十四因子のうち元37式が正則なcritical交点を、四つの旧正結合の左辺を直接作る正則433枠で処理する。全11自己セル有限probeでC2六次/G7十四次/G18二百四十四次は左枠rank4と三核lower9/9/16を観測。元pencilの射影全根被覆を正の三次上界と別に検査し、H4衝突・H6追加根・root1原Pの特別核を通常三根と混同しない。Q2/G24/L8のA0、残critical、他chart、AS十分性と全同型も未完。停止済巨大det/cofactor core16384・全172S・Q2曲線rrefは上限を延長しない。

## 第71版：正結合左辺の正則枠によるC2/G7/G18自己セル全264対排除

C2/G7/G18と各実反射の自己セルを全resultantと6/14/244次既約体へ帰着。極を持つmonic四次三本/四本を評価せず、初めの37式と旧四正結合の左辺を直接使い、実433枠minorで特定Pf残差を延長した。元二次forward15恒等式・元15/117minor・pencil全根gate・局所三次9/9/16・全65正関係/G6により全264対をAS排除。残余上界7376、全AS4未完。
次はordinary critical索引3..10の八行と全十四因子の112セルを、正結合左辺の正則433枠で全閉処理する。元resultantは全112セル完成、小g<=2の元tau-gcd/S21分類も保存。まず行3の十四セル（kappa=-3,tau=-12/5の実有理fiberを含む）で元二式・frame・全pencil gateと三核を検査する。大半のordinary側は元37式が正則なので、逆向きセルは実反射で被覆する。小体で正規化gateが零なら既存NF正affine旗/元Pfへ進み、kappa^2+1,tau=-2衝突は既証全閉へ接続する。Q2/G24/L8、H4衝突/H6追加根/root1原P、他chart、AS十分性・全同型も未完。

## 第72版：正則六行とG24多項式枠で147セルを閉じ七因子支持516へ縮小

元37式・旧正結合左辺の433枠で索引3..8の六行と実反射を全閉AS排除し、132順序セルを閉じた。行7/8の無限遠根は元minor商二斉次二次式の実resultantで全射影被覆を検証。G24は全3630多項式三次恒等式を新しく再乗算し、392自己体と七交点・反射を新433枠で全閉排除した。計147セルを除き、残七因子積の二変数次数20/13と反射coprimeから上界520、既排除四対を引き516となる。索引9/10は実衝突曲線として残し、全AS4未完。
次は残七因子のうちH9/H10の真の比率根衝突を、元tauグラフ・正結合左辺A0・全NF射影核・正affine旗/原Pfの単位恒等式で全閉排除する。H9×反射Q2の三次体はA0と全核を厳密計算し、一つのaffine-stall核を元Q/P/Pfのnative30秒/degree8正単位（6.795秒、入力往復と全係数積）で解決したが、独立再生成・固定replay・本文統合前の発見入力である。残る衝突セルは各600秒で個別に探索中。H9/H10を単にordinary八行へ含めた旧案は採用せず、六正則行へ訂正した。元Q2/L8、root1原P/H4/H6、他chart、AS十分性と全同型も未完。

## 第73版：選択S21/P可逆二重根rank2チャートの全閉AS排除

残七因子の元28resultantとtau-gcdを全係数再検証し、全fiberを次数24以下の体へ被覆した。最終五行24体表示・84実射影核を、正結合左辺A0・正affine旗・十個の元Q/P/Pf正単位式で全閉排除。三空自己セル、既証kappa二乗+1/tau=-2、元710源のQ2/L8四点を接続して全49順序セルが閉じた。これで選択S21/P可逆scalar第一形式二重根rank2巡回核chartに、全閉係数・両中山符号でAS候補は存在しない。P=0と他chart・全AS4は未完。
次は選択主Pfaffian P=0側のrank6候補を元12x12交代行列Phiから扱う。まずU=Phi[0..5]のrank4層でq=Pf(Phi[0..3])可逆を選び、D=q*A逆行列、残8x8行列Z_ij=q*Phi_ij+b_i^T D b_jを元の全成分から構成する。P=0はZ_45=0、全元8-Pfイデアルはq可逆上で全70本Pf4(Z)と一致し、rankPhi=6はrankZ=2と同値であることを普遍恒等式と原literal代入で証明する。既存のP可逆用Q15や三一次式をP=0へ移さない。rankU=2/0、他のq chart被覆、S21補集合との接合、xy=0/t二乗=4/三重根、全AS十分性・同型・他形式は未完。全AS4研究は継続する。

## 第74版：主Pfaffian零境界の内在的交換子層への帰着と既知T認識

元フレームの一様左逆と階数六交代形式から、主Pfaffian非零と実交換子次元零の同値を全係数で証明した。従ってP零のAS対象は既存の一・二・三交換子完全分類に入り、新たな未分類同型類を生まない。元v二テンソルは係数に依存せず、具体的生成元写像で既知固定AS代数Tと同型。全Autを移し、非自明単冪がないことも示した。選択S21二重根範囲でP可逆は零交換子AS被覆の追加仮定ではなくなった。全AS4は未完。
次はS21補集合の全二十一原子を、既存の全閉係数定理の仮定へ正確に接続する。特に二重根パラメータの反射、水平値零・二・四、三重根、固定係数二・三・五・八と負二・負五、追加二曲線と反射を元の係数式で照合する。一つでも未被覆なら明示し、全二重根零交換子AS排除への含意をその回に証明する。既存P零用でない十五必要式をP零へ課さない。他の射影形式、第一形式の単根係数境界、全AS十分性・同型、非スカラー半単純基底と全AS4は未完。

## 第75版：第一形式三次判別式面全体の零交換子AS排除

元巡回核を全係数で54定数ピボットから再構成し、元792成分と自由12minorの一致を証明した。S21全21原子の零集合を、水平三値、三重根、固定十二係数、追加曲線と実反射の既存全閉定理へ仮定を照合して接合。第一形式の零交換子AS対象では三次判別式が必ず非零となる。t零/t二乗二・四、xy零、三重根を含む全判別式面を排除した。正交換子の既知AS対象を排除せず、全AS4は未完。
次は単根係数の未被覆境界x=y=一、自由なtに着手する。三次は(h-一)(h二乗+一)、判別式は負十六であり、二重根排除の範囲外。元十二座標の全十五Q・四百九十五Pf・三標的PLを、t非零上の正確なtau=t二乗へ降下し、三構成一次式を仮定せず必要性を証明する。新graded法は一native呼出し40行/300列/120秒/2GiB、全体600秒、実全係数掛け戻しを保持する。停止時は上限を上げず正確なWIPを残し別の小構造へ移る。全閉例外、候補のAS十分性、全同型とAut、他の射影形式・非スカラー半単純基底は未完。全AS4研究を継続する。

## 第76版：単根特殊値の二一次必要条件と次数四非所属

第一形式x=y=一・t二乗=二の単根特殊値で、元十五Qと全495Pfから構成一次式L零/L二が必要であることを証明した。各1094個の有理重みを元1365係数へ直接掛け戻した。一方1121成分の左汎関数が全1665元源を零にしPL一を一に移すため、PL一はこの次数四源空間に属さない。三本目の必要性・高次飽和・AS十分性は主張しない。候補を二条件の十次元空間へ縮小し、全AS4は未完。
次は証明済みL零=L二=零の全核を十座標で表示し、その上で元Q/PfとPL一を新しく扱う。二条件を先に元で証明したため、この制限はAS候補を失わない。まず定数係数の次数四源を715行へ縮小し、元PL一の正所属が得られるかを有限120秒/2GiB、元828以下の消去と逆伝播で検査する。失敗時はt二乗二のAS必要三次Hilbert次元二十を用い、関係空間の実四十四minorを調べる。v十一一/零のdegree八打切りGBは標準基底未完の発見に留まり、表示次元三/二を分類結果としない。一般tの巨大残余消去は停止WIPを保持して同じ上限で再開しない。他の単根係数、AS十分性・全同型、他形式と非スカラー基底を含む全AS4は未完。

## 第77版：単根特殊値の追加一次条件と全射影境界の正規化

x=y=一・t二乗=二の元候補で、正のPD恒等式から追加一次条件Dを証明し、九射影チャートの正単位恒等式から元v十一非零も証明した。L一を仮定せず候補をD消去後八affine変数へ全閉帰着。元715行1320列と選択864列のQQ階数636一致により、十五Qと全495Pfのイデアルを十五Qと元39Pfへ正確に縮小した。残る一affineチャートのAS十分性と全AS4は未完。
次は追加Dの九変数核の次数七までの可換係数商を独立に再生する。元イデアルが次数四以下生成であるため、五次以後は二つ前の次数と変数交換からの小さい商表示が正確であることを証明する。発見では商次元三十/四十五/三十一/三十三/三十五/三十七と、P二乗を掛けると零になる新一次式を得た。原Q/Pf・全射影列と商の完全性を検査してからこの新条件を課し、候補空間をさらに縮小する。低次商一致をAS性の十分性にしない。先のCAS30秒/次数八停止と係数上限は保持し、同じ停止計算を再開しない。他の単根係数、AS十分性・全同型、他形式と非スカラー半単純基底を含む全AS4は未完。

## 第78版：単根特殊値の完全斉次商と主Pfaffian二乗の追加一次条件

x=y=一・t二乗=二の九変数係数核で、元十五Qと全495Pfの次数二から七までの商を完全表示し、P二乗Eの七次所属を証明した。P可逆候補には新しいEが必要で、元v十一非零と合わせて全候補を七affine変数へ縮小した。小さい可換係数商の次元は非可換代数のHilbert級数ではなく、AS十分性と全AS4は未完。
次はE制限後の七affine候補を分類する。小さい八変数斉次商と分母を払った恒等式により、項数上限で停止した巨大所属係数を使わずに小さいaffine基底候補の正所属を証明する。全S対の残差を小さい有理行空間で追加し、完全基底と全候補のAS十分性へ進む。他の単根係数・他形式・非スカラー半単純基底と全AS4は未完。

## 第79版：単根特殊値の全主Pfaffian可逆候補の八点分類

x=y=一・t二乗=二の元P可逆候補を、正規化後の相異なる八点へ正確に帰着した。全原Q/Pfの係数環は主Pf逆数の六十四倍を生成元とする八次代数で、既約二次と六次の積に分解する。元L一を課さず、分母払の正所属・全666S対・全原式と座標写像で全閉被覆を証明。八点のAS十分性と全AS4は未完。
次は得られた二次/六次数体の八点について元非可換代数のAS十分性を判定する。実生成元のt冪変更で平方根を消し、各数体でiの両表示を区別した全四記録では三次次元二十を確認したが、これはAS十分性ではない。二つの共通射影点に適合した生成元からPBW全重なり、または別の完全Koszul証明を試みる。他の単根係数、全同型と全AS4は未完。

## 第80版：単根特殊値の二点AS排除と元第三一次条件

x=y=一・t二乗=二の八候補のうち、二次因子の二点を元非可換代数の四次次元三十七によりAS排除した。六次因子六点の三次/四次次元は二十/三十五であるがAS十分性は未完。元L一は六点で零なので、全AS候補のL一必要性も回復した。整域やPBWを仮定せず、全AS4は未完。
次は六次因子六点のAS十分性または新たなHilbert障害を判定する。全二次イデアルの完全な五次border商を上限内で計算中で、一つ目の体では五次五十六。固定基底二十四順序のPBW不成立をNONASと読み替えない。六点の全同型と自己同型、他の単根係数、他形式と全AS4は未完。

## 第81版：単根特殊値の算術Koszul証明と三同型類の完全分類

x=y=一・t二乗=二の元P可逆部分を完全分類した。六次因子六点は全てKoszul AS四次元で、各中山符号につき三次式の三根で表す三同型類、全AutはGm、非自明単冪持上げなし。標数三の双対の十一左イデアルKoszul filtrationとDVR上の有限自由双対・bar複体から標数零へ証明した。二次二点のNONASは保持。他の係数と全AS4は未完。
次はx=y=一・t二乗=三の元十五Qと全495Pfから、三構成一次式の必要性と全候補を証明する。この別の閉入力で八二八定数prefixと小さいQQ残差・逆SLPを使い、一変数tau全域の階数と有限例外制御へ接続する。二での旧次数四非所属と停止済みgeneric加群計算は保存し、同じ停止計算を再開しない。新しい算術Koszul filtrationの方法は、全次数の十分性が必要な候補にのみ使う。他の単根係数と全AS4は未完。

## 第82版：単根特殊値の非被約係数環と五AS同型類の完全分類

x=y=一・t二乗=三の元P可逆部分を完全分類した。正規化係数環は長さ十二で二次因子の平方と八次因子に分かれ、相異なる十点は全てKoszul AS四次元。各中山符号に五同型類、全AutはGm、非自明単冪持上げなし。元三一次式は全1365係数と完全商で証明。素数三十七/十三の各十一左イデアルfiltrationとDVR/bar持上げがAS十分性を与える。全AS4は未完。
次はx=y=一の全tau直線で、三構成一次式の必要性を具体的な有限例外の外へ拡張する。既存一般点正所属から選択1132元源と二PL標的の全階数上界1132を閉係数へ延長し、旧304minorが新tau三で階数304である事実から、非零の1132行列式Deltaを明示添字で定義する。Delta非零全閉値で三一次式を導き、次数上界とtau二で十二以上の消滅位数を証明する。巨大所属の再計算や停止したgeneric RF法へ戻らない。全tauでのAS十分性と全AS4は未完。

## 第83版：単根直線の三一次必要条件と明示有限例外

x=y=一の全tau直線で、元1132行列式Delta非零の全閉値に三構成一次必要条件を延長した。Deltaは次数高々1804、tau三で非零、tau二を十二重以上に含む。tau二の既証AS分類を合わせ、未処理のAS一次必要条件の係数例外数は高々1792。全tauのAS十分性や全AS4は未完。
次は同じ単根tau直線で、明示Deltaの例外をさらに縮小する。停止した837列RF求解は再開せず、既存の完走828多項式prefixと選択304minorから行列式の因子を制御する新しい有限計算を試す。元行列式との単元因子・消滅位数を厳密に追い、残る係数体では元Pf/AS必要性を分けて判定する。全tauのAS十分性・全同型と全AS4は未完。

## 第84版：単根直線の重み付き次数と残余百九十七値

x=y=一の元1132行列式の次数を617以下へ改善し、tau零を374重・二を十二重・四を三十四重以上に含むことを厳密に証明した。元全121542辺の二つの整数割当証拠と三つの完全有理数階数を用い、三一次AS必要性の未処理係数値を高々197へ縮小した。全tauのAS十分性と全AS4は未完。
次はこの単根直線の明示行列式の残余を因子レベルで制御する。完走済み828多項式prefixの選択1132列だけを再生し、全ピボット・全内容除算の行列式倍率を新たに厳密記録する。これにより304残余行列式と元Deltaの差を追い、有限体の因子観察を標数零の主張へ混同せず、別minorとの共通支持や残る係数体を処理する。停止した全837列RF所属は再開しない。全tauのAS十分性・全同型と全AS4は未完。

## 第85版：有限列jetと百十二次例外多項式

同じ元Deltaの次数572、tau二と四の正確な位数16と52、tau零の位数下界392を有限列jetで証明した。明示H=Deltaをこれら三因子で割った整数多項式は次数112で、三一次AS必要性の未処理係数値を高々112へ縮小した。零で停止した六段prefixは追加shiftなしに正証拠だけを独立再生した。全AS4は未完。
次は同じ1132源列で行minorを変えた第二Deltaを使い、元二行列式の共通支持を縮小する。新しい304残余二minorの有限体gcdは観察に留め、第一Deltaの正確な次数572と元prefix行列式倍率tau逆121乗からleading係数の単元性を証明する。第二minorの零/二/四の正の下界と合わせた整数Gauss/gcd次数補題で未処理集合を縮める。旧837 RF所属や零の停止六段法を再開しない。全tauのAS十分性・同型と全AS4は未完。

## 第86版：二つの元minorの共通支持と残余五十五値

同じ元1132源列で二つの行minorを使い、次数保存付き整数gcd補題で標数零の共通因子次数を505以下と証明した。全prefixの行列式倍率をtau逆121乗と厳密記録し、共通の零392重・二で十三重・四で四十五重を正核で確認。三一次AS必要性の未処理係数値は高々55へ縮小した。有限体の因子を標数零へ移す推測はなく、全AS4は未完。
次は二つの元minorの明示共通多項式を展開・因子制御し、残る係数体で元三一次必要性を処理する。既証の零/二/四因子を先に除き、新しい整数det評価と低次数補間を有限予算で試す。停止した837 RF所属、第一零の六段完全位数法、第二四の三段目標法は再開せず、正prefixだけ保存して使う。元rank六/P可逆性とAS軌跡の含意を区別し、全閉AS十分性・全同型と全AS4を継続する。

## 第87版：整数補間による明示五十三次数体への帰着

元304整数行列式113点の厳密評価と既証次数112から残余多項式を完全復元し、次数1/1/1/2/53/54の実整数因数分解を証明した。全非線型因子の既約性はFrobenius判定と不両立な有限体次数型で独立検証。第二minorとの全還元除算から、三一次AS必要性の未処理係数を明示既約五十三次式の全53根だけへ帰着した。全AS4は未完。
次はK=有理数[tau]/h53上で元PL一/二の正所属、またはAS必要性を判定する。既存のfactored-field整数Dixonは次数64・未知数500・全行1000・prime pattern64・4096digit・600秒等を維持したまま、この新53次入力へ適用できる。まず全元源と元単元prefixを新しく再生し、有限体で304列基底/行と全因子成分を選び、元全係数への正の再乗算だけを成功条件とする。旧停止837 RF・三段/六段法は再開しない。全AS十分性・全同型と全AS4は未完。

## 第88版：非零単根直線の全閉三一次AS必要性

明示五十三次数体で元PL一/二の全537行正恒等式を独立に証明し、全非零tau直線の三一次AS必要性を完成した。tau非零・二・四以外では元rank六/P可逆候補全体で三式が必要、二は既証AS候補だけに適用。元828消去の全86612除数は次数二以下で単元。低次数Hilbert一致をAS十分性へ読み替えず、全AS4は未完。
次はこの三一次核を全非零tau・四以外で九座標へ一様に表示し、既証必要条件の下で元候補とAS十分性を進める。元三Lの全係数をt冪から復元して全3minorのgcdを調べ、多項式Bezout/単元列変換で任意のpivot極を除く。新しい九座標入力で元Q/Pfの有限係数代数と構成族を照合する。旧停止した三Lなし十二座標837 RF/graded法は再開しない。全閉AS十分性・全同型と他形式/全AS4を継続する。

## 第89版：h一枝の全閉Koszul開集合と全同型

単根直線x=y=一の構成h一枝で、二次判別式16tau(tau-4)(tau-3)と元十二座標を明示し、全197ノルム・十一イデアルの全コロンから次数65の明示除外式非零全閉値のKoszul AS十分性を証明した。構成族内の完全不変量はtauとk、k二乗=tau(tau-4)(tau-3)。tau三で一類、他で二類、全AutはGmで単冪なし。除外62係数値とh両虚数枝・網羅性・全AS4は未完。
次は構成h一枝のD65全零点のうち零・二・四以外の62係数値を処理する。主座標分母の四次F二と、他の58閉値を分け、後者は元テンソルの有限係数代数と算術Koszul濾過で十分性を試す。F二では二次曲線の射影閉包と元v十一零chartを扱い、表示の極をNONASに読み替えない。逆順120秒停止法は再開しない。h両虚数枝、三L下の元候補網羅性、他形式と全AS4を継続する。

## 第90版：h一枝の全十閉係数AS性と除外次数55

構成h一枝の十次F八全十根で元AS十分性を証明した。元40次元orderの原始元と四つの十次数体を厳密復元し、元orderの剰余分離から全四成分の13進placeを確定した。元テンソルの全整性・十一Koszulコロン・反対/実反射とDVR各次数bar持上げで全閉AS4を得た。従って全閉十分開の除外次数は65から55、許容係数例外は62から52へ減る。同型不変量tau,kと全AutGm・単冪なしも延長。h両虚数枝・網羅性・全AS4は未完。
次はh一枝D55の残る全52許容係数値を処理する。F一/F三/F五/F六/F七はtau三への37/193/97/53/73進特殊化と元有限Koszul幾何を調べ、F四/F九は別の既証AS剰余値を選ぶ。四次F二では二次曲線の射影閉包と元v十一零chartを扱う。原始元基底の整性や単根を推測せず、元order剰余の分離を使う。逆順120秒停止法は再開しない。h両虚数枝、三L下の元候補網羅性、他形式と全AS4を継続する。

## 第91版：h一枝五因子全30閉係数AS性と除外次数25

構成h一枝のF一/F三/F五/F六/F七全30根もKoszul AS4と証明した。元orderの全数体を37/193/97/53/73の分離placeで覆い、元T三/k零テンソルから有限体37二乗・193・97二乗・53四乗・73二乗で六点と全十一Koszulコロンを直接構成した。全既約性・元係数整性・DVR/bar持上げにより全閉十分除外度は55から25、許容係数例外は52から22へ減る。完全構成同型tau,kと全AutGm・単冪なしも延長。h両虚数枝・網羅性・全AS4は未完。
次は残るh一枝F二(次数四)/F四(次数六)/F九(次数十二)の全22係数値を処理する。F四/F九はtau一への769/241進特殊化と元有限点幾何を試す。tau二/k両符号のF五有限種はapolar条件で不成立だったのでAS種に使わず、同じ探索を再開しない。F二はaの零による射影座標極として別chartを構成し、元v十一零とP単元を確認する。一般QQ(tau)逆順120秒停止法は再開しない。h両虚数枝、元三L下の候補網羅性、他形式と全AS4を継続する。

## 第92版：h一枝十八閉係数AS性と除外次数七

構成h一枝のF四/F九全18根もKoszul AS4と証明した。整数単位値と全有限体因子約数から両パラメータ因子の既約性を証明し、元orderを769/241進のtau一全剰余へ分離した。F九は原始元tau+2i+kを用い、四有限Koszul種と全コロン・元整性・DVR/barから全成分AS性を得た。十分除外度は25から7、許容係数例外は22から四へ減る。同型不変量tau,kと全AutGm・単冪なしも延長。残る四根は座標極であり、h両虚数枝・網羅性・全AS4は未完。
次は残る四次F二の四座標極を処理し、構成h一枝を非零・二・四以外の全係数で閉じる。元補助三分子はs/f次数一なので、二次根を代入する前の十二座標をs,v十一の斉次一次式として再構成する。この表示の分母はtau零/二だけで、任意のa極を持たない。F二上の正則枝はi=-(tau-4)^2/(4(tau-3))、k=両符号b反対枝/4で四次数体に表し、元線形表示から全係数を特殊化する。29進tau一の二有限Koszul種は局所Gaussian相殺後に生成済み。反射Jで他方の射影chartを覆い、v十一零を落とさず全同型とAutを証明する。元三L下候補網羅性・h両虚数枝・他形式と全AS4は継続。

## 第93版：構成h一射影族の全許容係数AS性と全同型

構成h一枝の射影閉包をtau非零・二・四以外の全閉係数で完成した。元十二頂座標の明示多項式一次枠、二つの射影根表示、P resultant16tau六乗(tau-4)二乗(tau-2)五乗と全実反射を証明し、v十一零を含めた。残四極は正則四次数体と29進二Koszul種でAS十分性を証明。完全構成不変量はtau,kでk二乗=tau(tau-4)(tau-3)、tau三で一類/他で二類、全Autと自明単冪中央化群はGmで非自明単冪なし。構成h一族の係数例外は零。他h枝・元候補網羅性・全AS4は未完。
次はx=y=一の残るh虚数枝と反対枝を進める。h=iの二conicをs,u,v十一の射影二次式として元入力から構成し、六つの元三次源の最大minorで全閉の共通成分を制御する。tau三の既証全AS点へ接続し、射影四点被覆・平坦性と各成分の幾何学的一般AS性を証明する。全閉十分性には実有限Koszul濾過が必要で、bar半連続性だけを一様開へ読み替えない。構成h一は全許容係数で完了したが、元三L下候補網羅性、h虚数枝全特殊値、他形式と全AS4を継続する。

## 第94版：h両虚数枝の全閉四点被覆と幾何学的一般AS性

残るh虚数枝で、元六三次源の二実minorと全Bézoutから全tau非零・四以外の射影conic交差が長さ四の有限平坦被覆と証明した。native全GB正所属・全S対・元十五Pf正恒等式、tau三の全元Q/P/Pfと既証十点AS再生により各成分の幾何学的一般Koszul AS性を得た。実反射で両虚数枝を接合し、構成十二一般AS点は各中山符号に六同型類、全Aut/自明単冪中央化群Gmで単冪なし。全閉AS十分性・元候補網羅性・全AS4は未完。
次はh虚数枝の全閉AS十分性を進める。二conicのpencil行列式三次を元係数で分解し、二次塔による四点係数域への簡約が可能か調べる。可能なら同じ元テンソルの六点幾何から有限Koszul濾過を有理関数域で正確に構成し、全ノルム・実分母を保存して有限係数例外へ縮小する。四次商のnative演算も利用できるがparameterdegree100等の上限は上げない。bar半連続性だけを一様Koszul開へ読み替えない。全閉同型・Autと元三L下候補網羅性、他形式と全AS4は継続する。

## 第95版：h虚数被覆の全閉退化・二Pf零値と条件付き全同型

構成h虚数四点被覆の全閉退化を明示した。四次Bの四根では二重点一つと単純二点、別の二次Fの二根では四被約点中ただ一つが主Pf零、それ以外は四被約P可逆点となる。元二十一Macaulay行列と全係数から主Pfの射影resultantを確定し、座標極と区別した。三つのh射影平面の実二minorはtau二以外で単元なので、AS成立かつP可逆点では全特殊値も含め同型・全AutGm・単冪なしが決まり、完成済h一族との重複もない。h虚数全閉AS十分性・元候補網羅性・全AS4は未完。
次はh虚数枝の主Pf零二係数値で各一射影候補を元の全十六平坦化から明示し、階数低下か既分類の正交換子ASへの認識かを判定する。主Pf零では初めの六列が関係基底とは限らないので使わない。P可逆の全閉AS十分性では、停止した四minor全RREFを上限変更して再開せず、二nil点に適合した関係のblock分解、または別の有限Koszul正証拠へ進む。元三L下候補網羅性、他形式と全AS4は継続する。

## 第96版：h虚数主Pf零四点の元三次障害による全AS排除

構成h両虚数枝の主Pf零二係数値・全四点を、元代数の三次次元二十二により全AS排除した。元の全平坦化は四/六/四、実対称射影は五次元・交換子一であり、初めの六列を使わず実関係六基底を復元した。元四十八左右三次源の全有理制限192行256列を完全再構成し、QQ階数168・元四次体階数42を証明した。従って構成AS点には全閉で主Pf可逆が必要である。一般の正交換子AS境界を排除せず、残る主Pf可逆閉点の十分性・元候補網羅性・全AS4は未完。
次はh虚数係数曲線を、T四の合流点での射影から二次関数体へ厳密に変換する。元二conicのT resultantから得る平面四次曲線は有理二重点を持ち、その点を通る直線の傾きrと二次根zで表示できる。全birational恒等式と実分母・抜けるchartを証明してから、停止した四次体上の全minor RREFとは異なる二次係数域で有限Koszul正証拠を進める。旧上限を変更しない。P可逆閉点のAS十分性・元三L下候補網羅性、他形式と全AS4は継続する。

## 第97版：h虚数四点被覆の幾何学的既約性と種数二の二次関数体

元h虚数係数曲線を有理通常二重点から射影し、明示五次平方自由式の平方根による二次関数体へ厳密に変換した。元T resultant、全二次係数と判別式、元両conicへの掛け戻しと双方向逆写像から、四点被覆の幾何学的既約性と射影正規化の種数二を証明した。元T写像は次数四である。傾き無限遠の唯一の許容点はT六/s=(1-i)/二/u=-(三+六i)/五と明示し、捨てずに保持した。これは係数域の新構造帰着であり、閉AS十分性・元候補網羅性・全AS4は未完。
次は傾き無限遠の元T六Gaussian点のAS十分性を完成する。元テンソルの全係数を13整数化し、発見済みF十三上の十一イデアル全コロンと特殊双対の二次性・Frobenius対合を独立再生する。元一般/特殊の全平坦化とDVR各内部次数bar持上げから標数零AS性を証明する。新種数二係数域の一般六点法も既定次数百で停止済みなので、同じRREFや上限変更で再開しない。全閉一様十分性には別のprojective分数なし正証拠を用いる。元三L下網羅性、他形式と全AS4は継続する。

## 第98版：T六の構成全ファイバーのAS十分性と六同型類

T六で構成h虚数の全四点のAS十分性を完成した。元四点はGaussian一点と既約三次体三点で、十三の十一イデアル濾過と、七十三の元整place・四超平面コロン周期から得た十一濾過を用いた。元両conic/全十五Pf/巡回係数/全単元minor・全積/全コロンとDVR各内部次数bar持上げで全点がKoszul AS四次元となる。h一を合わせ各中山符号に十二構成AS点・六同型類、全Autと自明単冪中央化群はGm、単冪なし。元全候補の構成族網羅性と他の閉値、全AS4は未完。
次はT六で成功した二nil線・四二平面・四超平面の有限コロン周期を一般係数へ進める。ただし同じnil親を含む二平面が一般にも存在するかを、元E二商の三行四列写像と有効な有限埋込みで先に判定する。非零三minorならその一般化は捨てる。可能な場合だけ、六点の全四minor RREFを使わず、原始な小さい商行列・PGL座標と正のコロン周期で一様な有限正証拠を構成する。停止済みの未約分三minorも次数百上限を上げて再開しない。全閉一様十分性・元三L下網羅性、他形式と全AS4は継続する。

## 第99版：虚数根構成族の八十九次一様Koszul十分開と全分岐AS性

構成h両虚数枝で、明示八十九次平方自由D非零の全閉値にKoszul AS四次元の十分性を証明した。二nil線・四二平面・四超平面の元E二核周期を構成し、スカラーFrobenius補題から全次数十一コロンを導いた。十五実単元ノルムと全分母の正確なlcmがDであり、許容未処理例外は高々八十六根となる。Dは分岐四次Bとcoprimeなので、全四分岐値の全幾何学的点もAS、各中山符号にh一を合わせ五類、全AutGm・単冪なしまで確定した。三/六も十分開に入る。八十六例外・元候補網羅性・全AS4は未完。
次は明示D八十六許容例外を縮小する。固定十一族の二次商汎関数の左右核と二行二列の対応を調べ、射影正規化やminor選択に由来する不要因子を除く。単純なeta*v末尾のFrobenius縮約は実核条件を満たさず不採用なので再利用しない。二行対応が成立する場合だけ任意の超平面始点と正の周期を使い、成立しなければ別のminor/係数chartの正証拠から第二十分開を構成しDとのgcdを取る。八十六根を非ASとせず、残る本質的閉値は元Pf/低次障害/算術AS持上げで判定する。元三L下網羅性、他形式と全AS4は継続する。

## 第100版：虚数根構成族の元行列階数被覆と二十三次AS十分開

構成h両虚数枝の全閉Koszul AS十分開を、八十九次から二十三次平方自由式へ拡大した。商の核基底の極を仮定せず、元正則行列の一般零minorの閉値延長と八つの正の実minorノルムBézout被覆を用いた。全十一コロンは既証スカラーFrobenius補題で全次数に延びる。許容未処理係数値の上界は八十六から二十へ減り、全分岐値と三/六は保持する。除外値の非AS性、元候補網羅性、全AS4は主張しない。
次は二十許容例外から射影座標と超平面始点の不要因子を除く。標準二平面は全許容値で直和となり、二つの商対合の左右核は反対の標準二平面である。二行二列の二段対応はtrace零・二乗scalarを満たすことまで新たに確認した。これを用いて任意の超平面始点から四周期を構成し、商汎関数の別正規化・係数射影chartの第二十分開と既証式のgcdを取る。残る本質的閉値は元Pf/低次障害/算術AS持上げで判定する。元三L下網羅性、他形式と全AS4も継続する。

## 第101版：二完全対合の四超平面周期と十五次AS十分開

構成h両虚数枝の全閉Koszul AS十分開を十五次式へ拡大し、許容未処理係数値を二十から十二へ縮めた。標準二平面の直和と二つの完全対合を元係数で証明し、二段対応のtrace零・二乗scalarから任意の非零始点の四超平面コロン周期を得た。対合成分一の正規化と第二平面C一chartの元全積・八実階数ノルム被覆が新二十五次開を与え、旧二十三次開との正Bézout和が十五次開となる。全分岐値と三/六、既証全同型・Autを保持。十二例外、元候補網羅性、全AS4は未完。
次は残る十二許容値のうち四次係数基底の二次極とV一chart無限遠の八次極を、S一chartで作り直した元正Groebner係数代数から処理する。新S一の正基底・全S対・元cubic minor Bézoutは新計算で成立した。元最高テンソルをS一へ同次的に戻し、二nil親の原始核・標準/第二平面と二対合を再構成し、別十分開と十五次式の正gcdを取る。既知F二上の四P零点はA三二十二で非ASだが、同じ二係数値のP単元点は未処理として保持する。元三L下網羅性、他形式と全AS4も継続する。

## 第102版：構成虚数根族の全閉AS必要十分性と全同型の完成

構成h両虚数枝の全許容閉値で、主Pfaffian非零がKoszul AS四次元の必要十分条件であることを完成した。S一の元十五Q/十五Pf正所属と二対合・八階数被覆が旧十五次開の全座標極を除き、残余をF二の二根へ縮めた。二根五±sqrt(-七)では四次係数代数のP零rank一冪等元を分離し、補rank三上の十五実単元ノルムを全て非零と証明した。従って各虚数枝の三P単元点は全AS、既知一P零点はA三二十二で非ASとなり、構成族の未判定閉点は消えた。全同型は実反射、全AutGm・単冪なし。h一を合わせ各符号でT二は三類、T三/分岐四値/F二二値は五類、他は六類。元候補網羅性と全AS4は未完。
次はx=y一の元rank六/P単元候補に三L必要性を適用した後、構成h一/両虚数枝に尽きる必要性を証明する。三変数の一般網羅定理をこの特殊直線へ無条件に制限しない。まず既証length二十四/P零dual quotient十二の全有理係数をこの直線へ正確に制限し、全分母が恒等零でないかを検査する。元九次元splitから新しい有限471/330実minorとP零商のsurjectionを得て幾何学的一般Tの元候補網羅性を実証し、実際の極集合を保存する。その後は全射影chartと閉特殊値を、正の元行列上界/下界と構成済全閉AS族に接続して処理する。必要性と十分性、構成族と元全候補を混同しない。他形式・全AS4も継続する。

## 第103版：単純根特殊直線の幾何学的一般元候補網羅性

x=y一の幾何学的一般Tで、元rank六/P単元AS候補が構成h一/両虚数の十二点に尽きることを証明した。三L必要性はこの直線で既証なので追加仮定でない。旧三十三Pfのcompact行列はrank469で上界を制限できず、元全四百九十五Pfを使う495行1170列の新471minorと330行境界minorから長さ上界二十四を得た。直線へ正確に制限したP零dual十二次商の元全式・rank四block・全射を証明し、構成十二AS点と長さを埋めた。従って元P単元必要schemeは十二被約点、各符号六全同型類・AutGmとなる。全閉元候補網羅性・他形式・全AS4は未完。
次は三Lを課した九変数の元商に対する正の次数付き基底と全閉階数を構成し、一般網羅性を全閉へ広げる。全十五Qと全495Pfの新源を使い、二次/三次/四次の正S表示と実小minorの極を明示する。旧十二変数PL所属の停滞ドライバは必要性の問題なので再開せず、既証三L下の九変数商という異なる入力で旧40行/300列/120秒・全600秒/二GiBゲートを維持する。全分母と境界の必要性を監査し、構成済の全閉射影族とP零rank四dual族の正表示から元候補の閉支持を被覆する。T二/三の元全候補完成は保持し、他の閉値に追加点があれば元Pf/全関係空間/低次障害で判定する。他形式と全AS4も継続する。

## 第104版：元候補の明示五百六十三次全閉網羅開と全特殊分岐値の分類

x=y一の元主Pfaffian非零AS候補について、明示五百六十三次D非零の全閉値で構成族への網羅性を証明した。位相九変数の元四次行列の全閉rank上界471と、七十九正行・六十四元traceの全整数掛け戻しが548次開でrank471/境界rank330を与える。dual商の実ノルム/全射/全分母は18次に集約し、構成十二次flat係数schemeとdual十二次schemeの非交差・長さ二十四一致から全閉必要schemeを決定した。rank四はdualの幾何学的台を指し、二重数方向の六Pfは平方零を使う。全B四根とF二根もD可逆なので元候補の五類/符号まで完成。残る許容係数値は高々五百六十で、他形式と全AS4は未完。
次は明示D五百六十許容例外を、実際に異なる元行と小さい商blockの第二正rank atlasで縮める。旧261次因子を通る1009/tau288でprefix Q二/S三の430次像からaffine十八/残余二十三を選べたが、三つの18行逆法は百二十秒上限で停止済み。同じ逆問題は再開しない。有限選択を9/9/12/11または六以下の商blockに分け、各段で新しい残余源と選択minorを正確に検証し、全体六百秒を保持して第二十分開とのgcdを取る。正証拠Aの元整数行・traceは固定入力から再生でき、旧長時間RREFを繰返す必要はない。残る本質的閉値は元全関係空間/射影familyと必要式を直接比較して判定する。他形式・T零/四の接続と全AS4も継続する。

## 第105版：有限平坦閉包によるdual表示の十五例外値の全除去

x=y一の元必要係数代数がsource定階数471と射影境界rank330から有限flat階数二十四となることを証明した。一般dual十二次部分のDedekind基底上のflat閉包はrank四以下の台を持ち、構成rank六・flat十二次schemeと交わらない。Chinese remainderと一般長さ一致で元必要代数の全閉直積分解を得た。従って元主Pf非零AS網羅性にはdual表示の極の条件が不要で、548次source開だけで成立する。余分な十五許容係数値は全て処理済み、未処理上界は五百四十五へ減った。この結論は別の元source定階数・境界全射atlasにも適用できる。他形式と全AS4は未完。
次は残るsource548次の各既約因子について、元多項式行列の有限整placeで実471/330 minorを選び、有理既約性とGauss補題から全共役閉値へ階数下界を持ち上げる。元三L sourceは多項式なので旧prefixの極では評価しない。各有限体因子の既約性と複数素数での可能因子次数の共通部分を正確に検証する。巨大有理逆行列と局所Bezout法は上限停止を保存済みで同じ方法を再開しない。他形式とT零/四の接続、全AS4も継続する。

## 第106版：単根直線の元主Pf非零候補の全閉網羅性と全同型の完成

x=y一・T非零二四以外の元主Pf非零AS候補を全閉値で構成h一/両虚数族へ網羅した。548次の許容二十一既約因子・全545根を、十九有理既約性証明と元四百七十一次/境界三百三十次minorから全共役閉値で被覆した。四次/八次の二因子は境界をz八+z零へ替えて処理し、残る例外係数値は零となった。有限flat二十四次必要schemeとrank分離した十二次閉包の直積を全基底へ接合した。全AS判定・全同型・全Autは既証全閉構成族へ接続し、各中山符号でT三またはBF零は五類、他は六類、T二の既証三類も保持する。全AutはGm、非自明単冪なし。軸外・他形式・全AS4は未完。
次はS21二重根全閉排除で局所化から外したkappa一/マイナス一を調べる。元標識三次式の三重根x=y三と二重根x=yマイナス一が具体的未被覆候補であり、既存定理の範囲と照合して未処理の方の元全巡回核・十五必要式・全Pfへ着手する。T零は既存全閉t零定理へ接続し、T四は二被約基点の第一形式の定義域外である。新しい直線を容易さだけで選ばず、判別式面の残る境界を優先する。同じ巨大逆行列・停止済手法は再開しない。他形式・全半単純被覆・単冪共役と全AS4も継続する。

## 第107版：判別式非零対角面の四次flat被覆と旧A極の全除去

未被覆の二係数面x=y=nで、標識h一の元二conic交差がnマイナス一/三以外の全tで有限flat四次となることを証明した。全210個の6minorと十二重み47項から正恒等式(n三差)四乗(n一和)三乗を得た。元頂平面の共通分母は二(n一和)だけで、旧A=n二乗マイナスt二乗プラス一は三補助座標と最終十二頂座標から厳密に約分される。一般三係数族のflat近傍と対角被覆のflat性により元十五Q/全495Pfを全閉値へ延長した。n一/t三の全四AS種点から各成分の幾何学的一般Koszul AS性も得た。CRTを先に使えばflat閉包補題のDedekind基底仮定が不要なことも証明し、二/三係数基底へ適用可能となった。対角面の全閉AS十分性・元候補網羅性・他二次根枝と全AS4は未完。
次は判別式非零対角面の残る二次根枝をh+h逆+一=nという有理二重被覆で扱う。元二conicをこの二係数(h,t)へ正確に制限し、全degree三乗法minorから正の単位恒等式と有限flat性を調べる。元auxiliaryのA極が全枝で約分するかを先に検証し、残るh+yの表示極ではplaneを別基底で飽和する。有限flatな構成十二次schemeを揃え、元三L必要性・元行列定階数との接続を進める。旧三重根/マイナス一/判別式面は完成済みなので再計算しない。全閉Koszul性は有限の全次数証拠で別に証明し、bar一般点論法を一様開へ読み替えない。全AS4を継続する。

## 第108版：対角面の十二次flat構成被覆と元候補の幾何学的一般完全分類

x=y=n・nマイナス一/三以外で、残る二次根枝もh+一+h逆=nの二重被覆と元標識uの平面座標により旧A/h+yの極を全除去した。全210minorの正64重み670項恒等式から全h非零/±一以外の有限flat四次を証明し、h一成分と合わせ全閉基底上の抽象十二次flat構成被覆を得た。元三係数基底の対角素因子上のDVRを用い、元必要代数flat二十四とP零十二次閉包、構成rank六十二点の長さ一致から対角面の幾何学的一般元P単元候補網羅性を証明した。元三L必要性も旧1132増大上界と非零実minor下界から対角面に延長し、一般定理の無条件特殊化を避けた。全十二点Koszul AS、各中山符号六全同型類、全AutGm・非自明単冪なし。全閉対角のAS/網羅性と全AS4は未完。
次は対角面の閉値へ進む。n二乗マイナスTプラス一=零は旧補助極を除去できた一方、構成各平面の像の衝突や主Pf零が起こり得る本質的境界であり、元頂像の交差・主Pfと必要式を直接比較する。まず二conicと元Pの射影resultantまたは明示小さい乗法normで主Pf零支持を確定し、h一/二次枝の全閉rank六条件・互いの非交差を調べる。同時に元1132minorを対角二係数へ扱い、三L必要性の残余を有限表示する。一般bar論法を全閉Koszul開へ読み替えず、必要な有限全次数Koszul証拠を構成する。既に完成した判別式面/三重根/マイナス一を再計算しない。他形式・全半単純被覆と全AS4を継続する。

## 第109版：対角全閉構成埋込み・主Pf零因子・元候補の全閉網羅開

対角面nマイナス一/三以外・t非零で、三標識平面の実6minorを四t(h差k)三乗と証明し、有限flat十二次構成被覆の元頂空間への全閉埋込みを得た。旧A/h+y/T二を埋込み例外にしない。元主Pfの線形/二次因数と全射影Sylvester/Macaulay行列式から、全構成幾何点の主Pf単元条件を明示平方自由D=(T四差)LMGH非零へ必要十分に確定した。Dの双次数は八/七である。さらに元1132/471/境界330の索引付き実minor開では元主Pf単元候補schemeが全閉で構成長さ十二schemeに一致することを証明した。二有理種点の全元源を新生成し、旧A零曲線の三四分の一/五四分の一点もこの開に入ると確認した。全閉AS十分性と開の外の元網羅性・全AS4は未完。
次は元候補を全閉で網羅した明示minor開上のAS十分性を進める。二被約基点から全対角面で得る二nil線を元E二積から構成し、既証h一/虚数枝の十一イデアルKoszul濾過に必要なnil親/四二平面/四超平面の周期を二係数へ持ち上げる。まずh一四次係数商の実乗法と二nilの6行4列積の階数・有限コロンを正確に生成し、有限全次数証拠の成否を判定する。bar一般点論法だけを一様閉Koszul開へ読み替えない。主Pf零支持L/M/G/Hは明示有理曲線表示を使って別に元rank/Hilbert/既分類正交換子へ接続し、P零だけからNONASとはしない。minor開外の元三L必要性・他形式・全AS4も継続する。

## 第110版：対角h一の二変数全閉Koszul十分開

対角h一四点被覆で、二nilと標準親平面の生成元を二係数上の明示式へ降下し、元E二の四平面コロン周期と二完全対合のtrace零を厳密に証明した。二次塔の実八次元乗法行列で索引付けした十二単元ノルムと全十八分母から非空の全閉Koszul AS十分開を得た。未展開ノルムを因数分解済みとせず、全次数Frobenius補題と四超平面周期により全四点のAS四次元十分性を証明した。有理種点n二/t三はこの開と元網羅開の双方に入り、元1132/471/330minorは294/532/858である。他標識根と開の外・全AS4は未完。
次は残る標識二根の二変数全閉AS十分性へ進む。hとtを係数として元二conicの四次有限自由商を具体的に構成し、元関係から二nilの標準親平面・四平面コロンと二完全対合を再生する。この枝のpencil判別式には有理係数の三次因子が残るため、h一の二次塔表示をそのまま強要しない。まずF一chartの四次消去式とSの正確な逆表示から実乗法表を作り、全元conicを掛け戻す。座標係数次数百と有限予算を保持し、単元条件は必要なら展開しない実乗法行列式で索引付ける。h一の補集合、元網羅開の外、他射影形式と全半単純/単冪接合も未完のまま保持する。

## 第111版：対角明示開の全閉AS分類・全同型・Aut

対角面の元候補網羅開に全閉AS十分性を接続した。残る二標識根の四次自由商を混合基底で構成し、元核積・小さいFrobenius余因子・七実ノルムから全四点のKoszul AS性を証明した。実反射が全閉で標識hを逆数へ移すことを元全成分で確認し、一つの良い標識を持つ基底開へ八点のAS性を降下した。h一十分開と元網羅開との交差で、元零交換子AS候補は構成十二次被覆の幾何点に正確に一致する。全同型と全Autは十二の明示生成元行列による頂直線比較で完全に決まり、非自明単冪はない。共通有理閉値n七半/t三では相異なる十二候補が全AS、各中山符号六同型類、全AutGmである。補集合・他形式・全AS4は未完。
次は対角開の明示補集合を具体的に減らす。最初の対象はh一係数chartのAline=n+Tマイナス七=零、すなわちn=七マイナスt二乗の曲線である。元二conicのF零制限と元主Pfを再生成し、無限遠点と有限点を具体的に分けて、既証T零・nマイナス一/三・T四除外と混同せず全閉AS十分性へ進む。残る標識根には新しい七ノルム開と実反射を使い、元網羅開との交差を実minorで確認する。共通閉値n七半/t三の完了を全対角面や全AS4の終了としない。ノルム/元minorの補集合、他射影形式、全半単純と単冪接合も保持する。

## 第112版：係数chart境界曲線のh一全閉AS十分性

対角面の係数chart境界n=七マイナスt二乗で、h一四次被覆を互いに交わらない二つのエタール二次被覆へ分けた。元全核積・七実ノルム・全分母を異なる二chartで計算し、全有理係数の正Bezout等式により有限側全域と無限遠側のT二以外をASと証明した。残るn五/T二の無限遠二点は、適切な五進素点の二十五元体で十二/十四イデアルの全二十六コロンを検証し、有限自由二次双対と各内部次数のbar複体で標数零へ持ち上げた。従ってt非零/T四八以外の曲線全閉域で構成h一四点は相異なるKoszul AS四次元である。T九を誤って除外しない。他標識根・元網羅開外・全AS4は未完。
次はAline零曲線上の残る二標識根へ第111版の七ノルム開と実反射を接続し、第112版のh一全閉十分性との交差で元候補の全閉分類を進める。まずn六/t一などの曲線上の有理係数値で残根の全七ノルム・全分母と元1132/471/330実minorを確認し、非空の曲線開および具体的完全fiberを確定する。元網羅開外、他の対角十分開の補集合、他射影形式、全半単純/単冪接合も保持する。

## 第113版：境界曲線の元AS分類開と完全有理fiber

Aline零曲線のh一全閉十分性を残る七ノルム開と元候補網羅開へ接合し、曲線上の非空な全閉元AS分類開を得た。新しい有理係数n六/t一で、残標識の全七実ノルム・全三十五分母、四次trace判別式と元三minorを確認し、元候補が相異なる十二AS点で尽くされると証明した。元h一反射の全十二恒等式から、曲線全域で無限遠二点と有限二点がそれぞれ交換されることも証明した。n非零では構成h一は各符号二同型類、全AutはGmであり、分類開の残八点にも全AutGmが成立する。n六/t一の完全fiberは各符号六同型類、非自明単冪なし。曲線開外は有限だが未解決を残し、全AS4も未完。
次は別の明示補集合n二乗マイナス六n+四Tマイナス七=零のh一分岐を処理する。この曲線は(n三差)二乗+四t二乗=十六で、有理表示n=(七マイナスu二乗)/(一+u二乗)、t=四u/(一+u二乗)を持つ。元二次塔のκ零、θ二乗と元conicを直接再生成し、二つの幾何点の全閉AS性へ進む。Aline零分類開外の有限閉値、元網羅開外、他標識のノルム開外、他形式と全半単純/単冪接合は保持する。

## 第114版：分岐曲線の全閉h一AS十分性と十点完全fiber

第一二次塔の分岐曲線n二乗マイナス六n+四Tマイナス七=零で、h一flat四次被覆のnil方向を厳密に分離した。主Pf単元域では二つの幾何学的点が各長さ二を持ち、全閉値で両代数がKoszul AS四次元と証明した。有理パラメータの二chartの元核積・七ノルム・全分母と正Bezout等式により余分な例外を全除去した。実反射が二点を交換するのでn非零では各中山符号一同型類、全AutGmとなる。残る標識ノルム開と元網羅開への接合も非空で、有理値n三五分/t八五分では元候補が相異なる十点、各符号五同型類、全AutGm・非自明単冪なしと確定した。長さ十二を十二点とは数えない。分類開の有限補集合・他形式・全AS4は未完。
次はh一二係数十分開の残る補集合を具体式へ縮める。第110版に固定した実八次元単元ノルムを、係数座標上限百を保持するスカラー消去表示で展開し、全実分母と主Pfの必要支持を分ける。各段120秒・全600秒・既存1600次数/250000bitの有限予算を固定し、得られた因子に別chartまたは今回完成したAline/分岐曲線の全閉定理を接続する。巨大因子展開が停止したらWIPを保存し、同じ計算を反復せず未被覆の具体曲線へ移る。Aline/分岐分類開の有限補集合、元網羅開外、他標識根・他形式・全半単純/単冪接合も保持する。

## 第115版：h一未解決支持の二明示曲線への縮小

全四点同時主Pf単元の二係数域で、h一の未解決支持を明示二曲線Q=(n三差)二乗+T(T四差)とR(双次数二/四)へ縮めた。元十二実ノルムを全展開・全因数分解し、第二chartとの余分な二曲線交点を次数四/六/十六の三数体へ正Bezoutで帰着した。全五十二係数対は第三chartの独立成分と対応小行列式を選び直し、全共役・全t符号・全Gaussian符号の十二実ノルムと全分母の数体逆元で解決した。第一判別式と他標識用M/Hをh一十分性から除き、Aline零も既証全閉定理で接合した。元網羅開と残標識開を交差すると、第111版を真に広げる二係数全閉元AS分類開を得る。曲線Q/R、L/G零上の部分単元点、元網羅開外・他形式・全AS4は未完。
次は残るQ=(n三差)二乗+T(T四差)=零を全閉で処理する。有理表示t=四u/(一+u二乗)、n=三+八u(一マイナスu二乗)/(一+u二乗)二乗では第一κ平方が完全平方となり、h一は二つの有理点とrho二乗=u四マイナス八u三+二u二+八u+一の二次被覆に分かれる。元全核積と対合は三モデルで確認したが、独立成分の固定選択と高次数ノルムには停止が残る。全余因子ベクトルから独立な線形汎関数を選び、係数上限百を保つスカラーノルム表示と正Bezoutで全閉へ進む。Aline交点は第112版で既解決。曲線R、L/G零上の個別単元点、元候補網羅開外、他標識・他形式・全半単純/単冪接合は保持する。

## 第116版：曲線Qの全閉AS解決と残余一本化

残る曲線Q=(n三差)二乗+T(T四差)=零のh一全閉AS十分性を完成した。有理パラメータで第一κ平方を分裂させ、二有理点と一二次被覆へ分けた。全余因子ベクトルの非零な線形汎関数と、実最大minorの正確な線形結合から階数を保証し、固定した一成分・一minorの零をAS否定へ読み替えない証明を得た。五つの実chartと反射を全係数の正Bezoutで接合し、Aline交点は既証第112版へ戻した。従って全四点同時主Pf単元域でh一の未解決支持はR一本に縮小し、元網羅開と残標識開との交差で二係数元AS分類開も拡大した。新有理値n三百八十七二百八十九分/t十六十七分では相異なる十二候補、各符号六同型類、全AutGmである。R・L/G零上の個別単元点・元網羅開外・全AS4は未完。
次は残るR曲線を全閉で処理する。正規化はt=u+u逆、n=(四u八マイナス八u六+十一u四マイナス五u二+一)/(u二(二u二マイナス一))で、第一κ平方も完全平方となる。三元モデルのconic/巡回テンソルは既に生成した。二有理theta点とrho二乗=マイナス二(四u八マイナス六u六+五u四マイナス二u二+一)の二次被覆へ分け、今回の全余因子・正minor結合・スカラーノルムと反射を接合する。Aline交点は第112版、第一分岐交点は第114版へ戻す。正規化の二Tマイナス七の衝突n三半/T七半と、二Tマイナス九でn有限となる枝を落とさず被覆する。L/G零上の個別単元点、元網羅開外、残標識・他形式と全半単純/単冪接合も保持する。

## 第117版：全四点同時主Pf単元域のh一全閉AS十分性完成

残るR曲線も全閉で解決し、t(n一和)(n三差)(T四差)LG非零の全四点同時主Pf単元域で、構成h一の全幾何学的点のKoszul AS十分性を完成した。Rの有理正規化の二特殊値も含め全閉被覆を証明し、二有理点と二次被覆の六chartを正Bezoutで接合した。残因子は既証Aline/第一分岐/Qの全閉定理へ全て戻る。元座標次数百を保ち、大きい源minorとノルムだけを既存スカラー表示で扱った。元AS分類開は元網羅開と残標識開の交差へ広がり、h一追加条件は全て不要となる。新有理値n六百六十九二十八分/t五半では十二候補・各符号六同型類・全AutGm。LG零の個別主Pf単元点、残標識開外・元網羅開外・他形式・全AS4は未完。
次は同時主Pf単元条件から外れたLG零上の個別P単元点を処理し、h一の点ごとのAS十分性へ進む。まずL零、n=Tマイナス一を元二conicと主Pfへ直接代入し、第一κ平方がt二乗(T四差)二乗となる二枝を分離して、どちらがP零/単元かを正確に判定する。P零は零交換子候補からの除外と既知正交換子への接続を区別し、NONASと即断しない。G零上の他のP単元点、残標識根のノルム開外、元網羅開の補集合、他形式と全半単純/単冪接合を保持する。n零の三乗根対角作用は元核の重み0/2/2/1/0/1/1/0/2/2/1/0を持ち標識を巡回させる観察があるが、全閉被覆接合前につき自動完成扱いしない。

## 第118版：個別主Pf単元h一全閉AS十分性の完成

同時単元域に限っていたh一十分性をLG零上の個別P単元点まで拡張し、t(n一和)(n三差)(T四差)非零の全基底で構成h一の全P単元点のKoszul AS四次元十分性を完成した。L零の二枝の元Pfを厳密に分け、G零では可逆生成元変換diag(一,t逆,一,t)と全項の偶奇で平方根を係数から除いた。四chartの正Bezoutと、残二次例外に対応する既存Q実chartの四次数体逆元で全閉点を覆った。一般の有限flat商の核がP十二乗で消える補題から、全点同時単元を仮定しないP局所化網羅性も証明した。ただし選択minor開の実際の拡大は主張しない。P零点のAS認識・他標識根・元網羅開外・全AS4は未完。
次は元P単元候補の閉網羅性を進める。L零の有理閉値n八/t三で、元源と全三PL標的の有限rankは共に1122、三L条件後の二/三/四次rankは15/118/459、v十一境界rank328である。これらは1009剰余の診断だけで、標数零rank上界や三L必要性を未証明のままにする。まず条件付係数商の次数五borderと主Pf局所化を有限予算で調べ、余分な成分がP零かP単元かを識別し、元源への正所属または具体的未被覆族の証明へ進む。同じ計算の反復や固定minor零からの排除はしない。難航時は残る二標識根のT=t二乗を使う平衡表示から実ノルム支持を縮める。P零AS認識、全source補集合、他形式と全半単純/単冪接合を保持する。

## 第119版：境界n八t三の元単元候補全八点AS分類

境界L零の有理閉値n八/t三で、元三PLの全千三百六十五有理係数所属と、主Pf乗法加群の正border恒等式から元単元候補を正確に八被約点へ網羅した。二点は既証h一、残六点は実六次数体テンソル・適切な八十九素点の全十一コロンと有限自由bar持上げでKoszul AS四次元と証明した。元実反射が固定点なく八点を四対に分け、各中山符号四全同型類、全AutGm・非自明単冪なしを確定した。有理四次源rank四百五十九が旧四百七十一次minor開外を厳密に示すため、実際の元網羅開外の新分類である。L零全曲線・他標識/源補集合・他形式・全AS4は未完。
次はL零曲線n=t二乗マイナス一の元単元網羅性を一様化する。今回の九変数主Pf加群border法を保ち、まず元十五Qと全495Pfを一変数tの多項式源として生成し、有限体関数体の低次数局所化と元三PL正所属の実係数支持を調べる。全源所属・全階数は有理一閉値から一般化しない。一般式が上限で停止すれば別の実係数枠または残標識の平衡T表示へ進む。P零認識、他の源補集合、他形式と全半単純/単冪接合も保持する。

## 第120版：n零全標識の個別単元AS十分性と全同型群

n零軸t(T四差)非零で、実生成元diag(一,r二乗,r二乗,r)の三乗根作用が構成三標識枝を全閉schemeとして巡回することを証明した。元核全重み・元十二平面恒等式と全四十conic minorを厳密に戻し、従来の重み観察を全閉被覆同型まで延長した。従って残る二標識の全個別主Pf単元点もh一完成定理からKoszul AS四次元となる。固定tの全射影S三作用は単元点上で自由で、通常は十二点/各符号二類、T一・T二乗マイナス八T二十五和・四T七差の特殊支持では六幾何点/一類、全AutGmと確定した。元候補の軸全網羅性・他域・全AS4は未完。
次はn零/t一の元主Pf単元候補網羅性を第119版の正border法で解く。新しい有限診断では条件付元四次rank453、主Pf一次像rank六であり、三乗根対称性とh一の二単元点から構成六点のAS十分性・一全同型類/符号・全AutGmは既証となった。元三PLをQQ全1365行へ戻し、九変数係数商の主Pf加群と六次元実モデルから元候補を尽くすか検証する。有限rankを標数零上界にしない。L零一変数関数体の三stdは120秒停止を保存し同じ計算を反復しない。軸全源被覆、L零全曲線、P零認識、他形式と全半単純/単冪接合は保持する。

## 第121版：n零t一の元単元候補六点と一全同型類の完成

n零/t一で、元三PLの全1365有理係数正所属と主Pf加群の全四十五borderから元単元必要候補を正確に六被約点へ網羅した。条件付係数商の次数二〜五の次元30/49/42/42、実六次元巡回表現の元全十五Q/495PfとP可逆、分離原始元の二次/四次平方自由分解を厳密確認した。既証の三乗根対称性による六構成AS点と長さが一致し、各中山符号一通常次数付き同型類、全AutGm・非自明単冪なしまで元候補全体で完成した。有理四次rank453で旧471minor開外も証明。軸全源・L零全曲線・他形式・全AS4は未完。
次はn零軸の元source被覆を進める。t三/五/七の1009有限診断では条件付四次rank471と主Pf一次像rank九がある一方、旧固定三minorはt三で全て剰余零だった。零から標数零の開外は主張しない。三乗根重みで四次源を三blockに分け、新しい実471/境界330/元1132minor開を軸上で構成し、第120版の全構成ASと接続する。まずn零t三で実minorを新選択し、元PLと境界の正rank証拠を確定する。第121版で特別値t一は元候補まで完了。停止したL零関数体stdは反復せず、P零認識・他形式と全半単純/単冪接合は保持する。

## 第122版：n零軸の旧minor恒等退化と新元AS分類開

n零軸で旧471minorが恒等零となることを元QQ[t]源の三重みから証明し、旧開が軸全体を覆わないことを確定した。旧行/列数158/158/155対159/156/156により全閉rank上界469となる。新たな実1132/471/境界330minorを選び、元単元schemeが構成単元被覆に一致する非空な軸分類開を構成した。全構成AS・S三同型/Autを第120版から接続し、旧atlasの外の元全閉AS分類を進めた。新種点n零/t三は三minor48/564/395で、十二AS点・各中山符号二類・全AutGm。新行列式は索引定義で未展開、補集合と全AS4は未完。
次は新n零source atlasの実行列式支持を具体化し、軸の残余を縮める。新471は三重み157次block、境界330も重み別に分かれるので、係数次数百・各段120秒/2GiBを保持した定数pivot消去と整数多項式detを使い、実分母・det因子を分離する。元1132blockは250次native gateを越えうるため、先に正確な定数pivotで小さくし、上限を上げない。n零/t一は第121版で元候補まで完了。旧minor恒等退化は解決済みで再調査しない。停止済L零関数体stdは反復せず、P零認識・他形式と全半単純/単冪接合も保持する。

## 第123版：n零元単元全閉AS分類をT二だけへ縮小

n零軸の元主Pf単元AS分類をt(T二差)(T四差)非零の全閉値へ完成した。新source九minorの実因数支持は平方自由941次・43既約因子であり、全係数を2097個の必要整数行列式で厳密確認した。残37因子934根を適切な素点の元1132/471/境界330実minorで全共役被覆し、T一の両符号も実生成元変換で接合した。各中山符号で通常十二点/二類、T一・T二乗マイナス八T二十五和・四T七差零では六幾何点/一類、全AutGm。残るT二では三L外の二明示数体頂が実際に元15Q/全495Pfを満たし、元必要schemeは少なくとも十四点となることも証明した。追加二点のAS性とT二全網羅性・P零認識・他形式・全AS4は未完。
次は唯一残ったn零/T二を解く。三L必要性を仮定せず、元必要点は少なくとも十四点（既証構成AS十二点+三L外の追加二点）である。追加二点の全元式とA三次元20はNF四次元で確認済みだがAS/Koszulは未証明。恒等・二nil基底の各72PBW順序と制限付きF17濾過探索に正証拠はなく、NONASとはしない。まず二次代数の非可換borderでA四〜七の正確なHilbert次元をNF四次元・各段120秒/2GiB/二百万cell内で計算し、目標Hilbert不一致があれば排除する。一致なら次元の異なるコロンも許す全濾過graphまたは別の全次数十分性を検証する。同時にL零/L二の正所属後の十変数主Pf加群で元全候補の上界十四を目指す。P零認識・他域/形式・全半単純/単冪接合も保持する。

## 第124版：n零元主Pf単元chartの全閉対象AS分類完成

最後のT二を、元PL零/PL二の正所属と第三一次式を課さない十変数主Pf加群で十四被約必要点へ厳密網羅した。全55二次像を14実単項式で生成し、全220三次像をgamma=v十一+v一倍の同spanへ戻したため、元P単元商の長さ上界14が既知14点で埋まる。追加二点の元六関係をNF四次数体上の正な非可換borderで検証するとA四次元37となり、対象値35と異なるため排除できた。これでn零/t(T四差)非零の元主Pf単元対象ASは全閉で正確に構成族へ尽き、通常12点/各符号2類、T一・T二乗マイナス八T二十五和・四T七差零では6幾何点/1類、全AutGm・非自明単冪なしが完成した。P零認識・n非零域・他形式・全AS4は未完。
次はn非零を含むL零曲線n=Tマイナス一の残二標識根に着手する。h=u二乗,t=u+u逆,n=u二乗+一+u逆二乗と置くとnil判別式はxi=uマイナスu逆で有理分裂し、二nilは(零,一,マイナスu逆,零)/(零,一,マイナスu,零)となる。元四次係数被覆をP零一点と個別P単元三次へ正確に分離し、三次商上の元関係・二平面対合・実ノルムからAS十分性を進める。T一/n零は第124版、T二/n一は既証全閉分類へ戻す。まず第111版の実係数表または元二conicをこのu表示で引き戻し、帰約後の係数次数百を保って三次因子と元Pを検証する。L零の元全source網羅性、他対角十分開の補集合、P零認識、他形式と全半単純/単冪接合も保持する。

## 第125版：L零曲線の全構成個別P単元点のAS十分性と全同型

L零曲線n=Tマイナス一の残二標識を、元主Pf一次因子の非零chartで自由三次商へ正確に分離し、構成個別P単元点の全閉Koszul AS十分性を完成した。三次式はTだけの係数で、元conicの終結式・十五Q・十五Schur八次PfとP逆元を厳密に確認した。両nil各二chartの全二十八元rankノルムと正Bezoutにより許容域内の全例外を除去し、T二も直接含む。構成点数/各符号同型類数はT一で六/一、T二または十一T三乗+二T二乗マイナス十三Tマイナス八零で六/三、他で八/四。全AutGm・非自明単冪なし。L零の元全source網羅性・P零認識・他域/形式・全AS4は未完。
次はL零曲線の元主Pf単元候補網羅性を進める。元十五Q/495PfのQQ[t]一変数源から三PLの正所属を先に調べ、三Lを未証明のまま課さない。条件付九変数の主Pf一次像八生成・全二次border閉包を、n八/t三の固定QQ証明から新しい定数pivot/小さい一変数系へ持ち上げ、幾何学的一般域の長さ上界八を目標にする。元三次商二枝とh一二次枝の八構成AS点で上界を埋め、実分母/閉例外を保存する。旧関数体std三停止を反復しない。T一/n零・T二/n一の元全閉定理とn八/t三閉fiberは既証として接合する。難航時はM零の残標識をt=h+h逆で有理化し、同じ一次Pfchart/三次ノルム法を適用する。他対角補集合・P零認識・他形式と全半単純/単冪接合も保持する。

## 第126版：M零曲線の全構成単元AS分類と全対角構成ASの一様Aut

M零曲線(n一差)二乗=Tの残二標識を、r=nマイナス一・t=±r・r=h+h逆の元一次Pfchartから自由三次商へ正確に分離し、全構成個別P単元点の全閉Koszul AS十分性を完成した。元十五Q/十五Schur Pf・実P逆元と全二十八rankノルム、両nil二正Bezoutで全閉値を被覆した。構成点数/各中山符号同型類数はrマイナス一で六/一、r二乗+二rマイナス一・五r六和・二十七r四乗+百三十四r三乗+二百十一r二乗+八十八rマイナス二十四の支持で八/四、他で十/五。さらに全対角構成被覆のP単元AS点では、反射固定集合の元Pf零から一様に全AutGm・非自明単冪なしと確定した。元全候補網羅性・P零認識・他域/形式・全AS4は未完。
次は同じL零/M零に現れる有理P零点を実際に判定する。L零ではh=u二乗,t=u+u逆,S=マイナスu逆,F一,U=(二u四乗+u二乗マイナス一)/(二u五乗)、M零ではh=u,t=u+u逆,n=t+一,Sマイナス一,F一,U=(u二乗+二uマイナス一)/(二u二乗)である。元全十二次交代核のrankと対称射影rankから交換子次元を求め、P零で従来の最初の六列を関係基底に固定しない。全平坦化から実際の独立六二次関係を選び、正な非可換borderで目標Hilbertの三次/四次を検査する。不一致なら全閉排除の正minorへ、一致なら既証c一/二/三の認識・全AS定理へ接続する。P零だけでNONASとしない。L/Mの元全source網羅性、百万productで止まったJ縮約、他対角補集合・他形式と全半単純/単冪接合も保持し、同じ停止法を反復しない。

## 第127版：h一全構成零点排除とL/M/n零構成AS必要十分条件

全対角h一構成被覆で対象AS iff 個別主Pf単元を全閉完成した。L零/M零の有理零点とL零h一正κ枝は元全中間rank上界四で排除。G零h一零点では元六実関係の三次源に次数八の六独立多項式核を正確に構成し、元全128行三次源の全閉rank上界42からA三次元少なくとも22となるため対象値20を排除した。元Pf三因子/resultantとG零theta零の単元一次conicにより全h一零点を被覆した。flat四次−単元三次および実S三でL零/M零/n零の全構成被覆もAS iff P単元へ完成。従来の点数/全同型/AutGmを全構成対象へ拡張した。零schemeのCartier/純一次元性から残る構成零候補はH零の一般残標識成分へ帰着できる。元全網羅性・構成外零点・他域/形式・全AS4は未完。
次は残る構成P零のH零成分を実際に判定する。n=マイナス(z四乗+一)/(z二乗+一),t=z(z二乗+三)/(z二乗+一)の正規化を使い、残標識hはh二乗+(一マイナスn)h+一=零、判別式はz二乗(T四差)となる。元二conicの四次商でP乗法のrank一零核から一般P零点の実頂を作り、全Pを逆にしない。全中間rankと実六関係の三次sourceを調べ、rank42以下なら新Cartier閉包補題で全閉H零へ延長し全構成P零を排除する。rank44の正証拠が出たらASと推測せず既証c一/二/三認識へ進む。hとh逆は実Jで交換されるので、二次体上の候補をJ固有基底/Hilbert90でQQ(i)(z)へ降下できるかも調べ、G零と同じ正多項式核法を旧100次数/二百万cell内で使う。元全候補網羅性・他標識P単元十分性・他形式/全半単純接合も保持し、旧百万product停止のL零J源やRF次数停止を反復しない。

## 第128版：全対角構成被覆の主Pf零点の全閉対象AS排除

残るH零の一般元零点も、三元conicの九行核・二つの実生成元/Hilbert90降下・四普遍+二追加シジジーで三次rank42以下と証明した。Hと標識二重被覆の幾何学的既約性、正規化逆、一般元零点の一意網羅を厳密に確認し、前版Cartier/純一次元閉包から全対角構成十二次被覆の全幾何学的P零点を対象ASから排除した。従って全構成対象ASは個別P単元・交換子次元零で、全AutGm・非自明単冪なし。一方、全構成P単元点のAS十分性は既証域以外で未完であり、P単元との同値を被覆全体には主張しない。元全候補網羅性・構成外零点・他形式と全AS4も未完。
次はH零上の残二標識の個別P単元AS十分性を進める。元二conicのJacobianと既知P零点の局所長を先に正確に求め、残P単元係数商の実次数を確認する（一律に三次と仮定しない）。元四次商のP全逆数を用いず、零の局所因子/冪等元を分離して残商を作り、既知の二つの実J/Hilbert90降下とnil平面を残商へ戻す。全核積・四平面コロン・二対合の実ノルムを小さい係数商上で調べ、正Bezout/既証L/M/n零交点で全閉十分性を目標にする。H零の一般P零排除は完成したので同じ次数八探索やその名前替えを反復しない。残標識の他のP単元開外、元L/M等の全source網羅性、構成外零点と他形式/全半単純接合も保持する。

## 第129版：H零の全構成点の対象AS判定と残三次被覆の全閉十分性

H零の残二標識も、平面全体の二つの実生成元降下と元二conicの正Macaulay恒等式で全閉四次被覆へ戻し、既知P零断面の局所長一をn零以外で証明した。残有限flat三次に対する八chart・全六十四実ノルムと両nilの正Bezoutで全閉P単元AS十分性を完成し、既証n零と全構成P零排除へ接続した。従ってH零の全構成点も対象AS iff 個別P単元、全AutGm・非自明単冪なし。元候補全網羅性・残標識の他の十分開外・構成外零点・他形式と全AS4は未完。
次はG零上の残二標識の個別P単元AS十分性を進める。正しい既存正規化はn=(r二乗+一)/(二r),T=(rマイナス三)二乗/二であり、Tの分母へrを加えない。q二乗=二,t=(rマイナス三)/q,xi二乗=(r二乗マイナス六r+一)/二,h=(nマイナス一+(r+一)xi/(qr))/二を使う。Jとxi共役で標識平面全体をQQ(i,q)(r)へ、q共役と実t符号変換/第二Hilbert90でQQ(i)(r)へ降下し、小さい元二conicと四次自由商、二nil親平面を得る。LMH交点は既証L/M/H全閉定理へ接続し、その外の全四P単元商で四平面・二対合ノルムの全閉十分性を目標にする。H零の全閉十分性と零排除は完成したので同じ探索を反復しない。元L/M等のsource網羅性、他対角補集合・構成外零点と他形式/全半単純接合も保持する。

## 第130版：G零の全構成点の対象AS判定と射影逆座標を含む全閉四次証明

G零の残二標識を、rの正しい正規化と平面/テンソル全体の二実生成元降下によりQQ(i)(r)の四次商へ戻した。元二conicの二実Macaulay minorの正Bezoutはgcd一で、両nilの四平面・二対合と実六関係独立性を全成分で確認した。原始関係とは別に射影座標Y一の第九ノルムとY零=kY一を追加し、元四次被覆との全閉同型も保証した。四chart全三十六ノルムと両側の正Bezoutの共通十一支持を、既証L/M/H交点へ全て戻し、G零の全構成対象AS iff 個別P単元を完成。全AutGm・非自明単冪なし。残標識の二係数十分開外・元候補全網羅性・構成外零点・他形式と全AS4は未完。
次は残二標識の二係数全P単元十分性を進める。B=QQ(i)(h,u),n=h+一+h逆,t=u+u逆,xi=uマイナスu逆で両nilを有理化し、元二conicの第二式がUに一次であることから自由四次商を小さい係数で直接作る。基底はh(h二乗マイナス一)u(u四乗マイナス一)非零、LMH非零なら全四P単元であり、この域だけでPを反転してよい。nilは(零,一,マイナスu逆,零)/(零,一,マイナスu,零)、親平面は(一,零,hマイナスn,u/h)/(一,零,hマイナスn,一/(uh))。元C零六行ブロックのスカラーPf逆からR正規化=マイナスC零逆×FC先六列を調べ、対称射影を元U六基底へ正確に固定して余分な関係基底minorを減らす。全返却座標は旧二係数次数百、スカラー式/零検証/ノルムは千六百・各段120秒/全600秒/十万項/百万積を保つ。この小さい四次商で実四平面と対合ノルムを展開し、二係数共同零集合の曲線/有限例外を厳密に縮め、既証L/M/G/H/n零全閉定理へ接続する。二変数のgcd一を単位イデアルと取り違えない。元source網羅性・構成外零点・他形式も保持し、同じ107/102/101停止法は反復しない。

## 第131版：残二標識の二対合障害を高々六百二十四係数対へ帰着

残二標識の二係数面で元四平面の全核包含を混合自由四次代数へ戻し、二対合の未保証集合を明示有限集合Zへ縮めた。実乗法表・元テンソル・汎関数の全最終極はh零/±一/u零と明示二曲線E/Fだけである。二実四次QQノルムの残因子B四/B二十二と正Bezout恒等式の七十八次係数式により、chart内の例外は高々624係数対となる。Gaussian共役転置が同じ閉点で逆側の完全対合を与えることも証明した。nil/四平面の全閉階数下界、有限ZとE/F境界、元候補網羅性・他形式・全AS4は未完で、対合からAS性を先取りしない。
次は残二標識のnil階数三と四平面階数五の全閉下界を進める。既に新WIPでraw nil/余核/a/canonicalノルムと、a/a零の実座標15/20を確認した。secondaryの二つの120秒停止は同じ計算を反復せず、行列の行/列原始化と24項多項式行列式へ変更して約56秒で正ノルムを得た。新実ノルムの支持を全最終分母と合わせ、内在的K=w(v,-,-,e)の二minorと双対性から不要なbasis因子を除く。二対合の有限Zは元row零とrow一+row三の追加汎関数でも調べ、有限自由係数代数の正minorで消せるか検証する。実境界E/F、既証L/M/G/H/n零全閉との接合、元source網羅性・構成外零点・他形式・全半単純/単冪接合を保持。上限と全229検証を維持し、二変数gcdだけで被覆を結論しない。

## 第132版：残二標識の実係数チャート全域で二完全対合を完成

追加の元汎関数をrow零とrow一+row三から作り、元全核積と実四次QQノルムを新検証した。前版の高々624対を、v=u二乗と七十八次h式の有限自由312次代数へ戻し、B二十二/第三因子の二乗法行列の正な有理312minorで全て被覆した。実行列の全97344成分を有理数で再構成し、全分母が千九で非零、minorは法千九で79・行分母除去後765と確認。したがって実係数chart全域で二完全対合義務は完了した。nil/四平面階数の全閉下界、E/F境界、元候補網羅性・他形式と全AS4は未完で、対合からAS性を先取りしない。
次は実係数chart内のnil階数三と四平面階数五を閉じる。新WIPで原始化前汎関数scalar=一/(h六乗u五乗E)、nil実三minor/旧lambda=u六乗/[h六乗(h一和)(h一差)二乗EF]を厳密確認。a/a零の実座標は15/20、元内在Kの左核と反対nil/親の全核積は17.604秒で確認した。secondary行対零/二の行列行列原始化ノルムも53.212秒で通り、旧零/一の追加J因子を除ける。二完全対合は全chartで完成したので同じ有限例外探索は反復しない。次はK転置の実小余因子から低い原始aを作り、不要なa零/B四/basis因子を消して全閉階数の十分開を広げる。E/F実境界とnilpivot零、既証L/M/G/H/n零、元候補網羅性・他形式・全半単純/単冪接合を保持する。旧230検証と全計算上限を維持。

## 第133版：対角構成族の未判定AS係数を明示有限集合へ帰着

元射影四次被覆で主Pfが零でない三次sectionであることを使い、nil三minor/P・生対合det/P二乗・正規化余核secondary minor/P二乗を大域正則関数として扱った。全実ノルムの厳密因子で旧E/F境界が相殺し、両nilノルムA四十六とu逆以外では全閉Koszul AS十分性が成立する。実Jのh逆作用と双次数92/96の反射二式の互いに素性から、対角構成族の未判定AS係数は明示有限集合、高々17664対へ縮まった。その外で全構成点は対象AS iff 個別P単元、全AutGm・非自明単冪なし。有限点を非ASと断定せず、元全候補網羅性・他形式と全AS4は未完。
次は明示有限残余Eを実際に解消する。元Rが射影S/F/Uに一次なので全20nil三minorとPは十個の三次係数へ戻せる。新WIPでは20minorの有限rank七、P追加も七、元二conicの六倍を加えるとrank十。七minorだけによるPの全十係数の正恒等式を0.951秒で確認したが、最終重みの極にh二乗+h u二乗+u二乗、h三乗+u二乗と新双次数六/八因子を残すため全閉nil三階数とはしない。次は七列の別basisか全20列の低次数正module表示で不要な分母を除く。Pをnilminorイデアルへ正に戻せれば残余のnil階数を処理し、内在K_aの実2minor/P二乗で旧annpivotの零にも四平面階数を延長する。有限Eは非AS点数/同型類数ではない。元候補の全閉網羅性・他形式・全半単純/単冪接合も保持し、旧231必要検証と全計算上限を維持。

## 第134版：量子親平面から対角構成族の全閉AS判定を完成

元全六二次座標で両nilのve=i evを証明し、反対称Frobenius対合の非零共通radicalと完全対合から左右nil階数三を全閉で導く新補題を得た。元WのGaussian二対交換、Kbar=マイナスi K転置、生a=barxとsecondaryKa=i barLから四平面の階数二と全次数コロン周期も得る。したがって選択nilノルムA四十六の条件が不要となり、旧有限17664集合も全て解消。全許容nマイナス一/三以外・t(t二乗マイナス四)非零で、全構成K十二の対象AS判定は個別P単元と必要十分になった。全AS点Koszul、全次数付き同型判定・全AutGm・非自明単冪なし。元全候補網羅性・対角面外・他形式と全AS4は未完。
次は元P単元AS候補の構成K十二への全閉網羅性を進める。構成AS十分性・旧有限17664点・nilの多項式weight探索は完成/不要なので再起動しない。具体的には元delta1132/delta471/beta330が単元のsource上で、必要代数Aの有限flat二十四次と構成商Cのflat十二次を使い、I=ker(A→C)は基底torsionfreeで一般IがP冪零だからP十二乗I=零、従ってAのP局所化=CのP局所化という弱い局所化補題を証明する。全schemeのCRT直積分解を要求せず、旧網羅開のD=(T四差)LMGHという余分な条件を落とせるか、元sourceの仮定と射影境界を照合する。L/M/G/H上の適切な種点で元三minorを新評価して拡張が実質的か調べる。その後は三rank minorの共通零と、既知n零/T二の余分必要点のような非AS成分を元三次rankで処理する。元P零の構成外点・対角面外・他形式・全半単純/単冪接合も保持し、全232必要検証を維持。

## 第135版：主Pf局所化で元候補網羅開をG/H零点へ拡張

有限torsionfreeな必要代数Aと構成商Cの核Iについて、一般のP局所化が零ならCayleyHamiltonと基底torsionfree性からP十二乗Iが零、従ってAのP局所化=CのP局所化と証明した。元三rank minorだけで得る有限flat二十四次/構成flat十二次へ適用し、旧網羅開のLMGH可逆を除去した。H零の有理点とG零の適切な二次体点で元1132/471/330minorを新生成し全単元と確認、旧開より実質的に広い。新rank開では元P単元候補schemeが構成P単元部分に正確に一致し、全AS判定・全同型・AutGm・非自明単冪なしへ接続した。三rank minorの外、構成外P零・他形式と全AS4は未完。
次は新網羅開の外の元L零/M零を具体的に進める。L零はn=t二乗マイナス一、M零はn=一±tで有理一変数へ制限できる。n八/t三とn四/t三で元before三Lの全有限rankは1122/1127、Q四次rank915、Pf商rank207/212であり、全三PL標的は有限degree四列空間に入る。これは標数零の上界/正所属とはしない。次はsourceQによる小商または曲線上の正表現から三L必要性を証明し、三L後の全Pf候補と射影境界のP単元部分を構成族または新AS族へ分類する。全L/M特殊値、三minor開の他の補集合、構成外P零・対角面外・他形式/半単純接合も保持。構成AS十分性/旧有限17664点/旧nilweight探索は完了または不要なので再起動せず、全233必要検証と既存上限を維持する。

## 第136版：L零とM正成分の条件付き正規冪零分岐を正恒等式で排除

L零とMの正成分で、元三一次式を仮定した全元候補の正規冪零分岐を非空な明示開で排除した。構成点への代入ではなく、三一次式と元テンソルの冪零交代対合零の六行線形核から自由六座標へ戻し、全六つの主Pfと座標の積を元十五二次式と十五Pfの正イデアルへ表した。実分母と全pivotノルムを含む開の次数は二〇一五/一四〇四、相反積の次数は四〇〇九/二七九五で、両冪零と両中山符号へ適用できる。三一次式の全L/M必要性、明示有限例外と全元網羅性は未証明として保持し、全AS4未完。
次は三一次式を課さない元L/M正規冪零分岐を、実Jとnil根交換を使ってQQ(t)へ降下させる。Jはa/dとb/cを交換し、u逆と両nilを交換するので、xi二乗=T四差、J正固有五方向とxi倍の負固有七方向、および生成元のJ固有基底から全元テンソルを有理降下できるか検査する。現行QQ(u)九変数系はnative次数二十/十一だが、三次十七行bulkは120秒、逐次正S対はscalar1600次数で停止したため同じ方法/上限引上げでは再起動しない。降下後の小さい元Q/Pfと主Pfを全係数で検証してから正所属へ進む。並行して元三PL必要性はなお主課題であり、normalnil条件や三Lを全ASに仮定しない。三rankminor開の他の補集合、構成外P零・対角面外・他形式と全半単純/単冪接合を保持する。全234必要検証と既存計算上限を維持。

## 第137版：元L/M/n一の正規冪零分岐を全閉排除し追加必要点をHilbertで排除

元三一次式を一切課さず、L零・M零の両成分・n一の全許容閉値で、元主Pf単元対象ASの二冪零対合が共に階数二、従って両nilが非正規であると証明した。実Jと二次根の生成元/十二位相同時降下、七つのPf=主Pf×一次式、五一次帰結の四位相核、六正二項式と一Pfによる主Pf二乗零還元を使った。最終実分母は次数七/六/五の明示積だけで、n零既証とn一・MのT二特殊点で全閉被覆を完成した。後者には元全式を満たす三L外の二必要点が実在し、数体全成分の非可換borderでA二/三/四次元10/20/37と確認して対象値35から排除した。原非正規nil枝・三L必要性・全元網羅と全AS4は未完。
次は元normalnilの同じ構造をn/t二係数面へ広げる。実Jの五/七固有枠とxi二乗=T四差から全テンソルをQQ(i)(n,t)へ降下させ、五Pf一次帰結と四位相正還元がn依存で成り立つか検査する。主Pf単元normalnil源がT二上の余分必要点だけへ帰着できれば、QQ(zeta八)(n)の実六関係のOre表示または追加syzygyから四次Hilbert不一致を全閉証明する。基底固有枠の追加因子は既証n零/n一/L/Mへ戻すか実minorの別basisで被覆し、無断で一般値へ限定しない。元L/Mの非正規nil枝とAS三PL必要性は引き続き主課題であり、内在的二radical平面からの認識または元Q/Pfの正所属で進める。第137版でL/M/n一normalnilは完了したので旧QQ(u)std・十七行bulk・逐次1600停止の反復へ戻らない。構成外P零・他形式と全半単純/単冪接合、全235必要検証と計算上限を保持。

## 第138版：全対角元主Pf単元ASの正規冪零分岐を一様Ore表示で排除

三Lや構成族への所属を仮定せず、nマイナス一/三以外・t(T四差)非零の全対角元主Pf単元対象ASで両冪零対合のrank二と両nil非正規性を証明した。二係数全テンソルJ降下と五Pf一次帰結・四位相正恒等式の全極はn零/±一/t零/±二/T二だけ。残るT二の余分必要点族は、n非依存の三生成元基底とsigma=i恒等・実skew導分のOre拡大であり、全六十元関係射影零と実Pノルムにより全閉nでこの表示を正当化した。固定基底の二/三/四次元6/10/17から候補A四次元37を全閉排除し、n零/n一既証で全対角面を接合した。元ASの両radical二平面が全域で内在的に定まる。左右nilrank/量子親比率・三L必要性・全網羅と全AS4は未完。
次は全元ASで定まった二radical平面を使い、nil親比率による元候補atlasへ進む。まず対称積の微分がV/kv上単射であることを元U六枠から全閉証明し、左右nil乗法rankは二/三で同時二は不可、両三ならradicalのeに対しve=q ev、混合rankなら片側積零と証明する。対称積非零によりqマイナス一を除き、有限scalar kappaでve-ev=kappa(ve+ev)と一様表示できる。構成族はkappa=iだが、これを元全ASへ仮定せず、元十二位相Cの線形条件C*g(v,e,kappa)=零と元Pf/P単元を解いてkappa≠iやe境界を検証する。必要なら新AS族も許し、三L必要性/全元網羅へ接続する。normalnil分岐自体は全対角で完成したため旧QQ(u)停止やT二Hilbert探索を反復しない。構成外P零・対角面外・他形式と全半単純/単冪接合、全236必要検証と既存上限を保持。

## 第139版：元全ASの内在親比率と左右nil階数の三分岐を全閉認識

全対角元主Pf単元対象ASの内在radical二平面から、一意の親比率kappaをve差ev=kappa倍のve和evとして定義した。元対称積微分の核はkvだけで、実三minorがu差u逆の単元と全閉証明した。左右nil階数は二/三で同時二はなく、kappaマイナス一で二/三、一で三/二、他で三/三と認識できる。二nil比率の非順序対は次数付き同型の不変量になる。親e射影二平面の三chartと二nil根、元C*gの十二一次条件による有限幾何点atlasで全元ASを被覆した。構成族のkappa=iを全ASへ仮定せず、比率許容条件・三L必要性・全候補網羅・全AS4は未完。
次は内在親比率の実際の許容条件を解く。有限1009の三親位置ではkappa一般値の線形親核が四変数、Q二次rank九of十で、その一個の二次moment核はrank一、対応点のPは零だった。一方kappaマイナスiでは親核上P恒等零、kappa=iでは六〜七変数である。これは有限guideだけなので全閉主張へ昇格させない。実J降下の全十二相Cとnil v=(零,t二差,零,一)を使い、e三を零として三射影chartに分け、まずkappa≠±iの八行親核を既存native上限内で原始化/小minorから解く。四変数Qの九rank正変換とP三次零所属を実際に検証し、最終分母零は別basisと退化親位置で被覆する。kappaマイナスiのP恒等零、kappa=iの親e標識認識も別に進め、混合nilrankや新AS族を証明前に排除しない。元三L/全網羅、構成外P零・対角面外・他形式と全半単純/単冪接合を保持し、全237必要検証と既存上限を維持する。

## 第140版：反対親比率の元incidence非空開集合を主Pf零でAS排除

内在親比率kappaマイナスiの明示非空incidence開集合で、元親関係の全候補の主Pfが零と証明した。実対称側十二係数へ元全位相を組み直し、親ベクトルに一次の六syzygyと元四百三十二零係数を構成した。実五minorと七minorの単元域では親核はこの像に一致し、元二百十六係数の対称ブロックradical恒等式から主Pf零が従う。反射した元十五Qの全千百七十係数正変換も厳密に確認し、偶奇分離の根拠を明示した。小minor零・追加R零・他親射影chartと他比率は残り、元全網羅と全AS4は未完。
次は反対親比率の小minor零を閉じる。N=対称C倍Sの元親行moduleは有限1009で三次元の残余を持ち、NとbNとcNを二次e倍の元親式に対して閉じる小54係数系は120秒段階上限で停止した。同一再実行はせず、低項pivotと原始多項式moduleへ切り替える。成功すれば三次長さ支持の親位置へ主Pf単元候補を帰着し、その三親位置の元全核と主Pf零を調べる。これは計算未完のguideであり全閉比率排除へ昇格しない。一般kappa≠±iでは元親核四次元を厳密に作れたが、一つの別自由座標は十万項停止した。元C係数枠の親moduleで、e三次八syzygyが四核を張る有限guideを使い、五変数大分母を避けた正核・Qrank九/P零所属へ進む。一般比率、R零、親境界三chart、元三Lと全候補網羅、構成外P零・対角面外・他形式・全半単純接合と全AS4は保持する。全238必要検証を維持し、固定gold/helperは編集しない。

## 第141版：反対親比率の全主Pf単元候補を親chartの三位置へ認識

反対親比率kappaマイナスiについて、e零単元chartかつn和t差一単元域の全元主Pf単元候補の親位置を、明示一次因子と二次因子の相異なる三位置へ認識した。元N=対称C倍Sの正の小moduleの全1440係数を検証し、三成分非零と可換三行列の特性多項式からbの二次表示とcの三次式を導いた。前版の追加Rや小minorの非零仮定は不要。両支持の元六位相親核も厳密構成したが、そこで実Pは恒等零ではない。従って三位置のQ/Pfを解く必要があり、全反対比率排除・元全網羅・全AS4は未完。
次は三親位置の元二次必要式から実P零を正に導く。線形/二次支持の六位相核から元Q十五をJ降下で新生成済み、反射閉性による偶奇必要性を保持した。proper有限1009の三支持点ではQ三次rank49でPがそのspanに入ったが、有限観察だけではAS排除にしない。現在、元Qの原始化と小15行の正二次枠、必要なら少数の三次剰余を使いP所属を厳密に作っている。成功後は全実分母を因数分解して閉極を別枠で被覆し、e零境界とn和t差一零を別射影chartで認識する。一般比率のe三次八syzygy/四核、元三Lと全候補網羅、構成外P零・対角面外・他形式・全半単純接合と全AS4も維持する。旧54左順Cramerの120秒停止は小pivot法で解消済み。全239必要検証を維持し固定gold/helperは編集しない。

## 第142版：反対親比率の全射影親を三位置と一点へ被覆

反対親比率kappaマイナスiについて、nが零と一を除く対象域の全射影親位置を、全基底上の有限etale三位置と一点へ幾何学的に被覆した。第二親chartの正module、二chartの全係数貼合せ、n和t差一とn差t差一の基底開被覆を厳密証明した。残る二つの基底/親境界では、元親式とb倍から対称C倍Sの正零恒等式を作り、全閉bでAS排除した。従来の追加R、小minor零、親射影境界とn和t差一零の穴を閉じた。四位置での元Q/PfとAS認識は未完であり、元全網羅と全AS4も未完。
次は四位置の元Q/Pfと主Pf単元AS候補を処理する。一次支持でPの正三次所属と元56係数再乗算は厳密成功したが、最終分母に双次数50/104の大因子が残るため全閉排除にしない。二次支持では元最初8QだけのJ偶奇sourceを、v/e整列テンソルの実係数射影による六位相枠で29.721秒生成した。有限guideでQ2rank10/Q3rank48/P所属、実小10行Q2枠23.018秒まで進んだが正再乗算段階で120秒停止した。単一標的Pだけの48小係数系へ切り替え、元56係数の直接再乗算で正所属を検証する。複素係数枠の旧10行計算と整数再乗算は120秒停止して保存済み、同一再実行せず実係数枠と段階保存で進める。新しい残一点e=(零,一,零,零)の元親sourceも厳密生成済みで、一般rank六の有限guideから実六位相核/Qを作る。n零/一、他比率、元三Lと全候補網羅、構成外P零・対角面外・他形式と全半単純接合/全AS4を保持し、全240必要検証と既存上限を維持する。

## 第143版：残る親一点を他方nil対合零から全閉AS排除

反対親比率kappaマイナスiの残る親一点を、元全閉対象域でAS排除した。実六minorが常に単元で元親核六位相を全閉被覆し、二本のSchur Pf=P倍一次式から分母なし四位相核へ正に帰着した。実Pと三本の元二次必要式が唯一の射影位相を強制し、その実テンソルは他方nilの対合全16成分が零となる。既証明の全対角元AS nil対合非零定理に矛盾し、元三Lや構成族を仮定せず排除できた。前版の四親位置atlasは対象ASに対し有限etale三位置だけへ縮小。残三位置、他比率、元全網羅と全AS4は未完。
次は残る有限etale三親位置の元Q/Pfを処理し、kappaマイナスiの全閉AS排除または新AS候補の認識を完成させる。一次支持ではPの元Q三次正所属と元56係数再乗算が厳密成功したが、実最終分母に双次数50/104の大因子が残り全閉排除は未証明。二次支持は親整列実係数六位相/元最初8Qで小10行Q2枠を23秒構成したが正再乗算が120秒停止し、単一P48係数Gaussも120秒停止した。同一再実行せず、分母を毎成分正規化する全消去から、共通因子を行ごとに除く原始前進三角化・単一後退・元56係数整数再乗算へ切り替える。一次支持の全15SchurとP一次倍の有限span交差は零で、B点同様の一次帰着を未証明に仮定しない。n零/一、他比率、元三Lと全候補網羅、構成外P零・対角面外・他形式と全半単純接合/全AS4を保持。全241必要検証を維持し、固定gold/helperは編集しない。

## 第144版：反対親三位置の全閉線形sourceを正則標識GLと六位相へ一様化

残る反対親三位置を、冪零根t=u和u逆と標識(h差一)(h二乗差(n差一)h和一)=零で全閉認識した。元双対親は(hu,零,差h二乗u差h逆u逆,一)、両nilと親/aの実双対GL行列式はu差u逆で、実生成元像の列逆も厳密構成した。両標識成分で正則な共通六tensor係数射影と再構成により元親線形核を全閉六位相表示した。実小minorの残る三曲線も四つの有理一変数表示、八実圧縮6detのGaussianノルムとQQ正Bezoutで閉じ、追加の曲線除外は残さない。元八Qも偶奇に増やさず新生成した。三位置上の全閉P所属/AS認識、他比率、元全網羅と全AS4は未完。
次はこの全閉一様六位相sourceの残るQ/Pfを処理する。冪零根/標識を有理化して元Qを分離せず使うことで、両成分のP正三次所属を元56整数係数で厳密に得た。八Qだけの大きい分母を固定せず、全十五Qと位相順序(零,三,五,二,一,四)で42項の疎な正二次枠を作ると、Pは18段で零へ割れ、新生成2.367/5.109秒・独立元56係数再乗算0.412/1.089秒となった。ただし実最終分母には非単元曲線が残るので全閉排除へ昇格しない。一次成分の極はL=n和一差t二乗、A=(n差一)t二乗差2n、K=(n差一)t二乗和(n差五)(n和一)。二次成分はhu±一、hu二乗差一、h三乗u二乗差一と二つの低次数因子で、完全式はWIPに保存済み。各極の元Q二次/三次階数をproper有限点でguide確認中。偽のleading極には別位相順序の正恒等式を作り、真の階数退化は一変数/小拡大体上の元全条件で処理する。n零/一、他比率、元三L/全網羅、構成外P零・対角面外・他形式と全半単純接合/全AS4は保持。全242必要検証と既存上限を維持し、固定gold/helperは編集しない。

## 第145版：反対親比率の元AS支持を二つの明示曲線へ全閉縮小

全閉六位相source上で元十五Qから主Pfの正三次恒等式を両標識成分に構成し、実最終分母を全因子監査した。六つの有理分母曲線は退化後の元三次係数系・全五十六整数係数再乗算・実生成元Jと一変数の正Bezoutで全閉AS排除した。残四次因子も逆数との差が基底単元となる実恒等式で除去した。従って反対親比率マイナスiを持つ元対象ASの係数支持は、h一上のK=(n差一)t二乗和(n差五)(n和一)零と、二次標識成分上の明示双次数六/六因子B零だけへ縮小した。二曲線のAS点有無、他比率、元全網羅と全AS4は未完。
次は反対親比率の残二曲線K零/B零で元Qと主Pf単元を直接処理する。Kではn二次方程式の判別式t四乗差4t二乗和36を使いQQ(i)(u)の二次体上で退化後十四二次枠または必要な単一三次標的だけを解く。一般恒等式のK極を逆にせず、全五十六係数へ戻し、最終極は実ノルムと一変数の正Bezoutで閉じる。Bは元標識二次方程式とのノルムが六次n/三次t二乗曲線となり、別の小さい位相/三次源か追加の元Pf必要式を選ぶ。有限点のQ三次所属は発見guideだけ。六有理曲線の排除や旧単一Gauss停止法を反復しない。n零/一、他比率、元三L/全網羅、構成外P零・対角面外・他形式と全半単純接合/全AS4を保持。全243必要検証と既存上限を維持し、固定gold/helperは編集しない。

## 第146版：反対親比率の一次標識成分を全閉AS排除

反対親の一次標識h一に残ったK曲線を、元全閉対象域でAS排除した。d二乗=t四乗差4t二乗和36、n=(4差t二乗和d)/二の小さい二次体へ元十五Q/Pを戻し、49三次標的系の前進/単一後退から正の主Pf恒等式を得た。元五十六係数の両体成分を整数再乗算し、実最終分母189次と逆数の正Bezout gcd=(u差一)五乗(u和一)五乗(u二乗和一)を厳密証明した。実Jはn/t/dを固定しuを逆数へ移すため、分岐d零も含む全閉排除となる。反対親比率マイナスiの元AS支持は二次標識の明示B曲線一本だけへ縮小。B/他比率/元全網羅と全AS4は未完。
次は反対親比率の最後の二次標識B(h,u)零を元Q/Pで処理する。Bはu二乗の三次式であり、位相x零/x三をu倍に直すと元十五Qの各行とPはu偶奇が単一となる。実係数全体をs=u二乗へ降下し、元分母を全て基底単元として払った多項式源からQQ(i)(h)の三次自由商を作る。三次式leading零は逆数J chartも用い、元全係数の正Pf恒等式と実最終分母/逆数の正Bezoutで全閉排除または候補を認識する。有限点の階数/所属だけを証明にせず、途中の係数内容やleadingを無条件に逆にしない。六有理曲線とKは全閉完了し反復しない。n零/一、他比率、元三L/全網羅、構成外P零・対角面外・他形式と全半単純接合/全AS4を保持。全244必要検証と既存上限を維持し、固定gold/helperは編集しない。

## 第147版：反対親比率マイナスiの元主Pf可逆AS候補を全閉排除

反対親比率マイナスiの残B曲線も全閉AS排除し、宣言した元対角・主Pf可逆対象域nがマイナス一/零/一/三以外かつt(t二乗差四)単元で、この親比率の不存在を完成した。二位相のu倍により元十五Q/Pをs=u二乗へ降下し、基底単元だけを払った多項式源を三次自由商へ戻した。十四正二次枠と二つのcritical三次から主Pfの正恒等式を得て、元五十六係数のB整除と商再乗算を全て確認。実最終h分母と逆数の正Bezout後の有限極も、六次/四次のQQ係数代数の全有理係数と独立元多項式剰余で閉じた。三次leadingや判別式を元閉点結論で逆にせず、元三L/構成族包含も仮定しない。他比率、n零/一、構成外P零と元全網羅/全AS4は未完。
次は内在的親比率の残りkappa異なる±iを元全候補で処理する。旧五係数(n,t,b,c,k)源の一般親核rank八/四位相とproper有限点Q二次rank九・唯一moment点P零はguideとして保持し、主Pf可逆候補の閉必要式を新たに証明する。巨大な五係数基底所属へ戻らず、nil/e/他nil/aに整列した実tensor係数を四位相射影に取り、親射影境界とkappa例外の実minor支持を保つ。まず一つの親chartで元十五QからPの必要な正三次恒等式を最小系で構成し、元全係数と実分母を監査する。kappa+iの場合も構成族への全閉包含は別義務。完了した反対比率や六有理/K/B曲線の再探索を反復しない。n零/一との接合、元三L/全網羅、構成外P零・対角面外・他形式と全半単純接合/全AS4を保持。全245必要検証と既存上限を維持し、固定gold/helperは編集しない。

## 第148版：一般親比率の実階数開を唯一rank四共通核へ認識し主Pf可逆AS排除

一般親比率kappa=i*k,k二乗異なる一の元親incidence一chartで、正則な実nil/e/他nil/a枠と四tensor係数源を構成した。元四十八親式と十六射影を厳密確認し、比率に依存しない共通核[零,零,一,rho],rho=A二乗/(A三乗和A*C*u和u)を抽出して実Cのrank四上界を全百四十四因子分解係数で証明。元十五Q/P全係数の生成と保持した全内容、ghostに沿う位相変換により、二次式をghost二乗以外の九単項式の実十五行九列行列へ戻した。索引付き実九minorと全実rank/分母gateが単元の開では、閉必要射影schemeは唯一の被約共通核sectionでP零、従って元主Pf可逆ASは存在しない。正の随伴行列恒等式で全閉開結論を得て、巨大なminor/cofactor全展開は主張しない。この開はL零/M両枝にも非空。補集合、他親chart、全比率・元網羅/全AS4は未完。
次は一般親の実階数開の補集合を、比率kを多項式変数として扱う小さい核へ戻して処理する。元親M=M零+k*M一は親座標に一次で、五係数有理位相ではなくQQ(i)(n,u,A,C)上の比率多項式minimal basisを構成する。proper有限guideでは比率次数零/一/二の核次元は二/五/九（minimal index零,零,一,二の候補）であり、まずM零/M一の各核を厳密に求め、chain条件から定数二本/一次一本/二次一本を全元係数で照合する。これにより比率依存の再構成分母を減らし、rank九退化と親射影境界の全閉候補を処理する。別guideの親次数三・比率次数二の八syzygyも未証明の代替として保持。直接二次所属の大展開は十万項停止した同じ手法を再試行せず、rankopen外を排除済みにしない。kappa+iの構成源全閉包含、n零/一との接合、構成外P零・他形式・半単純/単冪の全接合と全AS4を保持。全246必要検証と既存上限を維持。

## 第149版：比率多項式の元親全核と親係数開上の全比率rank八六七

元親行列M=M零+k*M一をQQ(i)(n,u,A,C)上の行列束として解き、右多項式核の次数零/零/一/二と左零/零/一/一を厳密構成した。比率に依存しない親係数開Omegaを実分母と六小行列式で定義し、定数旗と三行正則商A一diag(k差一,k差一,k和一)から全閉比率のrank八/六/七を証明した。比率kが±一以外では四列が全核、正一では実固有列二本、負一では一本を加えて全核となる。他の比率例外はこの開にない。元の主Pfは新第四位相の二乗を因子に持ち、旧physical射影のk二乗差2k差一の人工極でも恒等式が保たれる。親Omega外と残る元AS条件は別義務である。
次は比率次数二の新多項式全核から元十五Q/Pを生成し、元主Pf可逆なら第四位相単元であることを用いて、一般比率の残るAS条件を解析する。まず各列の親係数だけの共通scaleを保持した原始多項式源へ戻し、元Qを小さい比率次数四以下で扱う。旧physical源の人工的なk二乗差2k差一の極を正規化で再導入しない。親Omega外は記録した実小行列式と分母の閉境界で、元源被覆を失わない別chart/原始syzygyが必要である。kappa+i構成源の全閉網羅、n零/一との接合、構成外P零・他形式・全半単純/単冪接合と全AS4は未完。旧停止した五係数巨大三角化を同じ条件で反復せず、全247必要検証と既存上限を保持する。

## 第150版：親係数だけの非空開で元ASの全内在比率を正iへ限定

比率に多項式な元全核から、元十五二次式の実係数を有限積和回路として厳密に記録した。第二定数列は既証rank四以下ghostの倍で、ghost二乗係数全十五零を確認。残九単項式の実十五行九列行列で、比率次数十五以下の実九minor二本を取り、三十行Sylvesterの親係数だけのresultant Rを定義した。同じproper親種で実det349非零なのでRは標数零で非零。R単元の親開では随伴恒等式二段から全比率で元Q idealがghost二乗以外の九単項式idealに等しい。非例外比率では全核が被覆され元P単元ASは不存在、反対比率の全閉排除を合わせて、この親開の元対象ASの内在比率は正iに限られる。親閉補集合と正i元源全閉網羅は別義務である。
次は親resultant開の閉補集合と、残る正i比率の元全核を扱う。正iでは149の元kernel六列を全て保持し、既知構成族の親三位置へ元Q/Pから正しく認識できるか調べる。反対比率の位置認識で使った小さい親加群の正恒等式を、符号を仮定で取り替えず元係数から新生成する。一般比率の親閉境界は実source/flag分母とresultantの零集合として残し、未展開resultantの既約分解や全閉除去を主張しない。親射影境界、n零/一接合、構成外P零・他形式・全半単純/単冪接合と全AS4は未完。全248必要検証と既存上限を保持し、旧停止した密な五係数Q/P展開は同じ表示で反復しない。

## 第151版：正i親射影平面の全閉階数降下を三位置へ特定し補集合の六核を完全被覆

正i比率の元親射影平面全体で、階数降下支持が有限etale三位置に正確に一致することを証明した。親D一chartで位置は(A,C)=(一/u,(一差n)/u)と(h/u,差(h和一)/u),h二乗差(n差一)h和一零である。その外では全閉rank六で、親に分母を持たない実tensor六位相が元全核を張る。四十八行の正係数加群から不足三成分のA/C乗法と三次支持、I差BRの全2520係数を再乗算し、補助G(u)の極は実生成元JとA零境界の独立576恒等式で被覆した。射影境界の最後のB点も実六minorと全六核で全閉処理した。三位置は全閉rank五以下、関数体では実rank五/七核を得たが、選択七源の閉極と元AS条件は別義務である。
次は正iの三階数降下位置で元七核の全閉被覆を完成し、余分な方向を元Q/Pfから判定する。一次位置は実七源分母が基底単元だけだが選択五minorにn差二が残るため、その閉値の別minorでrank五を確認する。二次位置はh和u二乗と記録した混合因子が実源の極で、tensor六係数に不足成分一個を加えた正則七源へ変更し、同じ極の反復計算はしない。六位相補集合でも元十五Qと主Pfは別WIPで3.617秒生成済み、有限Q四rank113/十五Pf八追加118/P位相倍追加118はguideだけで未証明。これを必要最小の四次正恒等式へ変え、構成族への元全閉認識へ進める。他比率の150親開外、n零/一、構成外P零・他形式・半単純/単冪全接合と全AS4は未完。全249必要検証と既存上限を保持する。

## 第152版：正i元親線形atlasを全閉六核七核で完成

正i比率の元親線形atlasを、親射影平面の全閉値で完成した。三位置外は151の全六核、三位置上は全七核であり、元行列rankは正確に六/五である。一次位置の旧七源は基底単元だけの分母なので全閉で独立、選択実五minorのn差二零点をn二専用の別実五minorで補った。二次位置では実tensor六係数と不足射影第零成分を七位相に取り、実十二augdetが基底単元だけであることと元84零係数/49射影単位係数を確認した。旧h和u二乗と混合因子の極は除かれ、原始元全核が全閉で覆われる。線形被覆の完成を元Q/PfやAS分類の完成へ読み替えない。
次は元の三一次式L零/一/二を完成した七源へ正確に戻し、主Pf倍P*Lを元8Pfの正表示にする。七源の元十五Q/主Pf/十五Schur8Pf全係数は二次124.579秒/一次36.344秒で直接生成済み。proper二次種h二,u三ではQ四149/十五SchurPf追加159にP各位相倍やP各Lを加えると160で、これら十五本だけからの所属を仮定しない。元全495Pfの有限rank118には実三LのP倍が含まれ、三L射影rank二、Q四追加を合わせrank176である。Pfだけの選択118基底で得た重みは全118非零なので、同じ巨大な有理関数消去を始めず、位相を実Lへ整列するか必要なPf行を構造的に縮めて正表示する。全十二位相の元一般源ではPf495rank480/P*L追加481だったので、親特殊源の結論を元一般源へ拡張しない。有限検査を標数零所属の証明へ読み替えない。全250必要検証と既存上限を維持し、元AS分類と全AS4の残余を保つ。

## 第153版：元AS双対の二冪零元の可換性と親境界三比率を全閉排除

元主Pf可逆ASの二次双対で、二つの冪零次数一元が可換になる可能性を全閉で排除した。親射影境界B点では、内在比率零/正i/負iの各元親行から実冪零対合係数への短い正線形恒等式を構成し、全48係数を厳密再乗算した。最終分母は基底単元uとう二乗和一だけである。親が二冪零元の張る平面なら、ASの両冪零対合rank二が補二方向の対合を非零に強制するが、各比率でその少なくとも一方が元親行から零となり矛盾する。正iの全六線形源では対合全96係数が恒等零とも直接確認した。正i元ASの親境界は実JによりD一chartへ戻せる。その他の境界比率、元Q/Pf認識と全AS4は未完。
次は正iの六/七全閉源で元三一次式の必要性と構成族への認識へ戻る。七源の実P*L三標的はproper有限点で元全495Pf行空間へ入り、十五SchurPfだけでは足りない。境界B点の大きな二係数Pf恒等式は実際に成功したが追加分母を持つため採用せず、153の短い元親行・冪零対合恒等式へ置き換えた。その過程でnを多項式変数として残し係数体をQQ(u)へ下げる130行の厳密正表示が72.793秒/387429積で成功し、全504n/位相係数を再乗算した。次の七源でも親標識hを多項式/Laurent変数として保持し、行内容を保持した小さいh係数加群へ戻すか、実Lの二方向へ位相を整列して必要なPf行を縮める。同じ二係数巨大Gaussを反復しない。失敗した全比率B点β消滅の推測は使わず、他比率B点の元条件を保持する。全251必要検証、245snapshot通しPASS、新五件と153固定再生PASSを保持。n零/一接合、構成外P零・他形式・全半単純/単冪接合と全AS4は未完。

## 第154版：元親境界B点を全比率でAS排除し二冪零親平面の相異性を証明

元主Pf可逆ASの親境界B点を、内在比率を制限せず全閉係数で排除した。比率に二次の実六列源と自由行への定数射影を構成し、元親行の正恒等式I差BR=L(k)Mによる全576係数で全比率の全核被覆を証明した。両冪零対合の積は元十五二次式のうち六本の比率一次重みで表され、全126比率・位相係数を厳密再乗算した。最終分母は基底単元のみで、初めの有理関数解の混合極は残らない。元ASでは両対合階数二と共有冪零平面が両対合非零を強制するため矛盾する。従って二冪零元の内在親平面は互いに異なり、双方とも二冪零元の張る平面と異なる。他親位置と元全分類は未完。
次は正iの全閉六/七源へ戻り、元三一次式必要性と構成族認識を進める。親境界B点は今回全比率で解決済みなので再度巨大Pf計算をしない。七源では実P*Lの三標的が元全495Pfのproper有限行空間へ入るが、十五SchurPfだけでは不十分。親標識hを多項式/Laurent変数として保持したQQ(u)係数加群、または実Lの二方向へ位相整列した小さい元Pf表示へ進む。旧二係数巨大Gaussを同じ形で反復しない。全252必要検証、245snapshot通しPASSと148〜154新七件の個別固定再生PASSを保持。一般比率の親閉補集合、n零/一接合、構成外P零・他形式・全半単純/単冪接合と全AS4は未完。

## 第155版：元正iASの親を全閉三位置へ認識し七核の非零商方向を対合で検出

正i比率の元主Pf可逆ASの親支持を、全閉で有限エタール三位置に限定した。元全閉六tensor源では冪零対合の全96係数が恒等零であり、既証の元AS対合階数二に矛盾するため三位置の補集合全体を排除する。射影D零境界は実Jと全比率B点排除で接続した。三位置上の全七源では対合が一つの反対称二ブロックに限られ、両七源の全112係数を直接確認した。一次位置の第一位相係数、二次位置の実不足位相係数はいずれも基底単元であり、対合の核は正確に既存六列像となる。従って元ASでは六列像に属さない商成分が非零である。三一次式や構成族包含を前提にしない親位置認識であり、七核の元条件と全AS4は未完。
次は認識済み三親位置の全七源だけで元三一次式必要性と構成族認識を進める。六源補集合は155で全閉AS排除済みなので同じ大Pf標的を解かない。二次位置は実不足第七位相がASで単元、一次位置も実対合を一位相に取り、P単元条件と元全495Pfを使う小さい正表示へ戻す。proper有限検査では第七位相の一/二/三乗倍Lは元Qの二/三/四次空間に入らず、第七位相三乗Lは全Pf追加でも入らない。従ってP*L標的の代わりに単に第七位相倍を使う推測は採らない。P*L三標的は元全495Pfの有限rank118に入るので、親標識hを多項式/Laurentに保つQQ(u)係数加群、または実Lの二方向へ位相整列した小系を厳密に解く。全253必要検証、245snapshot通しと148〜155新八件個別固定再生PASSを保持。他比率の親閉補集合、n零/一接合、構成外P零・他形式・全半単純/単冪接合と全AS4は未完。

## 第156版：元巡回十二位相の全係数被覆と零一係数の境界・親atlas接合

元の巡回行列から非零定数の実五十四小行列式を構成し、全閉n,tで元十二位相源が全空間を覆うと証明した。実際の最終位相変換の行列式もuだけの基底単元であり、旧中間固有位相枠のn零/一退化は最終元源の欠落ではない。これにより全比率B点AS排除と二冪零親平面の相異性を、n零/一を含む全nが負一/三以外へ拡張した。両交互三次積は非零で両二次積は一次独立でもある。n一では元親加群の正表示全2520係数と三位置上の全七核を新しく再生し、全閉正i親atlasと元AS支持三位置を接合した。正i元AS親支持のnが一以外という制限は除かれ、対象はnが負一/零/三以外となる。七核の元三Lと構成族認識、n一の他比率や全AS4は未完。
次は元三一次式と構成族認識へ戻る。正i親三位置と全七源はn一も今回接合済みであり、その係数を再び除外しない。n零の元AS分類は保持し、その補助的親線形atlasを三位置と仮定しない。n零の既存三不足成分は親次数二/三のfinite係数系で一方向不足したが、これは未証明guideである。七源のP*L零候補に用いる元241本Pfは基底単元正規化付きで厳密生成済み、通算405.952秒/717489積、再開WIPに全行を保存。262nativeQQ(u)Gaussは百万積、二係数criticalは四次段120秒、Singularの正しく型付けした一変数lift候補も120秒で停止し、標数零P*L零は未証明。これらを同じ形で反復せず、ASで単元の冪零対合と元ランク六条件を使って中間対合を正則にSchur分解し、必要な元Pf行と標的を縮めるか、別の有界一変数多項式solverと全係数再乗算へ進む。全254必要検証、245snapshot通しPASSと148〜156新九件個別固定再生PASSを保持する。他比率の親閉補集合、n一の他比率、構成外P零・他形式・半単純/単冪全接合と全AS4は未完。

## 第157版：n一の一次親位置で元三一次式を全閉必要化し二閉値をAS排除

n一の正i一次親位置で、元の三一次式が全閉係数上で必要であると証明した。元七源を相反変数tへ厳密降下し、元165本の八次Pfから次数七以下の多項式重みによる正表示を作った。全二標的の210位相係数を再乗算し、追加極をt二乗差二だけへ除去した。その二閉値では元十五Qのxi両成分を保持して四次体u四乗和一へ戻し、元Q/PfとrP差一の正恒等式から冪零対合零を導いた。元ASの対合階数二に矛盾するため二閉値はこの親上でAS排除され、元三L必要性が全閉へ接合する。構成族包含は仮定しない。二次親位置と全AS4は未完。
次はn一の二つの二次親位置h=正負iで元三L必要性と構成族認識を進める。一次親位置は今回全閉で解決したので同じ117有理関数Gaussやt二乗差二の大所属を反復しない。実Jがu逆数とh符号反転を同時に行うことを使い、二次親の和集合をs=i*xi、s二乗和t二乗=四の有理円錐被覆へ降下する候補を調べる。親の実物理e方向をこの被覆でQQ係数にできれば、元C全七源とPfを低次数一変数へ戻し、今回成功した多項式重み/定数QQ解法と元全係数再乗算を用いる。既存全255必要検証と245snapshot通し/148〜157新十件個別再生を保持する。他nと比率の閉補集合、構成外P零・他形式・全AS4は未完。

## 第158版：n一の正i親全三位置で元三一次式の全閉必要性を完成

n一の正i内在親比率を持つ元主Pf可逆ASで、元三一次式が全閉係数上で必要であることを完成した。二次親を円錐の有理被覆へ移し、QQ(r)の元多項式七核と多項式左逆を厳密再生した。元165本Pfから全六実虚P*L成分の総次数27の正多項式恒等式を得て、残る極をt二乗差二だけへ縮小した。その閉値も二つの二次体で対合betaを掛けたP*Lを元Pfの位相一次重みで正表示し、全係数を再乗算した。元ASのPとbetaの非零から三Lが必要となる。元Jの十二位相作用と三Lへの定数単位対合作用も直接確認し、もう一つの二次親へ接合した。前版の一次親と元全閉支持を合わせ、n一正i比率の全親を覆う。構成族包含は仮定しない。
次は一般nの一次親位置(A,C)=(一/u,(一差n)/u)で元三L必要性を進める。元のJ降下双対枠で親はv=(零,t差二,零,一)、e=(一,零,負一/(t和二),二(n差一)/(t二乗差四))となる候補であり、QQ(n,t)の元七源を厳密に相反降下し、nを多項式として保持する。既存のn/u巨大有理Gaussや百万積停止を同じ形で反復せず、t多項式重みと定数QQ係数系、必要ならASで単元の実対合betaを掛けた元Pf五次恒等式へ進む。n一正i比率三Lは今回全閉完了したので再び除外しない。全256必要検証、245snapshot通しと148〜158新十一件個別固定再生を保持する。一般n/他比率の閉補集合、n一他比率、構成族への全認識、構成外P零・他形式・全AS4は未完。

## 第159版：一般一次親位置で元三一次式の全閉必要性を完成

一般nの正i内在比率の一次親位置で、元主Pf可逆ASの元三一次式が全閉係数で必要であることを証明した。全七源をQQ(n,t)へ厳密相反降下し、単元核の外積恒等式で全495元Pfを揃えた。元L二が負L零の半分、Mが三L一和nL零であることを使い、別々の乗数t差二とt二乗差二による正表示を全係数で再生した。残るt二乗が二の二閉値では、二つの単位n列操作で源次数を下げ、実際の冪零対合betaを掛けたP*Mの正表示をn全係数・二次体両係数で証明した。追加n例外は生じず、n一は前版から接合した。構成族への包含も三L条件も仮定しない。
次は一般二次親h二乗差(n差一)h和一が零、(A,C)=(h/u,負(h和一)/u)の元三L必要性へ進む。相反J商のr=((h差一)/(h和一))/((u差一)/(u和一)),s=((u差一)/(u和一))二乗を使うとn=(三和r二乗s)/(一差r二乗s),t=二(一和s)/(一差s)。QQ(r,s)へ実際の元Cと親を降下し、親eの第三成分を一に正規化して一差rsの人工極を避け、QQ(s)[r]の多項式七核と左逆を元全係数で検証する。元三Lの両平方根成分・実虚成分を保持し、元Pfの正表示へ進む。n一の全親と一般一次親は全閉完了したので再び除外しない。全257必要検証、245snapshot通しと148〜159新十二件の個別固定再生を保持。一般二次親・他比率、構成族への全認識、構成外P零・他形式・全AS4は未完。

## 第160版：一般二次親を相反商上の全閉多項式七源と二標的へ帰着

一般二次親の元全七核を相反J商QQ(r,s)上の多項式七源へ全閉で帰着した。r=((h差一)/(h和一))/((u差一)/(u和一)),s=((u差一)/(u和一))二乗により元Cと親条件が実係数へ降り、元全七源との座標変換の二重normがs,s±一,r二乗s差一の単元だけと厳密確認できた。旧最小r次数核のt二乗三退化は四列のG除算で修正し、余分な極を残さない。元L零は(一差y/(rs))E、三L一和nL零はyMとなり、元三L零と二つの多項式一次標的零が全閉で同値である。単位双対枠で実際の冪零対合betaは負512倍の第七位相と基底単元の積なので、元ASで第七位相が非零となる。元495本Pfも元単元核の外積恒等式と直接計算で揃えた。これは構造帰着の完成であり、一般二次親で三L必要性自体は未証明。
次は一般二次親の元主Pfと第七位相が非零で全495Pfが零なら、二つの元一次標的E/Mが零となる含意を証明する。全閉七源と元三Lへの同値は今回完成したので再び源構成へ戻らない。固定s三でr全係数を保持した次数十四の有限系から791未知数を選び、32整数sの定数QQ系を厳密に解いた。最初のs三/二では両標的の全r係数を589828多項式積で再生できたが、全二変数証明ではない。余分な有理分母が大きいため、事前に512点以内・各行列二百万成分以内に制限した素数体有理補間とCRTで候補重みを復元し、元QQ[r,s]の全係数再乗算を必須とする。相反商でt二乗が二の閉集合はs二乗和六s和一であり、必要なら実beta非零を使う正表示へ進む。一般一次親159とn一全親158は全閉完成済み、全258必要検証を保持する。他比率・構成族への全認識・構成外P零・他形式・全AS4は未完。

## 第161版：一般二次親の元三一次式必要性を二つのスカラー閉体以外で証明

一般二次親の元ASに対し、t二乗が二と六t二乗が二十五の二閉体以外の全閉係数で、元三一次式が必要であることを証明した。二つの元一次標的の主Pf倍を全495必要Pfから正表示し、次数125と108の別々のスカラー乗数を得た。数値係数の分母だけを払い、s次数157より大きいstride256の形式的整数Kronecker符号化で元二変数の全係数を厳密再生した。二つの乗数のQQ[s]での実際のBezoutを確認すると、共通非単元因子はs二乗和六s和一とs二乗差九十八s和一だけとなり、103次の余分な根は除去できた。n一の全親と一般一次親は既存の全閉定理から保持する。構成族への包含も元三Lも仮定しない。残る一般二次親の二閉体と全AS4は未完。
次は一般二次親のt二乗が二と六t二乗が二十五を標数零の全閉rで処理する。有限p1009のguideでは前者の元Pf四次rank117へEは入るがMは入らず、beta倍の両PLは元Pf位相一次倍の五次rank342へ入る。後者は元四次rank118へ両PLが入る。QQ[s]/(s二乗和六s和一)とQQ[s]/(s二乗差九十八s和一)でrを多項式として保持し、両体係数を全て保った実QQ表現を使う。N個の体未知数は2N個のQQ未知数となり、四次Hは236次、五次q0は684次で既存二百万行列成分以内。Hでは元495Pfの二つの有限索引基底の和と実基底単元(r*(r二乗s差一)*(r二乗s和一)*(r二乗s和三))十二乗の多項式正表示候補を先に試す。成功候補は必ず元全位相/全r/両体係数で再生する。失敗なら有界の素数体有理補間・大きな整数点のQQ解・整数多項式再乗算へ進む。体ノルムの余分な共役極は、係数体での共通因子の正確な除算と別表示gcdで除く。n一全親158と一般一次親159は全閉完成済みとして保持。全260必要検証、他比率・構成族への全認識・構成外P零・他形式・全AS4 OPENを維持する。

## 第162版：正i内在親の全三位置で元三一次式の全閉必要性を完成

正i内在比率の元主Pf単元ASについて、元三一次式の必要性を全閉係数・全三親位置で完成した。一般二次親に残っていたt二乗が二と六t二乗が二十五の二係数体で、元Pfからの二つずつの正表示を得た。両体係数と元の全位相・r係数を整数多項式で厳密に再生し、乗数の余分な極を正確な単元約数除算と次数を保つ有限体多項式Bezout一による標数零resultant非零で除いた。残るrs一とr一の三特殊化も、実冪零対合betaを掛けた標的を元Pfの位相一次倍で正表示して全462位相・両体係数を再乗算した。既存の一般一次親とn一全親を接合し、構成族への所属を仮定せず元三L必要性を全閉完成した。構成族認識・他比率・全AS4は未完。
次は正i比率の元三L全閉必要性から構成被覆K十二への全閉認識を証明する。一般一次親と二次親の元全七源にE/M零を代入し、元十五Q・P/beta単元から構成の三位相頂平面への包含を導く。有限点のscheme/rankをguideとして、必要な線形帰結をPまたはbetaの正恒等式へ戻し、構成二conicの全閉被覆へ接続する。旧135の1132/471/330追加minorを無条件の全閉認識へ読み替えない。一般nの他内在比率の親閉補集合、n一反対比率、構成外P零、他形式と全AS4 OPENを保持する。

## 第163版：元三L後の構成認識を定数det四十八の二線形式へ全閉帰着

元三L必要性の完成後、一般二次親の元全七源を基底単元pivotで全閉五源へ帰着した。元十二頂位相への逆変換と構成頂平面の親源包含を厳密に再生し、実際の三平面射影QWが恒等三となる全閉splitを得た。構成平面を定める二つの実多項式一次式を抽出し、五座標をw零,w一,w三和三w四,ell,mへ移す変換の行列式が定数四十八、逆も多項式であると証明した。新しい係数・位相minorは逆にせずn一も含む全閉値を覆う。元PfとP/beta単元からell=m零を導く含意自体は未証明であり、全閉認識・全AS4は未完。
次は定数det四十八の適応五源で、元必要PfとP/beta単元から最後の二位相ell=m零を導く正恒等式を証明する。有限p1009r二s四ではP二乗倍が元Schur Pfの位相三次倍の正spanへ入り、P一乗倍は位相次数五まで入らない。適応Cのr列次数6/6/6/5/5を多項式列操作と基底単元D=r二乗s差一の飽和で下げ、必要な二標的の小さい元係数系にする。係数体をQQ(s)にするときの余分なs極を監査し、閉値は現行全閉五源へ戻す。一般一次親の対応認識、他比率、構成外P零、他形式と全AS4 OPENを保持。

## 第164版：六t二乗二十五の元ASを構成頂平面へ全閉認識

六t二乗が二十五の一般二次親で、元主Pf単元ASの頂テンソルが物理標識hの構成頂平面に属することを全閉係数で証明した。元三L全閉必要性と定数det四十八五源から、元十五Qと実Schur Pf十五本を新生成し、二次数体の両埋込みとy両符号を保った正表示で最後の二位相を消した。二つの乗数の共通非単元因子は正確に(r差一)(r差s逆)だけで、その両閉点も実際の非零冪零対合betaを掛けた全126位相恒等式で処理した。n一を認識未証明のまま除かず全閉へ含めた。平面内の二構成conicの必要性とK四への所属は次の未証明命題であり、全AS4は未完。
次はH閉体の構成頂平面内で、元ASが二つのpole-free構成conicを満たすことを証明し、K四所属へ接続する。work/after_threeL_plane_constructed_conic_targets.jsonで実際の元三頂座標から二標的を953積/次数22・27で生成済み、払ったパラメータ分母は基底単元D=r二乗s差一だけ。最後の二適応位相を零にした元Q/Pfを三位相へ制限し、P倍conicを十五Qの位相三次倍と十五Pfの位相一次倍へ正表示する。五次三位相は21係数、源195なので数体r補間系Nは21以下。両epsilonと両K埋込みを保持し、共通極は小さい係数代数の全係数で閉じる。未証明の個別y成分必要性や一般必要schemeの全閉網羅を仮定しない。他スカラーの頂平面認識、一次親、他比率、構成外P零、他形式と全AS4 OPENを保持。

## 第165版：H閉体の元AS全閉四点分類と一般係数の実二次式必要性

六t二乗が二十五の一般二次親で、元主Pf単元ASを物理標識hの構成K四の個別P非零点として全閉分類した。前版の構成頂平面認識後、二つのpole-free構成conicのP倍を元Qと実Schur Pfから正表示し、両符号・両数体埋込み・n一を含め追加極を全て除いた。既証の全閉構成AS十分性・Koszul性・GとJによる全同型・自己同型Gmを適用できる。さらに一般二次親の全閉五源で元Jがy符号反転と一致し、元十五Qの正反射閉性から三十実成分の全閉必要性を証明した。この降下はH限定ではない。一般係数の構成認識と全AS4は未完。
次は一般二次親の三十実必要二次式を全て保持し、定数det四十八五源でP*ellとP*mの正表示をQQ(s)上のr次数付き系から構成する。除いてよいのは実際の基底単元だけである。まず各実成分からr,s,s±一,D,R三の実約数だけを除き、低r次数の独立源と全Pfを使う有限体guideを得る。全r係数を保持した有理s補間・整数Kronecker再乗算へ進み、スカラー極とr一/rs一を別に全閉処理する。H閉体は完了済みとして再開しない。方法が難航すればt二乗二閉体で同じ三十実必要二次式を使い二次体r系を完成する。一次親、他比率、構成外P零、他形式と全AS4 OPENを保持。

## 第166版：t二乗二の元AS二次親を全閉四点分類

t二乗が二の一般二次親で、元主Pf単元ASを物理標識hの構成K四の個別P非零点として全閉分類した。元十五Qの三十実成分必要性を使い、QQ(s)/二次体のr正表示で構成頂平面へ認識した。共通極は(r差一)(r差s逆)だけで、その両閉点も実betaを掛けた全126位相表示で処理した。平面内では二conicの実成分とy成分それぞれに二つの正表示と互いに素の乗数を得て、両y符号・両体埋込み・n一を含め全閉K四所属を証明した。既存の十分性・Koszul性・全同型・自己同型Gmへ接続する。H閉体は前版で完了済み。一般係数の987系は512点復元上限で停止し、全AS4は未完。
次は一般二次親の残る全係数認識へ戻る。r次数21の987未知数QQ(s)系は512点でも有理復元できず、全gridと停止を保存したため同じ512上限を増やして再実行しない。係数方向を入れ替え、QQ(r)上でs全係数を保持する低s次数源と実単元倍から別の有界正表示を構成する。実際の単元r,s,s±一,D,R三と(r差一)(rs差一)を区別し、有限体一変数加群guideで必要な重み次数と源選択を先に固定する。Hとt二乗二の閉体は完全分類済みとして接合する。認識含意が元Q/Pfだけでは不足なら実beta/P単元条件を加える。一般一次親の構成認識、他比率、構成外P零、他形式と全AS4 OPENも保持。

## 第167版：二本の物理標識極曲線上の元AS全閉四点分類

物理標識r一またはrs一の一般二次親で、元主Pf単元ASを構成K四の個別P非零点として全閉分類した。実際の非零対合betaと主Pfを掛けた認識二標的を、元三十実Qと元Pfの位相倍から正表示した。r一の第二表示は三十Pf源だけで乗数が単元、rs一も四十九Pf源の低次表示と別表示の余分な三次因子を互いに除いた。平面内の二conic実/y各成分にも二つずつの正表示と単元除去後の互いに素な乗数を得た。全s係数を厳密再生し、両y符号と全許容閉値を覆う。負r曲線や同じn/t上の別物理親を暗に含めず、全AS4は未完。
次は同じn/t係数上で残る物理標識r負一とrs負一を、正符号曲線の未証明対称性で済ませず元源へ直接代入して全閉認識する。完了すれば(n差一)二乗がt二乗の両係数曲線の全二次親を覆う。既存167helperは固定pin済みなので新しい負曲線用に複製し、r冪の符号とrs逆代入のs冪、実単元因子台帳を保持する。三十実Q必要性・元Pf/P・実betaで正表示を作り、二conicも全実/y成分を確認する。その後は一般認識へ戻り、巨大な987/814係数補間を反復せず、元sourceと認識標的に整合する分解・関係式を用いる。一般一次親・他比率・構成外P零・他形式・全AS4 OPENを保持。

## 第168版：L二係数曲線の全二次親を元AS全閉四点分類

(n差一)二乗がt二乗の二係数曲線で、元主Pf単元ASの全二次親分枝を物理hの構成K四の個別P非零点として全閉分類した。前版の正物理曲線r一/rs一を保持し、負物理曲線r負一/rs負一も元源へ直接代入して独立に認識した。元beta/P非零と元Q/Pfの四正表示で頂平面へ、八conic実/y表示でK四へ戻し、全s係数と単元除去後の互いに素性を厳密再生した。三つの元二変数恒等式により係数条件がこの四物理曲線と正確に同値と証明し、未証明符号対称性なしに両二次親を覆った。既存のAS十分性・Koszul性・全同型・自己同型Gmへ接合する。一般一次親、残る一般係数と全AS4は未完。
次は二次親のL係数曲線外で元ASの構成認識を進める。H/q0閉体とL全二次親は完成済みとして戻らない。987QQ(s)/814QQ(r)の巨大な任意square源の分数体分母を再構成する方法は両方512上限で失敗済み。元三十実Qと実十五Pfの位相四次係数加群を直接Fp[r,s]上で扱い、L・H・q0と実単元の積を掛けたP*ell/mの正表示を試す。有限体moduleの成功だけでは採用せず、源liftのCRT有理復元と元QQ[r,s]全係数整数再乗算へ必ず戻す。段120秒/全600秒/2GiB/二百万行列成分を維持。重ければ元SFU三座標とell/mによる全閉単元座標へ移し、源と標的に整合する低次数構造へ帰着する。一般一次親、他比率、構成外P零、他形式と全AS4 OPENも保持。

## 第169版：全閉SFU単元座標と物理h/u多項式五源

元三L後の一般二次親五源に、実際の元頂S,F,Uとell,mを用いる全閉単元座標を構成した。変換行列式の被覆ノルムは正確に二の二十六乗s四乗(s和一)二乗D十四乗(s差一)二十六乗であり、新しいminorやn一除外は不要である。全五次元逆と元C全1440係数の逆再生を証明した。さらに物理h,uを直接使い、全閉単元だけでQQ[h,u]の多項式五源へ移した。列次数はh/uで5/12,5/14,2/12,6/16,5/14、全720係数の逆再生と元パラメータ対応を確認した。n一のh二乗和一は逆にしない。これは残る認識のための構造帰着であり、元ASから平面への含意や全AS4完成は主張しない。
次は全閉SFU物理h/u多項式五源から元Q/Pf/Pを作り直し、L/H/q0外の構成認識を進める。旧r/s源の135源16素数と平面内65源32素数の重みは係数が有理復元できず、追加素数で同じ停止方法を延長しない。新源ではh,uが実際の独立物理被覆、C列次数5/12,5/14,2/12,6/16,5/14である。旧三十実Qを完全な位相逆へ代入した三十本の実際のQQ(h,u)方程式を使い、新しい形式y成分の零を仮定しない。元Cから主六Pfと十五Schur八Pfを全係数生成し、h²+一を除かずn一も維持。既知Lは(h差u)(h和u)(hu差一)(hu和一)、q0はu四乗和一、Hは六u四乗差十三u二乗和六であり、この三閉域は分類済みとして接合する。新しい実源・標的と整合する低次数正表示へ進む。一般一次親・他比率・構成外P零・他形式・全AS4 OPENを保持。

## 第170版：一般二次親の元ASから構成頂平面への全閉認識

一般二次親の元主Pf非零ASが、物理標識hの構成頂平面に属することを全閉係数で証明した。実際の物理h/u五源へ元三十必要二次式を完全位相変換し、五単元pivot後の二つの内容の明示Bezoutから全閉六二次式枠を作った。最後の二位相の二次式は差が単元の二一次因子へ分解する。平面外の各分枝を二位相の実一次源へ戻し、元十五八Pfから主Pfの二乗を正表示して全七係数を標数零再生した。分母は基底単元と既分類q0だけであり、h二乗和一を逆にせずn一を含む。q0全閉K四分類を接合し、両物理二次親・両被覆値の頂平面認識が完成した。平面内二conicの必要性と全AS4は未完。
次は完成した一般二次親の頂平面認識を使い、実SFU三位相上で元ASから二つのpole-free構成conic零を導く。新実h/u源で第一conicは元monic U二乗二次式の単元倍と確認済み。第二conicのU二乗除算後のSU係数も基底単元であり、code/first_I_diagonal_h_u_plane_conic_source.pyが実十五Pfの位相一次倍を同じmonic式で還元した四十五源とP倍二標的を生成する。元全係数正表示と全閉分母監査を必須とし、旧16/32素数の失敗した有理復元を延長しない。H/q0/L全閉K四分類と今回の頂平面認識は完成済みとして戻らない。一般一次親・他比率・構成外P零・他形式・全AS4 OPENを保持。

## 第171版：全二次親の元ASと構成K四の全閉分類

正i内在比率の全二次親で、元主Pf非零ASが物理hの構成K四の個別主Pf非零点と正確に一致することを全閉係数で完成した。前版の全閉頂平面認識後、実SFU単元座標へ文字通りの二conicを移した。第一conicは元monic二次式の単元倍、第二conicはSU係数も基底単元となる。元十五Pfの第二conic商の全135係数を再生し、三つのmonic二次式と二成分S対から主Pfの正表示を作った。元式へ戻したP倍第二conicの正恒等式を全21係数で厳密検証し、最終分母は基底単元だけと確認した。n一・両二次親・両被覆値・全特殊値を含み、既存の構成点AS十分性・Koszul性・GとJの全同型・自己同型Gmと非自明単冪不存在へ接合した。一般一次親・他比率・他形式と全AS4は未完。
次は正i内在比率の残る一般一次親(A,C)=(一/u,(一差n)/u)の元ASを構成h一K四へ全閉認識する。元三L必要性159とn一全親158、二次親全閉K四分類171は完成済みとして戻らない。159の実QQ(n,t)七源・単位列操作・実L零とM零から単元pivotで全閉五源へ移し、既存h一pole-free三平面とのsplitを元頂座標で確認する。h一の固定源はcertificates/first_I_diagonal_h1_flat_four_cover.json.gzのoriginal_polynomial_plane/source_conicsであり、一般h二次被覆のconicをh一へ形式代入しない。必要な元Q/Pf/Pを同じ位相で新生成し、二次親で有効だった小さいmonic枠・分枝排除・正恒等式を狙う。n一は源の余分な極として除外せず既証場合と接合し、h一の全閉構成AS十分性134を保持。一般一次親・他比率・構成外P零・他形式・全AS4 OPENを維持。

## 第172版：一般一次親の全閉五源とSFW単元座標

元三L後の一般一次親を、n一を除かず全閉五源へ帰着した。二つの実単元pivotと全49係数の正表示で元七核を覆い、全十二位相変換の実逆から元頂五源の左逆を作った。構成h一の文字通りのpole-free平面がこの五源にsplit包含され、実際の頂S,F,Wと残余二座標が全閉単元座標となる。変換ノルムは正確に十六(n和一)二乗t四乗(t二乗差四)六乗である。両逆行列と元C全720成分の両平方根係数を再生した。さらに物理n/uへ戻し、基底単元列倍だけで多項式五源を得た。列次数は2/12,3/14,1/10,2/12,3/16であり、全720逆係数と実SFW十五係数を確認した。元ASから平面への含意は別の未完命題であり、全AS4は未完。
次は一般一次親の元ASから構成h一平面への含意を、新しい実n/u多項式五源で進める。元十五Qを実際の元頂写像から生成し、全225変換係数を35114積/最高8,32で再生した。実主Pfと十五八Pfは34080整数積/36bitで生成済み。基底単元のみのQ消去は五pivotで止まり、残余は全てn差一を因子に持つ。n一の元全閉分類は既存x=y一の全閉原像定理とt二乗二の一次親排除により完成済みとして明示接合し、その開補で六pivot枠を使える。最後のpivotをSmへ取り直すと純ell/m二次式になり、判別式は四(n差三)(n和一)(u差一)二乗(u和一)二乗(u二乗和一)二乗。補助二次被覆n=h和h逆和一へ戻すと二根は二(h*u四乗和h逆)と二(h和h逆*u四乗)である。両平面外分枝へ実Pf/Pを代入し、主Pfの冪の正表示によるAS排除を狙う。有限体結果や構成族包含を必要性の代用にしない。全二次親K四分類171と元三L159は完成済み、一次親認識・他比率・構成外P零・他形式・全AS4 OPENを保持。

## 第173版：一般一次親の元ASから構成h一頂平面への全閉認識

正i内在比率の一般一次親の元主Pf非零ASが、構成h一頂平面に属することを全閉で証明した。元十五Qを実n/u五源へ直接代入して全225係数を掛け戻し、同じ元Cから主Pfと十五八Pfを生成した。既分類n一の開補で六単元pivot枠を作り、最後のpivotをSmへ取り直すと純残余二次式となる。補助二次被覆n=h和h逆和一で二つの一次因子へ分解し、両平面外分枝の実Pfから主Pf二乗を正表示した。全七位相係数を標数零で再生し、最終分母は基底単元と既分類n一だけで、q0/H/Lを除かない。n一では既存元全閉分類と親平面の一意性、t二乗二の一次親AS排除を明示接合した。平面内二conicの必要性と全AS4は未完。
次は完成した一般一次親の頂平面認識から、構成h一の二conic必要性を元Q/Pfの正表示で示す。h一の文字通りの二conicを第172版の実SFW単元列倍へ代入し、第一conicのW二乗係数が単元で元monic二次式に等しいことを検証する。第二conicのFW係数もt(t二乗差四)の単元倍であり、元monic式で還元した十五Pfを第二conicで割り、全135係数を再生する。小さい三位相係数枠と主Pfの正表示からP倍conicを元全21係数で検証し、既存134の全閉構成h一AS十分性・Koszul性・全同型へ接合する。最終分母にn差一などの余分な極が残るかを個別確認し、必要なら既分類n一を明示接合する。全二次親K四分類171と全三親ThreeL159/162、一次親頂平面173は完成済みとして戻らない。他比率・構成外P零・他形式・全AS4 OPENを保持。

## 第174版：一般一次親の全閉K四認識と正i三親全分類

一般一次親の元ASを、構成h一K四の個別主Pf非零点として全閉分類した。元頂平面認識後、文字通りの二conicを実SFW単元座標へ移し、第一conicが元のmonic二次式の単元倍であることをn一でも直接確認した。十五実Pfの第二conic商を全135係数で再生した。三monic二次式だけのS対は零となるため、残る実二次式の非単元因子Kを保持し、主Pfの剰余がKの多項式倍である正表示を作った。元P倍conicの全21係数を厳密再生し、最終分母は基底単元のみでn一やK零を除かない。既存134の全閉AS十分性・Koszul・全同型・自己同型Gmを接合した。二次親171と全閉三親支持を合わせ、正i内在比率の元AS全体を三構成K四の個別P非零点の和集合として完成した。他の内在比率・他形式と全AS4は未完。
次はn一の元全閉分類と内在親比率の一意性を組み合わせ、n一に残していた負iおよびその他全比率を認識で処理する。既存n一全原像定理は内在比率を仮定せず構成h一/正負iを尽くし、t二乗二の既証三類も接合している。構成三平面は各物理u値で正i親源に含まれるので、内在比率一意性から全構成P非零点の両nil比率が正iと従う。この論理を本文・固定依存にしてn一他比率OPENを解消し、旧負i全閉排除のn一穴を接合する。n零の元分類124と正i三親全分類174は完成済みとして保持。一般nのその他比率はproper親Omega開150だけが排除済みで閉補集合が真の残余である。元全比率線形源・ghost・実九minorの結果を使い、複数の親開または両nil親の閉支持を正表示で縮小する。構成外P零・他形式・全AS4 OPENを維持。

## 第175版：n一の全内在比率と反対比率の全閉接合

内在比率を仮定しないn一の元ASで、両冪零元の比率が中山符号と同じ正負iであることを全閉証明した。t二乗二以外は既存の元全分類と構成平面の両被覆値での親包含、比率一意性を接合した。t二乗二の三AS代表は元十二頂座標と巡回核から六次体上の四次テンソルを新しく復元し、両冪零元の親関係行列rank二、対合rank二、対称積微分rank三を標数零で証明した。全三共役と実反射像を覆い、全256巡回係数、実非零minorと全核係数を再生した。従ってn一の負iや正負一を含む他の全比率は排除される。旧反対比率排除147のn一穴を接合し、現在のnが負一/零/三以外の全閉域で反対比率不存在が完成した。一般nのその他比率の親Omega閉補集合と全AS4は未完。
次は一般nのkappaが正負i以外の閉親支持を進める。n一の全比率175、n零の元全分類124、正i三親全分類174、反対比率の全閉排除175は完成済みとして戻らない。kappa=i*kでk二乗差一だけを比率単元とし、nが負一/零/一/三以外の物理n/u域を使う。proper親Omega開150は既にAS排除済みであり、次の具体的閉対象はD一親chartのA零divisor、e=C*c+dである。実生成元JでD零境界のA非零部分にも接合でき、残るB点は全比率154で排除済み。元十二親行列M(k)へA零を直接代入し、n,u,C,kの低次数全源から単元核・実beta・元十五QとPf/Pを揃え、主Pfまたは対合の冪の正表示による全閉AS排除を狙う。kが正負iすなわちkappaが正負一となる閉値も勝手に逆にしない。方針が重ければ両nil親のOmega閉支持の同時条件へ移る。他の閉親支持・構成外P零・他形式・全AS4 OPENを維持。

## 第176版：閉親点dと比率零の三次正表示による全閉AS排除

閉親点e=dかつ内在比率零の元ASを、nが負一/零/三以外の全閉物理被覆で排除した。A=C=k零の元親核を八単元pivotの四源へ戻し、実対合betaを座標bの単元倍として保持した。元十五二次式の八monic正表示から二つの三次S対を作り、原始内容の差が負u四乗(n差二)(n差一)二乗(n和一)、n二での共通値が四(u二乗和一)二乗となる実Bezoutを検証した。元十五式へのb三乗の正表示を全二十係数で再生し、平方法で残ったf/g閉曲線を除かず処理した。n一は175の全比率定理へ接合し、負中山符号も共役で覆う。一般A零のC非零またはk非零、他の閉親支持と全AS4は未完。
次は一般A零親divisorのC非零部分を進める。e=dかつ比率零の全閉点は176で完了した。n一全比率175、n零元全分類124、正i三親174、反対比率175へ戻らない。元七源の三残余親行をL零/L一/L二とすると、L一からC(k和二)L零を引いた行のphi四係数がCと既存比率単元だけの積になる。C非零開でこの実正結合を単元pivotにし、残る二親行の単元核または有限閉分岐を先に作る。元Qを小さい位相源へ戻し、monic二次式と三次S対から実betaの冪を正表示する。C零k非零を別閉対象として保持し、kが零/正負iとなる点を勝手に逆にしない。全体A零と他親Omega閉支持、構成外P零、他形式、全AS4はOPEN。失敗した一般/C零CAS所属の120秒やC二/k六までの低重み上限を同じ形で延長しない。

## 第177版：A零親divisor全体の比率零AS排除

A零D一の親e=Cc+dで、比率零の元ASを全Cにわたり全閉排除した。C(u差C)非零部分は単元列Bezoutの実四核と非零betaによる三源へ縮小し、非単元の二次内容を逆にせず正の一次必要式を得た。一般uの単位正表示と、三つの二次極を覆う数体上の正表示を全係数再生した。C=u閉枝も別の元親から単元列Bezoutで四核を作り、一般uおよび二つの四次極の全根で単位正表示を検証した。C零の176、n一の175を接合し、負中山符号も覆う。A零のその他比率、他親閉支持、他形式と全AS4は未完。
次はA零divisorの残る非零比率を進める。全Cの比率零177、n一全比率175、正i三親174、反対比率175、n零元全分類124へ戻らない。C(u差C)非零の実四核は既にk全体を覆う。K=u二乗k差k二乗差k差一とすると、元Qの正結合のFb係数はKの単元倍なので、K非零では非零betaから三源を作れる。k正負iすなわち内在比率正負一を逆にしない。K零では残るb二乗係数の多項式還元からn*u*k+C*(三k二乗和三k和一)=零が必要になるので、まずこの含意を元正表示で検証する。K関係自体からkが単元と分かることを明示し、QQ(k)上のu変数と元Qの小さいAS必要idealへ進む。C零およびC=uの他比率は別の実単元列四核で接合する。一般/C零の旧120秒moduleや失敗した低重み上限は同じ形で延長しない。他親Omega閉支持・構成外P零・他形式・全AS4 OPENを保持。

## 第178版：K閉曲線の親支持とC零のAS排除

K=u二乗k差k二乗差k差一の閉比率曲線で、A零親の新しい必要支持を全閉証明した。C(u差C)非零では元十五Qの正結合からn*u*k+C*(三k二乗和三k和一)=零が必要となり、曲線上で正当化した単元だけで両u根を保つ係数準同型を作った。C零では元親が全他比率で三単元pivotの四核となることを証明し、五単元二次式後のb倍一次式の一本からK零ASを排除した。従ってK零に残る親はC=u、または上の明示親係数に限られる。両支持の存在・認識、K非零、他形式と全AS4は未完。
次はC零K非零の残余を、元主Pfの必要な正所属から進める。閉Kの親支持とC零排除178、A零比率零177、n一全比率175へ戻らない。一般QQ(u)の四源・二源・compact源・三scalarの単位ideal候補は全て120秒停止し、同じ形を延長しない。C零四源の元頂列は低次数なので、全閉単元の元十二位相行列を逆にし、実Cの六対称ブロックから主Pf三次式を作る。元十五Qの五単元monic式と十本の実b倍一次式で主Pfを還元し、元Qへの主Pfの正表示または必要ならその冪を検証する。この標的はQだけから単位を作る強すぎる消去を要求せず、ASで必要な主Pf非零を直接使う。G係数Bezoutの八次u極はこの四源法に持ち込まない。K零proper親の明示支持とC=u、他の親Omega閉補集合・他形式・全AS4 OPENを保持。

## 第179版：閉親点dのその他全比率AS排除

閉親点e=dの残るその他内在比率を全閉AS排除した。元十五Qから単元F行と、八次u極を一切使わない二行G係数Bezoutを作り、実非零対合を唯一の位相へ帰着した。元式の二十六スカラー必要式をr=u二乗で保持し、一般kのK正表示と、一次・二次二本・四十四次の全四極における全四十九根のKまたはn正表示を全係数検証した。k零176、K零178、n一175を接合し、C零の全他比率が完了した。C非零の親と全AS4は未完。
次はA零のC=u閉親でその他の内在比率を進める。C零全他比率179、全A零比率零177、n一全比率175、正i三親174、反対比率175には戻らない。元七源の三残余親行へC=uだけを代入し、kを残した正表示と単元列Bezoutから実四核を作る。177のC=u四核はk零専用なので一般kへ流用しない。元十五Q・実beta・主Pfを引き戻し、kK非零とK零を分け、必要な最小正表示または一位相帰着を狙う。C零で有効だった小さい行の係数Bezout、位相消去後r=u二乗でQQ(k)を係数とする方法を比較する。properC(u差C)非零のK零明示親S零、他親Omega閉支持・他形式と全AS4はOPEN。旧P四加群やQQ(u)巨大unitidealの120秒停止を同じ形で延長しない。

## 第180版：閉親C=uの四核と閉K全域AS排除

閉親C=uの元の三残余親行をkを残して処理し、三列から明示単元を作る列変換と全四核を構成した。元十五QからSF・SG・Sbの三単元正表示を新しい例外条件なしで証明した。K零では非零対合による正規化と両u根を保つHorner準同型で元必要式十八本を作り、一般kと四つの係数極の全四十五根における五単位正表示を全係数再生してAS排除した。従ってK零に残るA零親はC(u差C)非零かつ親scalarS零だけとなる。C=uのK非零、proper閉K支持と全AS4は未完。
次はC=u親のK非零部分を進める。全閉四核とSF/SG/Sbの三単元枠180はk非零全体で有効であり、K零だけを処理済みとして戻らない。実beta非零からb=u、F=u*fと正規化し、各行のu偶奇を単元で除いた後、r=u二乗を独立変数にした元正二次式源を作る。Sを含まない残り十五行はQQ(k)[n,r,f,g]の必要式なので、強すぎる単位idealを最初から要求せずK=r*k-k二乗-k-一の正所属、n等の基底単元、または主Pfの必要な正表示を狙う。閉Kproper親のS零支持も代替の具体的対象として保持する。C零全他比率179、比率零177、n一175、正i三親174、反対比率175へ戻らない。k二乗和一を全域で逆にしない。旧項別K代入・旧AST再生の120秒上限を延長せず、必要なら疎係数形式を使う。他親Omega閉支持・他形式と全AS4はOPEN。

## 第181版：閉親C=uのJ退化全閉AS排除

閉親C=uでu二乗差二k差一が零となる退化曲線の元ASを全閉排除した。元十八正二次式を独立r=u二乗の係数源として保持し、r=二k和一のHorner代入で元十七必要式を作った。一般kの単位正表示と、一次・四十一次の全四十二係数根における正表示を全係数再生した。この曲線上ではK=k二乗差一が単元なので、閉K180とは異なるK非零部分の新しい排除である。C=uのKJ非零やproper閉K親と全AS4は未完。
次はH=u二乗差三k差二が零となるC=u親を閉じ、その後JH非零の元Q単元F二乗行へ進む。全C零179、C=uK零180、C=uJ零181には戻らない。実三S単元枠のF二乗係数からP三差二kP十=(u二乗差一)JHが厳密に得られるため、JH非零では元R三/R十の正結合でF二乗を単元pivotにできる。H零ではr=三k和二の元十八必要式と一般k単位正表示が既にnative PASSであり、係数極は二k差一、三k和七、四十八次因子。両一次極のCAS候補は得たが四十八次のnative再生は未了なので、これを最初に全閉検証する。H零K零交点は180へも接合可能。一般r四変数idealの120秒停止を延長しない。次いでF二乗後の小さい元二次式と必要な主Pf正表示を調べる。proper閉K親S零、他A零/Omega閉支持・他形式・全AS4はOPEN。

## 第182版：閉親C=uのH退化排除と単元F二乗枠

閉親C=uでu二乗差三k差二が零となる第二退化の元ASを全閉排除した。元十八必要式の一般単位表示と、二つの一次因子および四十八次因子の全五十係数根における表示を全係数再生した。閉Kと交わるk二分の一も除外せず含む。JH非零では元R三/R十の明示正結合からF二乗の単元pivotを作り、SF/SG/Sb/F二乗の四単元枠の全百九十正係数を検証した。C=uに残るAS候補はKJH非零だけとなるが、その排除と全AS4は未完。
次はC=uのKJH非零残余でL=n*u二乗+u四乗-u二乗+一を処理する。全C零179、C=uK零180/J零181/H零182には戻らない。四単元枠R十のFG係数は十六(u二乗差一)J*L*(k和一)三乗/Hという厳密な単元倍なので、L非零ではFG単元pivotと、残るG二乗/Fb/Gb/b二乗の小さい元式へ進める。L零ではr=u二乗、n=-(r二乗-r+一)/rという実係数準同型をHorner形式で作り、元十八正必要式を引き戻す。n+r=一-一/rとなるため旧高次数源を簡約できる見込みがある。n零/一は既存分類に接合し、r二乗-r+一とr二乗和一の単元性をその領域で明示する。K/J/H零の既証排除へ接合し、KJHを全域で勝手に逆にしない。一般r四変数idealの120秒上限を延長しない。proper閉K親S零、他A零/Omega閉支持・他形式・全AS4はOPEN。

## 第183版：閉親C=uのL零排除と残余一比率帰着

閉親C=uでn*u二乗+u四乗-u二乗+一が零となる閉部分を全閉AS排除した。元二本の一次必要式の単元行列式から一対合源を作り、元十九正式を十五スカラー必要式へ帰着した。全閉QQ[r,k]で十中間正表示を確認し、数値内容正規化後の372段直接除算から既定単元積Dの二乗の正表示を全係数再生した。巨大な旧係数表示は採用せず、最大38719bitで上限内を維持した。残るKJHL非零ではFGを加えた五単元枠と、F/Gの単元係数対から実二座標核を構成し、AS必要源は射影一比率へ縮小した。その比率の排除と全AS4は未完。
次はC=uの残るKJHL非零AS必要源を一つの射影比率xへ実際に引き戻す。全C零179、C=uK零180/J零181/H零182/L零183には戻らない。五単元枠の実対合一次行は、r=u二乗、N=n+r、U=(r差一)(k和一)、a=rJN-U、B=a+(k和一)rN二乗に対してaF+uB*G+d*b=零となり、二係数の明示Bezoutは単元一を作る。b=u,F=u*fと正規化し、f=B*x-vf*d、g=-a*x-vg*dを使う。dはu偶数式なので両u根を保ってr係数環へ写す。Sを含まない十六本の元正二次式だけをまずx二次以下の実源へ戻し、最高次を消す正結合から一次必要式、単元pivotまたはbeta冪/実主Pfの最小正表示を狙う。SbによるSと主Pfは必要時に追加する。失敗した一般四変数ideal、巨大展開係数、上限外の旧標的liftを延長しない。proper閉K親S零、他A零/Omega閉支持・他形式・全AS4はOPEN。

## 第184版：閉親C=u残余の有限二次位相被覆と実Pfaffian

閉親C=uの残るKJHL非零で、射影一比率の元十五必要式から既定単元だけの最高次Bezoutを作り、正表示を持つモニック二次必要式を得た。SbがSを決め、SF/SGも含め十七一次必要式へ帰着した。単元座標変換によりz二乗=K掛ける88項多項式となり、各パラメータの位相候補は高々二点へ有限化した。全四位相、元十二次交代行列、実主六次と追加八次Pfaffianを係数代数で新再生し、位相のみの条件と混同しない。189項ノルムと十六小行列式もパラメータ必要式へ戻した。残余の排除・AS十分性と全AS4は未完。
次はM=(k二乗+一)(n+三r)-二(r差一)=零を処理する。r差一が単元なのでこの閉集合上でのみt=k二乗+一が単元となり、n=-三r+二(r差一)/tをHorner代入できる。小さい実一次必要式はz係数が零となり、定数はk掛けるq2掛ける(r+一)掛けるZ掛けるK二乗/t、q2=k二乗-二k-一、Z=二r二乗k二乗+(k二乗+三)r-k二乗-一。恒等式rM-tL=ZからM零ではZ=-tLが単元となり、q2零だけが残る。この支持への帰着は新WIPとして厳密化し、二共役を保持して元十六一次式と二次関係を検証する。上記M零の実Horner源はWIPで、全閉排除はまだ主張しない。失敗した一般二次加群所属・一般スカラーノルムidealの120秒上限を延長しない。他A零親/Omega閉支持・他形式・全AS4もOPEN。

## 第185版：閉親C=uのM零支持の全閉AS排除

閉親C=uでM=(k二乗+一)(n+三r)-二(r差一)が零となる閉支持を、全閉値でAS排除した。M零でのみk二乗+一の単元性を導き、実一次必要式と恒等式rM-(k二乗+一)L=Zからk二乗-二k-一零を強制した。二つの共役を保持して全実必要式と主Pfaffianを引き戻し、十七式から主Pfaffianの正表示を全係数再生した。全係数分母は数値有理数と既定単元で、未処理極はない。残るKJHLM非零で位相は一意に決まる。残余の全閉AS排除・認識と全AS4は未完。
次は残るC=uでt=k二乗+一零（k=正負i）を処理する。この閉値ではM=-二(r差一)が既定単元となる。184のパラメータノルムと十六小行列式をtで厳密除算すると、発見用の閉二次数体計算はideal=(r差一)三乗を与えた。これを数値有理係数重みの正表示として抽出し、元の全ノルム/小行列式への引き戻し・全係数再生を検証する。発見GBだけでは排除としない。その後、ノルム式のn三次係数に現れるr一次曲線V零、またはtV単元でのn有限三次係数代数へ進む。失敗した一般加群所属/一般ノルムidealの120秒停止は延長しない。他A零親/Omega閉支持・他形式・全AS4もOPEN。

## 第186版：閉親C=uのk正負iの全閉AS排除

閉親C=uでk二乗+一が零となる二係数値k正負iを、全閉値でAS排除した。元の二次位相必要源から189項ノルムと十六小行列式を新規再生し、二次係数環QQ[k]/(k二乗+一)で既定単元(r差一)三乗の十七式への正表示を全係数確認した。両共役と全u根を保持し、主Pfaffian所属やM逆元を追加せず矛盾を得た。これにより残るC=uではKJHLMとk二乗+一は全て単元となる。この開残余の排除・認識と全AS4は未完。
次は189項ノルム式のn三次最高係数が零となる閉曲線V=A(k)r-B(k)=零を調べる。A=k五乗-k四乗+二k三乗-三k+一=(k二乗-一)(k三乗-k二乗+三k-一)、B=k六乗+k五乗+四k四乗+四k三乗+三k二乗-k、gcd(A,B)=一。閉V零ではBezoutからA単元を導けるが、r=B/Aを高次数r二十五式へ素朴代入するとk次数百を超えるため採用しない。低い元ノルム/小行列式から始め、Vを含む正表示または未展開回路で既定上限内の検証を作る。開tV単元ではn三次有限代数が次の候補となる。失敗した一般加群所属/一般ノルムidealの120秒停止は延長しない。他A零親/Omega閉支持・他形式・全AS4もOPEN。

## 第187版：閉親C=uのk二乗差二k差一零の全閉AS排除

閉親C=uでk二乗-二k-一が零となる二係数値を、全閉値でAS排除した。既証M零排除により小さい実一次式のz係数が単元となることを用い、パラメータ消去標的を主Pfaffianの単元倍へ厳密に接続した。二次係数環の両共役を保持して十七必要式からこの標的の正表示を全係数再生し、主Pfaffian単元条件と矛盾を得た。残るC=uではKJHLM、k二乗+一、k二乗-二k-一は全て単元となる。残余の全閉AS排除・認識と全AS4は未完。
次は開V単元で、189項ノルムのn三次最高係数r二乗(k二乗+一)二乗V/四を単元化し、nの有限三次係数代数を使う。小さいパラメータ必要式13/12/11/8をn三次で割り、各n/n二乗倍を三成分加群へ戻す新WIP源は576積・最高r,k25,64・48bitでPASS。実主P消去標的も三成分へ戻した。一般二変数idealを繰り返さず、QQ(k)[r]の一変数加群の標的所属を120秒/二GiBで調べる。採用前に全商再乗算と全閉係数極処理が必要。閉V零は未完で、三小式実代入は上限内だが展開一般重みは次数百超で不採用。未展開の短い正回路か別の元必要式を使う。他A零親/Omega閉支持・他形式・全AS4もOPEN。

## 第188版：閉親C=uの最高次三次係数値の全閉AS排除

閉親C=uでk三乗-k二乗+三k-一が零となる三係数値を、全閉値でAS排除した。既証M零排除と実主Pfaffian消去橋を新再生し、三次係数環の三共役を保持して十七必要式から主Pfaffian単元倍の正表示を全係数確認した。重みは数値有理分母のみで未処理極はない。最高次曲線Vのr係数A=(k二乗-一)(k三乗-k二乗+三k-一)は残るAS領域で単元となる。V零と開Vの一般AS支持・他形式・全AS4は未完。
次は閉qplus=k二乗+二k-一零を処理する。実主六次PfaffianのS/F/G係数は全てこの二次式を因子に持つので、残る自然な閉内在比率である。184パラメータノルム/十六小行列式と実主P消去標的をこの二次式で割り、両共役を保持して正表示を検証する。採用前に全実消去橋・全係数恒等式・単元条件を再生する。閉V零と開Vの一般AS支持は未完。開V一変数三次加群所属は120秒停止、閉V普通/単元座標Euclidは次数百停止、直接パラメータP除算も非零剰余なので延長しない。他A零親/Omega閉支持・他形式・全AS4もOPEN。

## 第189版：閉親C=uのk二乗和二k差一零の全閉AS排除

閉親C=uでk二乗+二k-一が零となる二係数値を、全閉値でAS排除した。既証M零排除と実主Pfaffian消去橋を新再生し、二次係数環の両共役を保持して十七必要式から主Pfaffian単元倍の正表示を全係数確認した。重みは数値有理分母のみで未処理極はない。残るC=uの一般支持は未完であり、次は小さい三行行列の階数から明示一般開排除と残余次元上界を証明する。全AS4は未完。
次は開V単元で実ノルムをnモニック三次にし、元パラメータ必要式13/12/8の三成分剰余を三行行列W(r,k)へ並べる。ASならW掛ける(一,n,n二乗)が零なので未展開のDelta=detWが零となる。r=k=二でDelta=-1120973741074936053626503605113585664000000非零は発見計算で確認した。全元式の三次除算再乗算と整数評価を新検証し、非空なDelta単元開の排除を証明する。Delta零上の有限三次n被覆と、V零/A単元でr=B/Aとなる実ノルムの一般二次性から、正規化した必要位相/パラメータ集合の次元高々一も狙う。行列式を展開した係数計算を実行したとはしない。閉支持上の全AS排除・認識と全AS4はOPEN。

## 第190版：閉親C=uの明示一般開排除と閉V有限候補・次元上界

閉親C=uの一般パラメータに対して、元の必要式三本の実三次剰余から三行行列Wを作り、Delta=detWが単元となる非空な開部分をAS排除した。r=k=二でDelta非零を厳密確認し、行列式の未展開定義と元式への全係数橋を証明した。閉V零ではr=B/Aへ元ノルムと小行列式を引き戻し、係数内容の単元性と全kでのノルム非零性を正Bezoutで確認した。非零の未展開終結式の次数上界262から、各中山符号の正規化した位相・パラメータ候補は高々1048点となる。開VはDelta零の曲線上の有限三次被覆なので、全残余の正規化必要集合の次元は高々一。候補のAS性・全同型や全AS4は未完。
次は閉V零の有限候補をQQ[k]係数Macaulay加群で処理する。次数六のn係数ベクトルに元ノルム2次と小行列式13/11/12/8の5/6/5/5次を配置すると七成分十二列となり、発見計算では一基底ベクトルのannihilatorは52次へ減った。その因子は既定単元qminus、B+A、k正負一、c、K分子の四次因子と、一つの未処理十二次F12である。未展開の一般関数体重みを繰り返さず、単元座標N新=A*(n+r)の実源（125積/最高k79）で、既定次数百以内の正表示を再構成する。採用前に元五式の全橋と全係数を検証し、F12零は十二共役を全て保持して実主P排除または認識する。開VのDelta零曲線の全AS認識・排除、他A零親/Omega閉支持・他形式・全AS4はOPEN。

## 第191版：閉親C=uのV零曲線の全閉AS排除

閉親C=uの最高次曲線V零を全閉値でAS排除し、第190版で高々1048候補とした部分を解消した。自然なN=n+r座標をr=B/A代入より先に使い、元の主要必要式と主Pfaffian消去標的を既定上限内へ戻した。Nを単元とせず、元nの境界・L・M等の物理単元像を全て検証した。十三正式のN単項式倍を七係数の二十三ベクトルにし、QQ[k]多項式重みで主Pfaffian単元倍の正表示を全係数再生した。次数はちょうど百、最大969bit、未処理係数極なし。残るC=uはV単元かつDelta零の曲線上で、全認識・排除と全AS4は未完。
次はC=uの残るV単元・Delta零曲線をN=n+r座標の実三次係数代数で処理する。元全パラメータ必要式と主P標的のNシフト・単元正規化・三次除算・N/N二乗倍を新WIPで全再乗算し、339+3617積・最高r,k38,94までPASS。全四十二係数ベクトル、基底十四、小さい十二の低次数定数係数Ansatzは二百万元素以内だがmod1009で候補なし（非所属の証明ではない）。k二の全四十二ベクトルでは主P所属が有理厳密な発見計算で確認されている。次はPに近い元行三を含む十分な部分源を選び、r/k別の次数上限を持つ有界Ansatzを使う。必要ならASで単元な既定係数多項式を標的へ掛けるが、N自身を単元にしない。全係数/分母/閉極の証明が必要。既失敗の一般関数体120秒や次数百を延長しない。他A零親/Omega閉支持・他形式・全AS4はOPEN。

## 第192版：親因子A零の閉K零全体の全閉AS排除

親因子A零の閉K零を、全C・全閉係数値で元AS排除した。proper親C(u差C)非零の元十五Qをc=C/uと両u根を保つ係数写像で戻し、非零対合を保持した。四単元枠に非単元因子を逆にしないGbの実Bezoutを加え、一位相必要源への既定単元積Dc二乗の正表示を全係数再生した。一般係数分母に現れた一次・四次・二十次の全25根も、各数体でDcまたはDc二乗の正表示を確認した。四次閉値ではFを逆係数で解かず二位相源を使った。C零の178、C=uの180、n一の175を接合し、負中山符号も覆う。従ってこの親因子に残る元ASはK単元となる。K非零親・他支持・全AS4は未完。
次はproper親C(u-C)非零かつK単元で、第178版の実b倍一次正表示を使い、Fb係数=-4K(k差一)u(u差一)(u和一)(u差C)という単元からFをS,bの一次式へ帰着する。元十五Qの全三源係数と実betaを戻し、追加単元pivotまたは位相二次のモニック式を調べる。n/u/C/kを一般のまま保持し、追加の非単元内容を除かない。C=uのV単元Delta零曲線の試行（自然Nと整基底Y、既定上限で停滞）は保存済みで同じ120秒一般加群を延長しない。全閉K零は192で空なので再処理しない。他親支持/Omega/他形式・全AS4もOPEN。

## 第193版：親因子A零のM零全閉排除と残余位相一意・次元二以下

親因子A零でM_C=nu(k二乗和一)+C(三u二乗(k二乗和一)-二(u二乗差一))の零支持を全C・全閉値で元AS排除した。既証K零排除後の元b倍一次式からFをS,bへ解き、r=u二乗/c=C/u/b=u*bhatで両u根を保つ三位相源へ下降した。SG単元とGbの二係数Bezoutを作り、M_C零なら二次因子k二乗-二k-一零を強制した。両共役で十四必要式への物理単元積D二乗の正表示を全係数再生した。C零とC=uの既証排除を接合して全A零のM_C単元性を得た。proper親の残余位相は各物理パラメータで一意となり、明示二必要多項式の正確なgcd一により正規化必要集合の次元を高々二へ絞った。閉C=uの既証次元一以下も接合できる。残余のAS排除・認識と全AS4は未完。
次はproper親の一意位相から得た十四パラメータ必要式を使い、残余次元二以下を排除または認識する。最小の231項必要式H3はn三次で、最高係数が-二r二乗(k二乗和一)二乗V(r,k)と因数分解され、C=uと同じV=A(k)r-B(k)が現れる（この追加観察は新WIPで、未採用）。まずk二乗和一零の両係数根の全閉排除を調べ、並行して元十二交代行列/元主Pfaffianをproper四核と一意位相へ戻す。自然N=n+r*cも候補だが単元にはしない。全係数・分母・閉極の橋を必要とし、有限点を証明にしない。C=uV単元Delta零の旧停滞法を延長しない。他親支持/Omega/他形式・全AS4もOPEN。

## 第194版：親因子A零の二閉係数排除と実主Pfaffian・有限三次被覆

親因子A零でk二乗和一零とk二乗-二k-一零の両閉係数を、全C・全閉値で元AS排除した。proper親では一意位相から得た十四パラメータ必要式に、前者は物理単元積D、後者は実主Pfaffian単元標的のD倍を正表示し、各二共役を全係数確認した。元十二位相への全域逆行列と実六行交代ブロックからproper四核の実主Pfaffianを新規計算し、両u根のr/c下降と一意位相へ戻して1589項の実P単元標的を得た。C零・C=uの既証定理も接合した。小さい231項必要式のn三次最高係数が-二r二乗(k二乗和一)二乗Vであることを確認し、V非零上に実モニック三次必要被覆を得た。固定r,c,kごとにnは高々三根、両u根込み各中山符号で高々六つの正規化候補となる。AS十分性・全認識と全AS4は未完。
次はproper親のV単元側を、自然N=n+r*cの実三次係数代数で処理する。新WIPでは元十六必要行と実P標的の全移動・逆代入・物理n=N-r*cとM像・単元正規化を199積/最高N,r,c,k6,14,7,20/23bit、全モニック三次除算とN/N二乗倍三十六係数ベクトルを2434積/最高r,c,k25,9,67/57bitでPASS。Nを単元にしない。さらに全残余二次式のS二乗係数が共通の非単元(rc和一)(nrc和r二乗c二乗差rc和一)を持つため、基底一行との正結合でこの項を除く実試行を進行中。共通因子を逆にせず最終比の分母が既定単元だけかを全係数検証し、実P二次式も同じ行で一次へ戻せれば、パラメータ必要式とP標的を小さくできる。qplus/三次因子の120秒停止は延長しない。properV零、C=uV単元Delta零曲線、他支持・全AS4もOPEN。

## 第195版：閉親uC和一零の全閉AS排除と正一次必要源・終結式曲線

親因子A零の閉親uC和一零、すなわちC=-一/uを全係数値で元AS排除した。proper親の全残余S二乗係数に共通する非単元因子を点で逆にせず、最終比の単元分母と元十五式への全正係数を検証してS二乗を除いた。実主Pfaffian二次式も同じ基底必要式で一次へ戻し、新旧P値の差がその実必要式の単元分母係数倍となる全恒等式を確認した。小さい二必要式との実終結式二本のgcdは、E=rc和一と明示Zの積の非零有理数倍となり、余因子は互いに素であった。閉E零では実P標的の次数七・二十一の二係数多項式倍を必要式に正表示し、二多項式のgcd一により係数例外なく矛盾を得た。従って残るproper親はE単元で、VZ単元上の正規化必要集合は次元高々一となる。V零・Z零・残る曲線のAS認識と全AS4は未完。
次はZ=二r二乗c二乗k二乗和二rc二乗和(rc差一)(k二乗和一)零の全閉AS排除または認識へ進む。新WIPではp=rc、t=k二乗和一、D=t(一差p)-二p二乗k二乗として、r=二p二乗/D、c=D/(二p)へ全閉有理化した。D単元はc非零から導き、p差一を逆にしない。自然N=n+pの下で物理n=N-pとM=t(pN-p和一)/p、全Z零・p・M恒等式、全宣言単元因数分解、元必要式と実P標的を371積/最高N,p,k5,19,32/33bitでPASSした。必要式二本はN二次、実P標的はN三次758項。有限k二/三の案内ではN次数四・p重み次数三でP所属候補があるが、案内であり証明ではない。次は有界char0係数行列で二つの互いに素な係数多項式倍のP正表示を探すか、低い二次必要式を使う。V零とVZ単元曲線、C=u残余、他支持・全AS4もOPEN。

## 第196版：親因子A零全体の全閉必要曲線への帰着

親因子A零の元AS正規化必要集合を、全C・全閉係数値で次元高々一へ帰着した。proper親のZ零ではp=rcによる全閉有理化と自然N=n+pを使い、元必要式の二つの二次像が三変数N,p,kで互いに素であることを厳密確認した。V零ではA/Bのgcd一からA単元を閉曲線上だけで導き、N=n+rcの全移動・逆代入後にr=B/Aを合成除算で代入した。物理n境界・M/K/Eと全単元像を保ち、151項二次式と268項三次式のgcd一を確認した。三変数UFDの高さ二から両閉ケースの必要集合は全閉で次元一以下となる。第195版の開VZ、閉C=uの第190版、C零排除を接合して親因子全体を覆い、両u根と負中山符号も保持した。必要曲線のAS排除・認識、全同型と全AS4は未完。
次は明示必要曲線のAS排除または既知族への全閉認識を進める。閉V零では移動Nとr=B/Aへ小さい三必要式/実P512項標的を戻しており、さらに全元パラメータ必要式への追加帰着も1167積・最高N,c,k5,6,71/45bitで新WIP PASSした。有限k二/三の案内では、小さい三源だけのN次数四でc重み次数八を要するが、全低次数源を追加して係数行列を小さくする。標本は証明ではなく、char0固定重みと全係数/全閉極が必要。Z零の実N一次S対と二次源、実P標的も別のready対象である。先のF13単元二次代数は全源N三次以下とP剰余まで511積/最高p,k29,78/70bitでPASSしたが、十三根閉ケースは未処理であり全閉仮定にしない。openproperVZ曲線・C=u残余・他親/他形式と全AS4もOPEN。

## 第197版：閉V零の二係数条件の全閉AS排除と大域モニック三次枠

閉V零上で3k差一零と三次式k三乗和k二乗和k和三零の全四係数値を元AS排除した。全十六実必要式/P標的を自然N=n+rc移動とr=B/Aの合成除算へ新規戻した。k三分の一では全N,cの実P標的を十五必要式へ正表示し、三次体では実P差から得た377項三次単元標的を三共役同時に正表示した。追加単元冪はどちらも零で係数極はない。C零/C=u端点を接合して閉V全体で二因子の単元性を得た。二実必要式のN二次/三次最高係数のc一次Bezoutを純k宣言単元分母だけで構成し、全残余proper閉V上のモニックN三次必要式を作った。実四次必要式もモニック化し全係数を確認した。各c,kでN高々三根、両u根込み各中山符号で高々六つの正規化物理候補となる。AS十分性・全V排除/認識・全同型と全AS4は未完。
次は新しい全閉モニック三次枠と二係数条件の単元性を用い、閉V零の実P標的の正表示または全AS認識を進める。旧多項式単元加群回路は次数106企図で既定百上限停止し証明でない。新しい純k単元pivotを正規化する有理係数回路なら、実多項式分子/分母の全次数百・既定単元判定を保って別の有界試行ができる。未知係数pivotは逆にせず、閉値を残す。Z零の実N一次/二次源、openproperVZ曲線、C=uV単元Delta零もready。旧120秒/次数百停止を延長しない。全AS4はOPEN。

## 第198版：閉V零の全閉モニック二次AS必要式

閉V零の元ASに対する全閉モニックN二次必要式を証明した。第197版の全実源・単元像・係数条件排除とモニック三次枠を新規再生して固定goldと一致させた。停止した探索全体から、二次必要式に必要な113先祖だけを独立に固定した。九個の実必要式単項式倍とモニック三次を起点に、純k単元分母係数による76正結合、23既証AS単元の厳密除算、四純k単元除算を全係数再生した。全分子/分母を既定次数内に保ち、最後の式の二次係数が一であることと全三係数の再構成を確認した。各c,kでN高々二根、両u根込み各中山符号で高々四つの正規化物理候補へ改善した。実P/H単元の除算は元AS必要性を保つ局所化として使い、通常多項式イデアル同値とはしない。必要曲線の全AS排除・認識、全同型と全AS4は未完。
次は新モニックN二次の有限係数代数で、残る閉V曲線の実P正表示またはAS認識を進める。既に小さい実Q0を二次式で割ったN一次剰余は最高N,c,k1,4,63・純k分母八で全再乗算PASSした。次の三次源の無調整除算は次数103企図で停止し、全源剰余完成とはしない。探索の別の有効N一次節点172はc三次/k四十五・分母一であり、これとQ0一次剰余の交差消去、二次商での小さい生成枠がready。次数百/120秒停止を延長しない。Z零/openproperVZ/C=u残余/他支持と全AS4もOPEN。

## 第199版：全閉Z零の二次被覆とA零親全体の一様有限ファイバー

proper閉Z零の全閉p,kでN=n+p高々二根を証明した。実二次Q0の最高係数はp三乗VZ/tであり、V単元上では直接モニック化できる。閉V零交点ではcの両表示とNが厳密一致し、第198版の全閉二次式を適用できる。これで十三次因子の逆元やAS排除を仮定せず全Z零を覆い、両u根込み各中山符号で高々四物理候補とした。properV単元の実三次と閉V零の二次、C=uの実三次と閉V零空、C零空を接合し、親因子A零全体の全C・全閉係数値で各固定u,C,kのn高々三値を得た。proper位相一意性とC=u実z一次係数=-rM/二の単元性から各nの正規化位相も一意であり、両u根込み各固定r,c,kで高々六つの物理候補となる。候補存在・AS十分性・同型類個数とはしない。必要曲線の全AS排除・認識と全AS4は未完。
次は全閉で一様有限となった必要曲線の元AS排除または既知族への認識へ進む。閉V零ではモニック二次全閉、閉Z零では開V単元Q0二次/閉V零198で全p,kを覆うため、F13全十三根の重い一括排除を有限二次帰着の前提にしない。閉Vの単元正規化二次除算も次三次源で次数103上限停止し全源完成ではない。より小さいパラメータ源、三次/二次有限代数内の局所P正表示、実必要終結式曲線の成分認識を優先する。QQκで得た巨大展開重みκ144/188は上限外で採用しない。openproperVZ/C=u残余/他親・全AS4もOPEN。

## 第200版：単元M座標による閉V零元ASの全閉有限588候補への帰着

閉V零の元ASを、全C・全閉係数値で各中山符号につき有限高々588物理候補へ帰着した。第199版全体と117正節点を新規再生し、物理M単元に比例するm座標へ四必要式を移した。共通c三次最高係数の非単元U6を点で逆にせず相殺し、全差が厳密m倍であることを確認してAS単元mを除いた。二つのm一次/c二次式の正交差結合と終結式からF8倍のc一次式・双一次式を得た。F8全八共役では十五必要式への実P単元標的の正表示を全係数確認しAS排除した。残りのcはk有理式で一意、六次/二十次の二十六例外以外ではm/nも一意である。残る実必要式への未展開合成分子etaの次数上界242とk二の厳密非零証人から通常部分は高々242係数値、例外では各N二根を得た。両u根と位相一意性を接合して二(242+二・26)=588、kは高々268値となる。候補の全AS排除・認識、全同型と全AS4は未完。
次は有限高々588候補となった閉V零の元AS排除・認識を完了する。新WIPでは全十五実必要式をm座標へ270積・最高m,c,k5,6,73/47bitで移した。元Q1のm零断面をQ0断面で正式除算し、最終係数分母qminusだけを払って全域の正結合を作ると厳密m倍となり、AS単元mを除いた197項のm二次/c三次必要式を15積・最高39次/24bitでPASSした。そのm二次最高係数とQ0の最高係数はc一次で、二係数Bezoutの純k行列式は既定物理単元とD3だけである。小さい直接モニックm二次枠、追加の元Q2/Q5/Q6/Q11の同じm零断面消去を優先し、複雑な展開重み/κ112停止を延長しない。六次/二十次例外も小さい全閉係数体としてready。openproperVZ/Z零V単元/C=u残余/他支持と全AS4もOPEN。

## 第201版：閉V零五十係数値の全閉AS排除と実パラメータP単元・有限484候補

閉V零でU6六根・F18十八根・Q6六根・Q20二十根、全五十の相異なる係数値を元AS排除した。四係数体の実源と物理像・全最小多項式除算を戻し、各十五必要式への実P単元標的の正表示を追加単元冪零で全共役確認した。第200版の二十六例外も空になり、残る全閉値ではc,m,nと位相がkから一意に決まる。未展開etaの非零242次上界と両u根により候補上界を484へ改善した。全実Q/PをM単元座標へ移し、M零断面の形式商の分母を払う全正恒等式から厳密M因子だけを除いた。小さい二実式の最高係数Bezoutで直接モニックM二次を作り、実PをM一次・c三次へ、さらに導出AS単元Jを使ってc四次/k六十八次の実パラメータP単元へ戻した。全AS候補の排除・認識、全同型と全AS4は未完。
次は残る有限V零候補の排除/認識と、別readyな閉C=uのZ零を進める。V零の実c,kパラメータP単元とR一次/必要終結式五次を用いた二百万元素内の三係数profileは候補なしで非所属証明ではない。別の新nativeでは、C=uの元十七パラメータ必要式と実PをM単元座標へ505積・最高m,r,k8,25,36/39bitで写した。閉Z=二r二乗k二乗+r(k二乗和三)-k二乗-一では全r二次商/再乗算と厳密M単元内容除去が2706積・最高8,25,69/62bitでPASSし、基準必要式はM二次/r一次/k十四次となる。r二次とM二次による四係数有限代数で、低い実必要式とP標的を戻して正単元表示を狙う。QQκ[m,r]発見では理想一/P所属だが展開重みk百六十六で上限外のため採用しない。旧120秒/次数百停止を延長しない。properZ零V単元/openVZ/C=u残余/他親・全AS4もOPEN。

## 第202版：C=u閉Z零の全閉元AS排除

C=uの閉Z=二r二乗k二乗+r(k二乗和三)-k二乗-一零を、全閉係数値で元AS排除した。第184版の実二次位相moduleからノルム・十六小行列式・実P標的を新規再生し、第190版全係数へ一致させた。物理単元Mを座標に全必要式/Pを戻し、実z一次係数=-rM/二も確認した。Zのr二次除算と全商再乗算により各源をr一次へ、厳密M単元内容で基準必要式をM二次へ下げた。最高M係数は既定単元にZ合同である全恒等式から、全閉Z上のAS単元と導いた。四実必要式と真のM/r/Mr作用を四成分表示へ戻し、十六多項式重みで実P単元のk三十六乗倍を正表示した。最後の全多項式係数は最高k百ちょうどで再生し、k単元から全閉矛盾を得た。両u根/負中山符号も保持する。残るC=uはVZ単元かつDelta零の曲線へ縮小した。残余の全AS排除・認識、全同型と全AS4は未完。
次はC=u残余VZ単元Delta曲線の元AS排除・認識へ進む。新202のZ単元性により、M座標で基準三次ノルムのM零断面（k二乗*qminus二乗*(r和一)*K三乗*Zの単元倍）が全AS上単元となる。新WIPではこの断面の単元逆元を使い、基準三次式を保持したまま他の全十四非零必要式と実Pを正にM二次以下へ戻した。全十五処理819積・最高M,r,k8,35,57/56bitでPASS、低源13はr十四次/k二十七、Pはr十九次/k三十二である。三成分係数行列の小行列式・単元内容・真のM作用、最小P単元含意を調べる。旧N座標の120秒/次数百停止を延長せず、新Z単元を使うM正則化の別の有限枠で進める。properZ零はell=pN-p+一=M*p/tの単元座標もready。properV零有限484/openVZ/他親・他形式と全AS4もOPEN。

## 第203版：C=u全閉AS候補の有限性と上界15480

C=u親全域の全閉AS候補を有限集合へ帰着し、両u根を含め各中山符号の正規化物理候補数に上界15480を得た。第202版の閉Z零AS排除により基準M三次ノルムのM零断面が全AS上単元となる。この単元を使う正しいM零断面差引き/M単元除算で、他十四実必要式と実P標的を全てM二次以下へ戻した。低源13/12/8/11の三係数行列から二つの実3minorを作り、既定AS単元内容だけを除いた二変数必要式の全次数43/60とgcd一を全係数で証明した。Bezoutにより(r,k)は高々2580対、保持した基準実モニックM三次から各対Mは高々三値、位相一意と両u根から15480となる。係数特殊値を落とさず負中山符号にも接続した。この有限候補のAS存在・十分性・全排除/認識・同型判定、およびproper親/他形式と全AS4は未完。
次は有限Cu候補の元AS排除・認識、またはproperZ零の新閉W(p,k)曲線を処理する。properZ零ではell=pN-p+一=M*p/t単元座標の全十五必要式/実P sourceを246積・最高ell,p,k4,18,24/28bitで再生済み。基準ell二次の零断面は既定単元と新p二次/k四次Wの積となる。W零で基準式をell単元で割ると一次、VZ単元なら最高係数もAS単元。Wのp二次最高係数J4=k四次-k三乗-三k二乗-k+一零の全四共役はp/ellを厳密一次解し、他必要式の非零残差の逆元を全係数で戻してAS排除PASS（別WIP、203の定理ではない）。J4単元域はW二次除算で全源p一次へ戻す実作業中。V0有限484/properopenVZ/他親・Omega/境界・他形式と全AS4もOPEN。旧停止探索の上限延長はしない。

## 第204版：proper閉Z零の新二次曲線W零の全閉元AS排除

proper閉Z零の新p二次/k四次曲線W零を、V単元の全閉係数値で元AS排除した。p=rc、ell=pN-p+一=M*p/tの物理単元座標へ全十五実必要式と実Pを戻し、基準ell二次の零断面から新Wを抽出した。p二次最高係数J4=k四次-k三乗-三k二乗-k+一零の全四共役はp/ellを厳密一次解し、別必要式の非零残差の逆元からVの仮定なしに排除した。残るW零を全p二次除算でp一次へ戻し、最高ell係数の単元性を元VZ単元との全W合同から導いた。五実必要式とPだけをmonicell一次へ戻し、真のp作用を含む十の二成分必要ベクトルから、全QQ[ell,p,k]でk八乗Pを正表示した。最高k百ちょうど/592bitで全係数一致し、未知k極なしに全閉矛盾を得た。両u根と負中山符号を含む。残るproperZ零はV零有限484またはVW単元となる。全AS認識・同型、他親/他形式と全AS4は未完。
次はproper閉Z零のVW単元域の有限候補帰着を採用する。新204W単元から基準ell二次のell零断面がAS単元となり、他十一非零必要式と実Pを全てell一次以下へ正に戻す375積/最高ell,p,k4,24,44/46bitがPASS。低源1/11/2の二係数行列の二実2minorをAS単元内容だけ除くと、全次数49/56、p/k次数17/32と19/37、560/725項でgcd一、Bezout2744(p,k)対である。基準ell二次の最高係数はVZ単元、各対ell二根/位相一意/両u根から10976候補。V零全親の有限484を加え、端点CuのV零/Z零空とC零空で接続すると、全A0閉VZ零AS候補は高々11460各中山符号になる（ready205WIP、未採用）。その後はproper開VZ単元でp=rc,c,Mの単元座標と元必要式/PのM零断面を調べ、残る曲線を有限集合へ戻す。Cu有限15480/有限候補のAS認識・全排除/同型、他親・Omega・境界・形式と全AS4もOPEN。

## 第205版：全A0閉VZ零の全閉AS候補有限性と上界11460

全A0親・全Cの閉VZ零AS候補を有限集合へ帰着し、両u根を含め各中山符号の正規化物理候補数に上界11460を得た。204のW単元を使い、properZ零V単元で基準ell二次のell零断面をAS単元とした。正しい零断面差引き/ell単元除算で、他十一実必要式と実Pを全てell一次以下へ戻した。低源1/11と1/2の二係数行列式を全係数で作り、AS単元内容だけを除いた二変数必要式の全次数49/56・gcd一を確認した。Bezout2744(p,k)対、保持した基準実monicell二次/位相一意/両u根からproperZ零V単元は10976候補以下。全V零の既知有限484を加え、CuのZ零/V零空とC零空の端点定理で接続し、全閉VZ零の11460を得た。係数特殊値を落とさず負中山符号も含む。全有限候補のAS存在・十分性/認識・排除/同型と、proper開VZ単元/他親・他形式/全AS4は未完。
次はproper開VZ単元を、p=rc,c,m=M単元座標と実monicH3で処理する。n=(m+二p-二c-三pt)/t,r=p/c、全実源2679積/最高m,p,c,k5,12,9,22/23bit。195の実H3=mu必要式4を正しい基準として追加し、そのM零断面は(p和一)*Z*k二乗*qminus二乗*Knum三乗の既定単元倍なので全AS上単元と確認した。十四小必要式だけの第一式はH3と別で、新Y非単元を含み、そのY零でM二次LC未知RをVから単元と仮定してはいけない。正しいH3基準では他十一必要式/PがM二次以下へ386積/最高m,p,c,k5,17,10,32/31bitで全係数PASS。低源1/11/2/5/6の全3minorとkernelVeroneseconicも310積/最高2,27,18,58/60bitでPASS。次はこの三変数(p,c,k)必要集合の有限性または最小P単元含意を調べる。Cu有限15480と閉VZ有限11460の全AS排除/認識・同型、他親/Omega/境界・形式と全AS4もOPEN。

## 第206版：開VZ単元の二次被覆と最高係数有限例外16830

proper開VZ単元のAS必要曲線を、最高係数共通零の有限例外を除き五つの実monicM二次チャートで全閉被覆した。実H3を正しい基準としてM零断面単元を証明し、他十一必要式/Pを正にM二次以下へ戻した。h=M/p,s=c/p=一/rの物理単元変換と、元/変換後の五つの最高係数零条件の単元同値を全係数で確認した。第一LC=p*A+Bはp一次でBが既定単元*J。J零ではsを厳密解しA=四(k差一)二乗(k二乗和一)二乗/(三(k和一))が単元なので、共通零はJ単元域にある。そこではp零断面正則化で他四LCを(s,k)必要式に戻せ、最初の二式の全次数51/55・gcd一から高々2805対となる。p=-B/A一意、実monicH3三根/位相一意/両u根からこの最高係数例外は各中山符号16830候補以下。閉VZ零11460とCu15480を加えた全A0の明示有限例外包絡は43770以下で、その外は各固定u,C,kのnが高々二値となる。残る曲線の有限性やAS十分性/認識・排除・全同型、全AS4は未完。
次はproper開VZ単元の実M三次作用も含む小moduleで元AS認識・排除を進める。新WIPでは低五必要式1/11/2/5/6の真のM/M二乗作用を、基準実monicH3三次で戻し、単元正規化は作用後に行う全十五必要ベクトルと実P三成分標的を198積/最高M,p,c,k3,13,9,33/27bitで再生した。単なる三係数rank条件/kernelVeroneseconicだけでは基準H3の根条件を落とすので、H3作用による閉包を加えた実小行列式と最小P単元含意を優先する。旧三minor+conicのQQ(κ)[p,c]発見やLCのQQ(κ)liftは120秒停止のまま延長しない。有限LC境界16830、閉VZ11460、Cu15480のAS認識/全排除・同型も未解決。全AS4OPEN。

## 第207版：全A0三次比率因子の全閉元AS排除とaκ単元化

全A0親・全CでC3=k三乗-k二乗+三k-一零の全三共役を元AS排除し、C3とaκ=(k二乗-一)C3を親全域のAS単元にした。proper開VZ単元では実H3のM零断面単元正則化と真M/M二乗作用から十五必要ベクトルと実Pを作り、三次体の全商再乗算・単元内容・係数スカラー逆元を確認した。固定十五多項式重みでDopen実PをC3の多項式倍を法として正表示し、Dopen=p*s*Kbase*Vbase*Zは元作業単元だけと確認した。閉Z零V単元では204W単元/205ell零断面単元と真ell作用から十必要ベクトルを作り、固定十重みで実Pを同じ三次体で正表示した。全三共役でV=-bκかつbκ逆元を明示しV零自体が空。開/閉ZとCu188/C零179を接続し全親を覆った。両u根/負中山符号を含む。CuだけのC3単元性をproperへ仮定転用していない。残るAS認識・排除/同型と全AS4は未完。
次はqplus=k二乗+二k-一零の全二共役を全A0親で元AS排除するready208を固定採用する。新M作用小moduleの閉二次体源は全係数PASS。proper開VZ単元ではDfull=p*s*(s-一)*(s+一)*(p*s-一)*(p+一)*Kbase*Vbase*Zの既定単元積を実Pに掛ける固定十五重み正表示が616x1036rank520のchar0Dixon/元全係数native93積/最高h,p,s,k2,8,12,11/1175bitでPASS。Dshortだけ/単元なしの失敗を延長せず、全物理単元を使う正表示で成功。閉Z零V単元も真ell作用二成分moduleの十重み正表示が120x350rank116/native61積/最高ell1,p30,k2/439bitでPASS。閉V零は200実必要式R(c,k)/H(m,c,k)の二次体最高係数逆元からc=(-223268k+99882)/782383,m=(-93681901976k+38846976500)/9239160847を全二共役で一意に戻し、基準実M二次必要式の残差が非零可逆、112積/最高k62/2596bitでAS排除PASS。未展開eta242を展開せず全商体係数で確認。これとCu189/C零179で全親qplus空を接続できる（本文/新helper/verifier/gold独立再生はまだ208WIP）。採用後はaκとqplusの全親単元を使い元位相P座標/残るproper曲線を正則化し、有限包絡43770と他親・形式のAS認識/同型へ進む。全AS4OPEN。

## 第208版：全A0二次比率因子の全閉元AS排除とqplus単元化

全A0親・全Cでqplus=k二乗+二k-一零の全二共役を元AS排除し、qplusを親全域のAS単元にした。proper開VZ単元は真M三次作用十五必要ベクトルと実Pの二次体源へ戻し、全物理単元積Dfullを掛けた実Pの固定十五重み正表示を元多項式環で検証した。閉Z零V単元も真ell作用十必要ベクトルから固定十重み実P正表示を全二共役で再生した。閉V零は200実c一次必要式とM/c双一次必要式の二次体最高係数が可逆で、c/Mの有理像を全候補で一意に戻せた。基準M二次必要式の剰余は非零可逆となりAS矛盾。未展開eta242の展開や係数一点検査を使わず、全商体係数・逆元で証明した。開VZ/閉Z/Vの全三部分とCu189/C零179で全親を覆い、両u根/負中山符号を含む。207のC3/aκ全親単元も保持する。残るAS曲線・有限包絡の認識/排除・同型と全AS4は未完。
次は新qplus全親単元を使う実P単元位相座標の正表示を分類へ使う。194実P三相一次式PS*S+PG*G+PB*bhatでPGはqplus非零定数倍なので、T=G+(PS/PG)S+(PB/PG)bhatはAS単元。G=T-aa*S-bb*bhatへ193実r/c十五二次式を741積/最高n,r,c,k4,18,10,12/14bitで戻し、全90係数・全単元分母をnative検証した。T2係数は全十五式で恒等零。T=一の同次数位相scale、S=z*B,B=bhat/T単元を用いQ/Bを[B*z2,B*z,B,z,一]へ正に戻すと、単元係数消去1489積/最高4,15,8,15/17bitでrank三/pivots[一,三,四]。先頭はzB+betaB=零、後の十二式はB*(Ai*z2+Ci)=零、Ai全てL=nrc+r2c2-rc+一で割れる。次の具体的命題はproper閉L零の元AS排除。p=rc,n=(p-p2-一)/p,r=p/cを全作業単元と後十二源へ4881積/最高p,c,k16,11,15/17bitで戻した。全Aiは零に戻り、Ci純パラメータ必要式は明示/gcd一だが三変数なのでAS排除には足りない。定数pivot行は一+B*C2=零からC2をAS単元標的にでき、z=-betaを線形pivot二行へ戻した追加必要式と組み合わせ、最小単元含意を調べる。L零ではZ=pM単元が自動でV零も含む全properを扱う。Lを未証明で単元にしない。CuL零183/C0179は既証。全AS4OPEN。

## 第209版：実P単元位相と全L零の全閉有限候補9360

全A0親のL=nrc+r二乗c二乗-rc+一零にある正規化元AS候補を、中山符号ごと両u根込みで高々9360へ有限化した。208の全親qplus単元と194実P三相一次式からAS単元位相Thetaを構成し、元十五二次式を全係数で戻す。Theta=一・B=bhat/Theta単元の正枠はrank三、L零でp=rc、n=(p-p二乗-一)/pとした十三純必要式と実C2単元標的を得る。基準c三次最高係数の新X3=k三乗+k二乗+二k+一全三閉根は固定十三重みの実P正恒等式でAS排除。真c作用をモニックc三次へ戻した二行の原始外積と二つの三minorはH2五乗と全次数40/39の互いに素な平面式を持つ。未知H2=二p二乗k(k+一)+(p-一)(k二乗+k+一)を除外せず、H2零ではp二次とc三次の六成分枠から実Pの次数34/45二ann恒等式と一変数Bezoutで全閉AS排除した。よってH2はL零上AS単元、平面1560対とモニックc三次/位相一意/二uから9360。CuL零183/C零L=一で全Cへ接合し、負中山符号も含む。X3/H2の全A0単元や全L零AS排除、AS存在/同型は未証明。全AS4OPEN。
次は新しい全L零有限包絡9360の実AS排除/認識を進める。二行原始外積wが(一,c,c二乗)を核に持つためconic必要式w一二乗-w零*w二=零を元二行の正表示へ戻す。既定単元と新L零上H2単元だけを除いた純(p,k)式はnative十九積/最高p,c,k38,0,82/66bitで得られ、原始式p二十一/k六十/1234項/全次数八十。これは未採用WIPで、元二行からの正表示/全閉利用の本文監査と新固定検証はまだない。40/39平面二式との共通支持を、二百万セル/実κ百/120秒内の小さな正表示・有限係数代数で調べる。未知κ因子を一点mod1009やQQ(κ)一般GBだけで除かない。先のwholeL零QQ(κ)[p,c]理想/飽和120秒停止は延長しない。新H2零全閉実P排除は完了しており同じ未完課題へ戻らない。L単元proper曲線/有限43770包絡/他親の実AS認識や同型は別のready対象として保持し、全AS4OPEN。

## 第210版：L零二次閉値排除とZ中心化のp七次m三次両端単元枠

全L零でA2=k二乗+k+一零の全二共役を元AS排除し、A2をL零上AS単元にした。209元十三純必要式と実P単元標的を同じ二次体へ戻し、固定十三重み（六非零）の元多項式Dold*P正恒等式を全係数確認した。親全域A2単元は仮定しない。新座標m=Z/(二p)=M/二はL零上AS単元で、全workingunit/全源/実Pを可逆c写像へ499積で戻した。実基準F0はp七次/m三次で、p最高係数は既定κ単元、p零係数はqminus*k二乗*t二乗*A2二乗、m最高係数は四p四乗*k*(k-一)*(k+一)*X3、m零係数は-qminus*(p-一)*k二乗*t二乗*(p+一)二乗*H2二乗、k零係数は-四p五乗m二乗。209X3/H2と新A2全閉排除から全てAS単元。p七次モニック全帰着とp零断面正減算/p単元除算から全源/実Pをp六次以下へ戻し、低い実P標的p6/m6/k36を得た。m零断面正減算/m単元除算は全源をm二次以下へ戻す。真m/m二乗作用も全係数で戻し、実P単元標的p11/m2/k29を得た。固定m,kごとの正規化候補は両u根込み高々14、全L零包絡9360も保持。全L零AS排除・認識/同型、L単元曲線/他chartと全AS4は未完。
次の具体的命題は残るL零有限包絡の元AS排除またはAS認識。新A2/H2単元とZ中心化p七次/m三次の両端単元枠を使い、真p/mの前後AS単元作用とp零/m零断面帰着で実P標的の最小正恒等式を構成する。実P単元標的を必要式に混ぜない。旧七c終結式のnativep-S回路は40有限選択で23源・最小p十次/κ99までで単元未達。再開するなら同じ停滞枠を延長せず、新しい非単元κ内容の正処理を入れる。具体的にはP(p,k)=a(k)H(p,k)のκ内容を取り、同じprimitiveHを持つ二源aH,bHから一変数Bezoutでgcd(a,b)Hだけを正に採用する。既知のprimitiveHの単なるκ多項式倍は弱いので除き、40選択が同じ二源の冗長倍だけで埋まる問題を避ける。全実多項式degree百/120秒/二百万セルは維持する。κ内容を無断AS単元化しない。低い閉κ因子のAS排除には、各数体でc終結式をpモニック（p0単元になるまでpを正確に除く）・F0をmモニックにした有限p/m係数代数と、標数零数体上の小行列正恒等式を使える。これは未実装案であり閉field全係数再生が必要。既存genericchar0GB120秒/κ104/大きい有界行列停止を延長しない。L単元proper曲線/有限43770包絡/他chartのAS認識・同型もready、全AS4OPEN。

## 第211版：V零共有分母平方と既知単元内容による有限候補302

全V零の正規化元AS候補上界を中山符号ごと両u根込みで484から302へ改善し、閉VZ零包絡を11278、全A0親の有限例外包絡を43588へ下げた。201の全五十閉値排除とc/M一意有理写像を全再生して保持。新e=m/cは分子κ30/分母κ25で、Cnum32/Cden33との積が元Mnum62/Mden58に正確一致する。元M二次c三次必要式の(M,c)全次数は零/二/三なので、従来非展開η242の全項から既知AS単元Cden二乗・次数66を先に除き、η176へ帰着する。七係数群と小さい分子分母を因数分解・全再乗算すると、全七積に既知単元qminus二乗*F4二乗*(k-一)三乗*B5二乗・次数25が共通する。これも展開前に除き、非展開η151の次数上界151とκ2での厳密非零値を得た。合成AS単元因子次数91だけは元多項式としてnative確認し、151/176/242次数の係数は展開していない。全ASで分母は非零、各κで物理パラメータと位相が一意、二uから302。201がQ6/Q20を全排除しており例外根を再加算しない。全V零AS排除/認識/同型、有限例外外のproper曲線と全AS4は未完。
次はV零残る302包絡の元AS排除/認識。新しい実v=一/c単元座標で、R/c=-J1+vR0はκ三十三次の最高係数が非零有理数なのでκモニックにできる。H+mR=m*(R0+J0)+cQからE=R0+J0単元、m=-Q/(vE)。基準式にv三乗E二乗を掛けた純(v,κ)必要式は疎なv三次、各実積κ94以内、単元κ内容31を除くとκ63/184項となった。実P単元標的はv四次κ68。追加元必要源11の新M一次→c四次正消去→M終結式から、v四次κ88の独立必要式もnativePASSで得た。mod1009では最初二式+E*P*v(v-一)非零の有限代数次元133だが、追加源11を加えるとunitidealになる。これは案内のみ、char0排除は未証明。三源の固定正表示D=E*P*v(v-一)のκ100/v8およびv12矩形行列は各760904/1723968cellsでrank812/813,1268/1269、候補なし/非所属でない。次は実κ三十三次モニック式で三必要源とPを先にκ三十二次以下へ全native正剰余し、vは実逆c座標のまま保持して小さい局所化単元回路を調べる。補助逆元zを使うなら既証実AS単元Dの正規局所化zD-一とし、元多項式恒等式の実v/κ/z次数百・二百万セル/120秒を守る。κのrename/chunkingで上限を迂回しない。L零9360の全閉両端単元枠、他曲線/有限例外43588/他chartのAS認識・同型もready、全AS4OPEN。

## 第212版：V零の全閉AS排除と全親V単元

全V零の元AS候補を全閉係数・全C・両u根・負中山符号で排除し、全A0親のVをAS単元と確定した。201の全五十閉値排除と元Q/Pを全再生。元源11をM二次モニック/c四次必要式で正に戻してMを消去し、独立なc四次κ88必要式を得た。実単元座標v=一/cでは、R/cはv一次κ33、基準式へv三乗E二乗を掛け既証単元内容31を除いた式はv三次κ63、追加源11はv四次κ88。実P単元Tはv四次κ68。固定三重みずつのchar0元多項式恒等式sumWijFj=ann20/21(κ)*T*v*(v-一)を全係数再生した。ann二十次/二十一次の全41平方Sylvester行列det837mod1009、全有理分母可逆ゆえ標数零resultant非零で共通根なし。これは有限κ点のAS検査でなく係数行列式の厳密証明であり、全閉V零ASと矛盾する。CuV零191/C零179を接合。従来V零有限302を全排除へ強め、閉VZ包絡10976、全A0有限例外包絡43286へ改善した。包絡外のproper曲線/残るZ零/L零/AS認識・同型/全AS4は未完。
次は全親V単元を使い、閉Z零の残る10976包絡を元AS排除/認識へ進める。205のell単元正則化済み十一必要式は全ell一次、実Pもell一次である。最小源1はell/p/κ次数1/9/17、そのκ十七次最高係数は非零有理数倍(2p-一)四乗(p+一)五乗で全域AS単元と新しく確認した。これを実κモニック枠にし、源11/他低源/Pの正除算または小さい正係数行列から、二ann・全閉単元回路を調べる。実κ次数百/p次数百・二百万セル/120秒を守り、未知高次annを逆にせずκrename/chunkingで回避しない。既存Z零W零排除204、全L零有限9360/両端単元枠、他のproper曲線/有限例外43286/他chart・AS認識・同型も保持し、全AS4OPEN。

## 第213版：Z零の係数十七次単元端枠と双次数・位相上界2488

全親V単元を使い、全Z零/VZ零の正規化元AS候補上界を10976から2488へ改善、全A0有限例外包絡を34798へ下げた。205の元Z源/W全閉排除/ell単元一次正則化/実二minorを全再生。最小必要式R=r1*ell+r0はκ十七次最高係数(2p-一)四乗(p+一)五乗/六、κ零断面-ell*p四乗(p+一)/二十四がともにAS単元。明示的係数環QQ[ell,p,(ell*p*(p+一)*(2p-一))逆]上でκ十七次モニック必要超曲面の自由階数17とκ逆作用を全係数確認。残る十必要式と実Pの全十一源を正除算でκ16以下へ戻した。基準ell二次とRの全正終結式から新Fのp/κ次数15/30、既存実minorGは17/32でgcd一。P1掛けるP1の交点公式で全閉(p,κ)は990対以下。Rの位相LC非零ならell一意、LC零なら定数係数も零で、両係数9/17と7/15・gcd一から退化ペア254対以下、そこもモニックell二次で高々二位相。従って三つ組は990+254以下、物理パラメータ/正規化位相一意と両uで2488。CuZ零202/C零179/V零212を接合する。AS存在/同型類数やZ零AS全排除は未完。
次はZ零残る2488包絡の元AS排除/認識。全四ell一次源の全交差minorを使う六つの低い純(p,κ)必要式（新基準終結式F含む）は、mod1009で既定単元積Dを局所化するとunitideal。ただし非局所化商は長さ70、D四乗のmod正表示重みはp139超でnative次数百を超え不採用、D一/二乗の小矩形候補もrank増大で未解決。旧QQ全unitGB120秒停止は延長しない。現在は元六必要式の全native正S対・既証単元内容除去・係数表cacheによる有界Buchberger回路を進め、全実変数百/40000bit/120秒を保持する。単元に達した場合だけchar0全閉排除を採用。未達なら新κ十七次枠/κ逆作用による低い局所化回路、またはreadyなL零9360/開proper曲線へ進む。未知r1を単元として逆にせず、全同型/他chart/半単純・単冪接合も保持、全AS4OPEN。

## 第214版：Z零の一変数三十次単元端枠と交点重複度上界1980

全Z零/VZ零の正規化元AS候補上界を2488から1980へ改善し、全A0有限例外包絡を34290へ下げた。213全実行を205全実行/元Q/P/W全閉排除/κ十七次全十一源/gcd/双次数まで全再生。新scalar F(p15κ30)のκ三十次最高係数は16(2p-一)六乗(p+一)九乗、κ零断面4p八乗(p+一)三乗で、ともに全Z零AS単元。係数環QQ[p,(p*(p+一)*(2p-一))逆]上で位相ellを除いた必要超曲面の自由階数30・κ逆作用・全31係数を確定し、元四ell一次源からの全五交差minorを新規正再生してκ29以下へ戻した。F/Gの全P1掛けるP1交点重複度は990。位相LCが零のAS点では定数係数も零なので、基準ell二次終結式の実恒等式raw=scale*U*FとU単元性からFは局所極大イデアル二乗に入る。Gと合わせた局所交点環の余接次元が一以上ゆえ長さ二以上で、最大二位相もその交点重複度以内。非退化位相も一意なので全三つ組数は990以下、両uで1980。従来の退化254追加を不要にした。CuZ零202/C零179/V零212へ接合。全Z零排除/認識・同型/他曲線/全AS4は未完。
次は新212の全親V単元を、readyなL零の残る9360包絡の元AS排除/認識へ実際に適用する。L零ではp=rcなのでc*V=aκ*p-bκ*cが実一次式であり、全C/全閉V零排除により全L零ASでこの式は単元である。209の元十三scalar必要式と実P単元Tへこの新単元を組み込み、元全式のmod案内・真c作用/中心化p七次m三次枠から全char0正表示を探す。従来のV未使用のL零κ係数探索を上限延長で再起動しない。Z零のκ30/p一変数moduleは新しい数学的枠として保持するが、Hermite試作はp次数100企図で停止しAS排除とは未採用。交互生成/逐次Euclid/任意上側簡約のskipでもrank五までで別の115次企図、逆κ作用版も143次企図で止まり、係数chunkingやκrenameで迂回しない。全Z零1980/有限例外34290/開proper曲線/他chart・AS認識・同型/半単純・単冪接合もOPEN。

## 第215版：全proper親の実単元t・Vと階数六の係数代数

全proper元AS親を実単元t=κ二乗+一とv=Vを保持する階数六の係数代数へ全域帰着した。元κは変数として残し、Q2=κ二乗-t+一と実VグラフF=κ*((r-一)*(t二乗-四)-二t)-t*((t-二)*r+(t-一)*(t+二))-vを全係数確認。194元H3をQ2で戻して二r二乗t二乗n三乗Fを加えると、n三次LCが係数環の既知単元-二r二乗t二乗vとなる。R=QQ[r,c,t,v,(r*t*(t-一)*v)逆]上、Q2とモニックn三次の三角形の商は基底一,κ,n,nκ,n二乗,n二乗κで自由階数六。193全実行と194全実行、元十五Qからの実P単元位相を新規再生し、元全90係数/全16必要式/実主Pパラメータ単元を全n二次κ一次以下へ正還元した。真n/κ作用の全六列、NK=KN、K二乗=(t-一)Iも全係数確認。未知先頭係数Dやパラメータノルムを逆にせず全閉値を含む。元κ次数budget二deg_t+六deg_v+degκを全多項式で百以内と確認し最大49、κ改名/chunkingでない。全閉fixed(r,c,t,V)proper正規化ASファイバーは両u込み12/sign、fixed(r,c,V)では36/sign。実Vグラフ/他必要式/実P単元/全workingunitをさらに課す必要がありAS十分性・全proper排除・同型・全AS4は未完。全Z零1980/有限例外34290は保持。
次は全proper親の元十四必要式と実P単元の全閉AS排除という実命題へ、新しいR上自由階数六の係数加群を適用する。mod1009では元十四式+zP*P-一だけでunitideal/30.202秒、既証全親単元Dも加えてunitideal/34.838秒だがchar0排除は未証明。QQ全unitGB、ordinary元IのP冪所属modGB、modP-onlyliftはいずれも120秒停止し延長しない。実PはQQ[n,r,c,κ]で1589項の既約式、一つの必要式による単独除算では零でなく、六基底必要式の既知単元内容除去でも単元には未到達。まずFを含む元必要式の真n/κ作用で係数環上の小さい正単元回路・P冪所属を探し、normPや未知係数を勝手に単元としない。元κ/rの重み付き次数上限と全パラメータ百/40000bit/120秒を保持。readyなL零w=一/(cV)κ六次枠（全十三元Q/Pのκ五次化と真κ作用はnativePASS、三小matrixは候補なし）、C=u有限15480、Z零1980、有限例外34290、他chart/全同型/AS十分性/半単純・単冪接合も保持。全AS4OPEN。

## 第216版：実Delta零Z単元部分の先頭係数零排除と階数二

proper親のDelta=(r-一)*(t二乗-四)-二t零かつZ非零の全閉元AS候補で、第206版第一h二次必要式の先頭係数が単元と証明した。p=rc,h=M/p,s=C/R,t=κ二乗+一、C=t二乗-四,R=t二乗+二t-四を使い、先頭係数は(κ-一)*R二乗*p二乗*J、J=A(κ)p+B(κ)。両十二次A/Bの全BezoutからJ零ではA/B単元かつp=-B/A。五元必要式の固定QQ正結合が実P単元に一致する全恒等式でこの閉部分をAS排除した。従ってDelta零Z単元全体が第一モニックh二次の単一チャートとなり、基底一,hの自由階数二で元H3と必要式・P計十二式/真h作用を全h一次以下へ正還元した。真h行列の二次関係全四成分を確認。固定(p,κ)または(c,κ)の正規化候補は両u込み四/sign。J単元性を全properへ延長せず、Z零1980/有限例外34290/全AS4OPENを保持。
次は新しいDelta零Z単元の自由階数二枠で、元h一次必要式二本の正2minorと実P単元を使い、この部分全体のAS排除/認識を進める。低源11と2/5/6のprimitive外積はκ最高三十九+四十六以下から始め、新J/R/p等の単元内容を展開前に除く。未知のh一次先頭係数を単元にせず、その零の全閉境界も元必要式/Pで処理する。J零閉部分は採用定理を使う。Z零1980、Cu15480、L零9360、有限例外34290、Delta非零の全proper親/他chart/全AS十分性・同型/半単純・単冪接合/全AS4はOPEN。

## 第217版：実Delta零全閉候補の有限性と位相交点重複度

properDelta零Z単元の全閉元AS候補を、両u込み1420/sign以下の有限包絡へ帰着した。216階数二枠の原始h一次必要式から、Nec2=-(三κ+七)L,Nec6=(三κ+一)L,L=-(Nec2+Nec6)/六を全係数確認し、未知二因子を逆にせず共通必要式Lを得た。源11と5、およびLと5の実外積を既証基底単元だけで除くと、p/κ双次数七/53と六/56の互いに素な二式となる。P一掛けるP一の全閉交点長さ710を使い、三一次式が退化する基底点では二式が局所極大イデアル二乗に入るため局所Artin長さ三以上。モニックh二次による位相二根を交点重複度へ吸収し、710*両u=1420とした。既存全Z零1980でproperDelta零全体3400。旧有限例外34290に新Delta零Z単元を加えた拡大例外35710を得て、その外ではDelta非零。35710は旧34290部分集合の上界改善ではなく例外和集合の上界である。AS十分性・実排除・同型・全AS4は未完。
次は有限化したDelta零Z単元1420包絡の実AS排除を進める。低P37のh一次標的から源11とのscalar Uを作り、未知h一次LCを単元にせず、U二乗の正所属とそのLC零閉部分での既証基底単元Dの正所属を調べる。両方を全QQ元恒等式として得た場合だけ全域排除へ接続する。有限体rankや候補なしを結論にしない。別のreadyな進路は拡大例外35710の外のDelta非零Vグラフからκを正に消去して全proper開曲線へ進むこと。Z零1980、Cu15480、L零9360、全有限包絡の認識/AS十分性/同型、他chart、半単純・単冪接合、全AS4はOPEN。

## 第218版：全properDelta零Z単元のAS排除とDelta単元

properDelta零Z単元の全閉元AS候補を二つの固定QQ正恒等式で全て排除した。216の原始h一次必要式から実P単元標的をh一次p六κ37へ下げ、源11との外積からscalar U(p七κ44)を作った。六元scalar必要式の固定正結合がUに一致し、元橋Gamma*U=a1*Tlow-Tlow一次係数*Nec11とTlow単元から全ASで源11のh先頭係数a1零、定数a0零を強制。独立の四scalarの固定正結合は既証基底単元十七個の実積Dに一致するため矛盾。未知h一次先頭係数やUを単元とせず全閉値を処理した。従って全properZ単元でDeltaはAS単元。残るproperDelta零はZ零有限包絡1980へ入り、追加1420包絡にAS支持がないため旧有限例外34290のままで、その外をDelta非零にできる。Z零やCuへDelta単元を延長せず、全proper分類/全AS4は未完。
次は残るproperDelta零Z零の全閉AS排除を進める。Z式とr=R/Cを合わせた実必要式Q=(二p-一)*(p+一)*(κ四乗+四κ二乗-一)-四p二乗=零を元恒等式から確認する。214のZ零上ではp,p+一,二p-一が単元なのでQは元κのモニック四次となる。元F/Gと五actualellminorをκ三次以下へ正還元し、真κ作用四基底と既証単元標的κ冪を使う小い一変数p係数行列で実正単元恒等式を探す。未知のQ定数やR-二を逆にせず、実κ/p次数百と120秒/二百万cellsを保持。これが排除できればDeltaを全properAS単元へ延長できる。別のreadyな全properZ単元課題は新Delta単元で215実Vグラフのκを解き、基底hypersurface上自由階数三へ全90Q/必要式/Pを正に戻すこと。Z零1980/Cu15480/L零9360/例外34290の認識と同型、全AS十分性/他chart/半単純・単冪接合/全AS4OPEN。

## 第219版：全properDelta零のAS排除と全properDelta単元

残るproperDelta零Z零の全閉元AS候補も実κ四次枠の固定QQ正単元恒等式で排除し、218のZ単元部分排除と接続して全properDelta零AS空を証明した。物理恒等式2p*(Cp-Rc)+R*Z=t*Q、Q=(二p-一)*(p+一)*(κ四乗+四κ二乗-一)-四p二乗が必要。214全Z零上のp,p+一,二p-一単元でQは元κモニック四次。元F/Gと五実ellminorを全κ三次以下へ正還元し、真κ作用四冪から28必要式を得た。Zに依存しない既証純κ単元十二個の積Kはκ32、その三乗を実κ96のまま正還元した単元標的T(p40κ3)が、固定一変数p重み28個（非零八個）の正結合に一致。従ってDeltaは全proper元AS候補で単元となる。Cu端点へ延長せず、Z零の他部分1980/有限例外34290/全proper分類/全AS4OPENを保持。
次は新しい全properDelta単元で215実VグラフF=κ*Delta-U-vのκ=(U+v)/Deltaを解き、基底hypersurface (U+v)二乗-(t-一)*Delta二乗=零上の自由階数三へ全90元Q/16必要式/実P/真n作用を正に戻す。実prototypeはwork/A_zero_global_Delta_unit_kappa_graph_free3_source_probe.json、18.787秒/566積/最高n,r,c,t,v,κ3,20,7,25,5,2/49bit/元κ重み54で全係数PASS。元κを残した線形graph/Q2同値恒等式、全単元分母、モニックn三次と三基底、固定(r,c,t,V)両u込み六/signを独立gold/本文で採用する。その後、この三次係数加群と基底式を使って全proper元必要式+実P単元の実AS排除を進め、未知係数やnormPを単元にしない。Cu15480/Z零他部分1980/L零9360/例外34290の認識、全AS十分性・同型/他chart/半単純・単冪接合/全AS4OPEN。

## 第220版：全proper実κグラフと基底hypersurface上自由階数三

全properDelta単元219を用いて元VグラフF=κD-U-vを解き、実κ=(U+v)/Dと基底hypersurface G=(U+v)二乗-(t-一)D二乗へ全閉帰着した。D二乗Q2-F*(Dκ+U+v)=Gを元κを残して全係数確認。B=QQ[r,c,t,v,(r*t*(t-一)*v*D)逆]/G上、215補正モニックn三次の像はモニックのままで、基底一,n,n二乗の自由階数三となる。全90元位相Q係数/16パラメータ必要式/実P単元/真n作用三列を全n二次κ零以下へ正に戻した。全分母は既証基底単元のみ。元κ重み二t次数+六v次数+κ次数最大54、元r重みも百以内。未知ノルムを逆にせず、Gは方程式として課す。全閉fixed(r,c,t,V)proper正規化ASファイバーは両u込み六/sign、fixed(r,c,V)旧36保持。追加必要式・物理単元・P単元は依然必要で、AS十分性/全proper実排除/同型/全AS4は未完。
次は全proper元必要式+実P単元の全閉AS排除/認識を進める。基底Gをvモニック二次として全元必要式/Pをv一次化し、全物理単元像を加えた単元pivot試行は初期零本で停止済み、同profileを延長しない。別の小さい元源は206のh=M/p,p=rc,s=一/rでの全h二次必要式（ONLY Z単元）。新Delta_s=sDelta、qplus、C3単元を加え、h三次両端単元から全真h作用を三基底へ再生したが初期単元pivotは零本。現在は元H3/十一必要式/実P逆単元graph/新Delta_s逆単元graphによるchar0固定正恒等式を120秒で探索し、出力があれば全実変数百と40000bitでnative再検証する。未知係数/ノルムやZ単元条件をZ零へ転用しない。Cu15480/Z零他部分1980/L零9360/例外34290の認識、全AS十分性/同型/他chart/半単純・単冪接合/全AS4OPEN。

## 第221版：Cu実Delta零全閉AS排除とregular親全CのDelta単元性

C=u自身の元必要式から、実グラフDelta=(r-一)*(t二乗-四)-二t零の全閉元AS候補を排除した。同名の旧190行列式とは区別する。Ccal=t二乗-四,Rcal=t二乗+二t-四とすると(tr-t-二)Ccal-tDelta=八なのでCcal/Rcal単元、r=Rcal/Ccal。物理単元y=m*Ccal*Rcal/(t*(Ccal-二κ))を使い、202元必要式13/12/8/11/3と真y作用を八本の二次式へ正に戻した。固定四組のQQ[κ]正重みからκ33/34/33/32の四必要式を導出。その実二minorは余因子恒等式でκ98のscalar必要式となり、既証純κ単元26次内容だけを除くと二本のκ72必要式を得る。全係数144行Sylvester行列式がmod1009で704なので標数零で互いに素、共通閉根がなく矛盾。219全properDelta零空と179C零空へ接合し、同じregularA0D1親の全CでDeltaAS単元を確定した。Cu全体15480/全proper/全AS4の分類は未完。
次はCu全閉有限15480の全AS排除/認識を自身の元202Q/Pで進める。新221のDelta単元をCuにも使えるが、properのc-一分母や一意位相表示を端点へ転用しない。Cu自身のm=M=t(n+三r)-二(r-一)三次両端単元を保ち、物理h=m/r,s=一/r等の小座標で元必要式/P/全workingunitを再生し、追加Delta単元を使う新しい全閉正恒等式または必要式係数加群を試す。旧properHps三つのlift/SAT120秒停止、Cu閉DeltaのoverbudgetCAS重み/Euclid/Dixon/lowbasisCAS停止を延長しない。今回の成功した方法は四本の有界正結合と二実scalarminor/全係数Sylvesterであり、未証明の加群GB一致や高次数終結式展開を要求しない。Cu15480/全proper/Z零他部分1980/L零9360/例外34290、AS十分性/同型/他chart/半単純・単冪接合/全AS4OPEN。

## 第222版：Cu全閉先頭係数単元とモニックr十四次枠

C=u全体の元203scalar必要式F(r十四κ36),G(r二十二κ48)から、先頭係数の未処理因子f三=κ三乗+二κ二乗+κ+六、f五=二κ五乗+κ四乗-二κ三乗-四κ二乗-四κ+三の各閉部分を全AS排除した。各二本の固定QQ[r,κ]重みについてW零F+W一G-Qf=一を全係数再生、全rと全共役κを一度に処理した。従って両fは全Cu AS単元であり、Fのr十四次LCは既証純κ単元の積となる。純κ単元基底環上、Fをモニックにした商は基底一,r,...,r十三乗の自由階数十四。全十五係数と真r作用全十四列の再構成を確認した。固定κの正規化元AS候補は両u込み84/sign以下、Cu全体の旧15480包絡も保持。追加r依存単元による局所化後のrank十四維持や未知Vノルム単元性を主張せず、全Cu/全AS4の分類は未完。
次はCu全体15480の元AS排除/認識を続ける。全CuHS元必要式/実P/全物理単元SATはmod1009でunitideal一だがchar0のP逆付き五変数とP逆省略四変数は各120秒停止、同入力を延長しない。新H3-Nec13実五行終結式s23κ55は元必要式だが、旧四minor/conicへ追加したmod純パラメータSATもGB78でunitideal一ではない。新222モニックr十四次でGを正除算すると三段までr十九κ95/分母κ45、次の積κ117で停止し、上限を変えない。次は純パラメータ有限支持のκ投影と小さい係数体の閉排除、または有界正結合を使う。F3/F5閉例外は解消済みなので再処理せず、元κ100/40000bit/二百万cells/120秒を保持する。mやn等の単元から未知ノルム単元を推測しない。Cu全体/全proper/Z零他部分1980/L零9360/例外34290、AS十分性/同型/他chart/半単純・単冪接合/全AS4OPEN。

## 第223版：全properZ零の物理Delta単元四次と自由階数四

全properZ零で物理Q四=(二p-一)(p+一)*(κ四乗+四κ二乗-一)-四p二乗がAS単元と証明した。全物理恒等式t*Q四-二p*(Cp-Rc)=RZから、Z零ではQ四=(二pc/t)*Delta、219全properDelta単元性が使える。新物理q=Q四を単元基底に取り、基底QQ[p,q,(p(p+一)(二p-一)q)逆]上でQ四-qをモニックκ四次にした商は自由階数四。214元F/Gと五実ellminorを全κ三次以下へ正還元し、真κ零〜三乗の28必要式と真κ四列を全係数再構成した。κ定数係数や未知κノルムを逆にせず、Delta零限定の追加単元も流用しない。固定(p,Q四)の正規化AS候補は両u込み16/sign以下。二変数p,q基底での枠であり、旧p一変数の三十次枠との基底次元の違いを区別する。全Z零1980/有限例外34290は保持し、全Z零実排除/全AS4は未完。
次はproperZ零全閉有限1980のAS排除/認識を新四基底で進める。元七scalar必要式の28真κ行をQQ[p,q]の四係数加群にし、既証global純κ単元の実積と基底単元p(p+一)(二p-一)qから正に作る単元標的を使う。κ四次の定数/未知ノルムは単元にせず、必要なら実ell二次の位相と元P単元を追加する。Delta零だけのR/κ二乗+三/P三等を全Z零へ転用しない。Cu全体15480は実n/位相加群/native単元標的と全停止をWIPへ保存済み。元n純parameter単元SATのmodstdは一だがmodliftstd1792MiB実上限/char0liftstd120秒停止なので同入力延長しない。Cu/properZ零/全proper/L零9360/例外34290、AS十分性/同型/他chart/半単純・単冪接合/全AS4OPEN。

## 第224版：全Z零の元AS候補排除と親全域Z単元性

全properZ零を新しい物理位相y=ell/(κK)と小さい一次必要式で全AS排除し、CuZ零202/C零179へ接合して同じregular親の全CでZ単元を確定した。元204Q/Pを全新規再生し、実K単元で尺度を変えると基準式はy二次p三κ六。元源13と12の差を既知単元だけで除くとL=ay+b、y一次p二κ四、b=-(二p-一)(p+一)(κ-一)(κ二乗+三)となる。κ二乗+三零ではLとy単元から三p二乗+p-一零が必要で、二つの固定QQ重みの全元恒等式が一を与え閉部分を排除。そこで初めてκ二乗+三とaを全properZ零AS単元とし、実Qと源1/11から三scalar必要式p六κ14/p九κ19/p13κ27を導く。実Pからのscalar単元Tに対し三つの固定QQ重みでsumWiSi=B*Tを全係数再生して矛盾。旧Z零有限1980の支持を除き例外包絡を34290から32310=15480+16830へ改善。V単元212と合わせ全親VZ単元。全Cu/全proper開曲線/AS十分性・同型/全AS4は未完。
次は全Cuの有限包絡15480のAS排除/認識へ進む。全CuでV/Z/実graphDeltaと222純κ先頭因子が単元だが、未知ノルムやproperの新LをCuへ転用しない。Cu自身の元202必要式と実Pを物理nまたはM三次へ正還元した既存WIPから始め、今回Z零で有効だった元源12/13等の数値差と既証単元内容の除去により低次数の真の必要式を探す。すべて元CuQ/Pへ全再乗算する。新しい一次先頭係数が出たら零の閉部分を先に処理し、単元と証明後にだけ反転する。同じ停止済みCu SAT/char0lift/prime数や予算を延長しない。別のready領域は全proper開VZ単元で全193/194元源の低次数差を使う実排除/認識。全Cu/全proper開曲線/L零9360/有限例外32310/AS十分性・全同型/他親・他形式/半単純・単冪接合/全AS4はOPEN。

## 第225版：全Cイコールuの元AS候補排除と親全域proper帰着

全閉C=uの元AS候補をCu自身の元n三次・必要式・実Pから全排除した。元202Q/Pを全新規再生し、元源9/10/3/14を既証単元LCのn三次で正還元。源10と9の数値差からL=a*n+b、n一次r二κ四、源14と3の差からn二次r八κ15の低い必要式を得た。二固定QQ[r,κ]重みでWA*a+WB*b=二κ*(r-一)*Kを全再乗算、右辺既証AS単元なのでa零閉部分を全排除しa単元・n=-b/a一意を確定。κ二乗+三等をCu単元と仮定しない。基準Q/元源13/低二次/Pの全同次n代入と元Lへの正再構成から三scalar必要式r五κ16/r七κ22/r七κ18と実P単元Tを作り、三固定QQ重みでsumWiSi=B*Tを完全再生して矛盾。親全域でC-u単元、179C零空と合わせ全AS候補がproper。224全Z零空/全VZ単元を保持し、旧Cu有限15480の支持を除いて有限例外を32310から16830へ改善。全proper開曲線/AS十分性・同型/他親・他形式/全AS4は未完。
次は残る全proper開VZ単元の元AS候補の排除/認識を進める。225により同じregular親の全AS候補はproper、224で全VZ単元、221で実graphDelta単元である。CuのLやCuだけのf三/f五単元をproperへ移さない。元193/194の全16必要式と実Pを使い、既存fullHpsのh二次正還元または元n,r,c,κ源の数値差（特に同じ最高部分を持つ源12/13等）を既証単元内容だけで簡約し、小さい一次/二次必要式を探す。すべて元Q/Pへ全再乗算し、新しい先頭係数が出たら零閉部分を先に処理する。旧SAT/char0lift停止profile/予算を延長しない。実c/rc/M単元尺度の変更や新低源の正scalar恒等式を使う。全proper開曲線/先頭係数例外16830/L零9360/AS十分性・同型/他親・他形式/半単純単冪接合/全AS4はOPEN。

## 第226版：親全域のパラメータ単元と内在比率n/c一意性

同じregular親の全AS候補で実A=r*(κ-一)*(κ二乗+三)-二κ*(κ三乗+二κ+一)、実B=r二乗*(κ-一)*(κ二乗+三)+r*(-四κ四乗+二κ三乗-六κ二乗-二κ-六)-二κ四乗-八κ二乗+二κについてA*n+c*B=零、A/B/κ二乗+三がAS単元、n/c=-B/Aがr,κだけで決まると証明した。Cuの式をproperへ転用せずfresh193/194の全元Q/Pから再生成。全VZ単元を使うh=M/p,p=rc,s=一/r写像、源14-minus13のleadingh三次正還元から実Q二を作る。二固定QQ重みがWN*Q二+WS*S=p三*s*(s-一)*Vs*h二を与え、S=二sκ*(κ三乗+二κ+一)-(κ-一)*(κ二乗+三)零の全閉ASを先に排除。そこでQ二のh零断面が単元となる。実w=一/hへの逆二次枠で旧基準H三自体を必ず加えて正還元するとaw*w+S=零、aw=二κ*(κ-一)*(κ二乗+三)*(s-一)*Ks。w/S単元からawとκ二乗+三を単元としh=-aw/S一意、元座標全graphでA*n+c*Bを得る。全16必要式/実P/元H三を正同次代入しscalar必要式/P単元へ戻した。固定r,c,κは両u込み二/sign、固定r,κは高々六、固定r,c,t,Vは二、固定r,c,Vは十二。旧badleading2805対とp一意にn一意を合わせ有限例外を16830から5610へ改善。全properAS認識/排除・十分性・同型/全AS4は未完。
次は新しい全パラメータscalar源から全proper実AS排除/認識を進める。226で位相n/c=-B/A、S/A/B/κ二乗+三単元、全16必要式/実P/旧H三scalar像が確定した。旧H三scalarのp三次零断面はqminus二乗*S三乗単元。真の物理単元x=S/pを導入すると、x三乗*F十七(S/x)の全項はS三乗で割れ、既知単元S三乗を除いた実x三次は109項・s四κ16、LCはqminus二乗とnative九積/最高x三s七κ28/20bitで確認済み。この実κを保持するモニックx三次基底一,x,x二とQQ[s,κ]係数加群へ全scalar源/Pと真x作用を正に戻す。S/pは物理AS単元の比でκの改名やchunkingではない。全項で四dx+κdegree百とs原次数も保つ。未知x定数係数/ノルムを単元にしない。xに依存する既証physicalunitの像と実Punit標的を全再構成して低次数QQ正表示を探す。三変数p,s,κのP*B零のmod1009所属は40.922秒/GB94/dim一/maxp九s12κ15の発見のみ、同modtargetliftは120秒停止なので同profile延長しない。旧source0と旧referenceH三を落とさない。全proper/有限badleading5610/L零9360/AS十分性・同型/他親・他形式/半単純単冪接合/全AS4OPEN。

## 第227版：regular A0D1親全域の全閉AS排除

元主P単元の第一形式対角regular親A零D一、nが-一/零/三以外、u正則、内在比率κ=ikでk二乗が一以外の全AS候補を全閉値で排除した。元226の全Q/P/位相を新規再生し固定照合。物理単元x=S/pによる全十八源の全forward/backward写像、基準x三次の単元LC、元源二の低一次式L=a*x+bを再構成した。a零を先に処理し、六次Sylvesterの全QQ二重みから閉係数支持F二/F十二を得た。二次閉部分はs-一単元との矛盾、十二次閉部分は実Nec十二一つの全QQ正重みが一を与え全共役AS空。その後だけa/b単元とx一意を使い、全元必要式/Pと必須の基準x三次を二変数s,kへ正同次代入。実Pから低単元T、源三/七の非零数値和から必要Rを導き、三つの固定QQ重みでW十二*S十二+WR*R+W六*S六=M*Tを完全再乗算した。M/Tは証明済みAS単元なのでproper全体が空。225のC=u空と179のC零空へ接合し同regular親全域が空、有限例外5610も零となる。両u根と負中山符号を含む。他親・正規化境界・全被覆/AS十分性・全同型・全AS4は未完。
次は同じ元主P単元regular親の射影境界D零を処理する。元生成元の実置換J:(a,b,c,d)↦(d,c,b,a)がn,t/元巡回条件/主P単元性を保つことを元十六×十二枠と六次Pfaffian合同で検証する。nil被覆u↦一/uの下で親(A,C,D)は(D,uC,A)に移るので、D零A非零を新227のA零D非零へ戻して全閉排除する。A=D零のB点は既証全比率排除を保持。これにより非例外比率の残余親をAD単元域へ絞り、続いて一般親の実核/小行列式の閉退化を扱う。全二次/一次の正i親K4認識、n零/一の既証結論を未解決に戻さない。他親全域/正規化境界/全被覆/AS十分性/全同型/全AS4OPEN。

## 第228版：非例外内在比率の射影親境界排除とAD単元性

第一形式対角の元主P単元ASでnが-一/零/三以外、u正則、内在比率κ=ikかつk二乗が一以外の全閉射影親においてAとDがともに非零と証明した。実生成元置換J:(a,b,c,d)↦(d,c,b,a)について元十六×十二枠の全192係数、元十二巡回位相の全792係数と両変換の二乗恒等式を再生。対称六枠のdetは一で、十五独立交代係数を持つ普遍主六PfaffianでもJ合同によるP保存を全係数確認した。nil被覆u↦一/u、親(A,C,D)↦(D,uC,A)をnil平行移動込みで全係数確認し、D零A非零の全閉元ASを227のA零D非零空へ戻した。A=D零は既証全比率B点排除へ接合。従って残る全対象親はD一/A単元域に入る。両nil/両u/負中山符号を保ち、未知の再構成小行列式を単元にしない。一般A,Cの残余/全AS4は未完。
次は非例外比率の残余D一/A単元域で、全元親条件Mと元Q/PからAS支持を縮める。n一の全内在比率は既証完了なので一般源はnが-一/零/一/三以外を使える。元Mに個別単元pivotは無いが二項Bezoutの可逆な行/列変換により既知単元だけでrank六まで消去でき、W*M*T=R全144係数を4621積/最高n四u15A五C二k四/八bitでnative確認した。残る四行六列の全閉階数/低いnecessary相乗条件を調べ、未知因子を単元宣言しない。閉A二乗+一零ではGaussian両共役の元Mを作り単元pivot六まで確認、二項Cまたはn Bezoutでは先へ進まない。mod1009の三proper点でrank八は発見だけで全閉上界/AS存在を意味しない。実pivotminorの閉部分か、元QQ正表示に進む。全正i親K4認識/n零/一/反対比率排除を未解決に戻さない。一般親残余/正規化境界/全被覆/AS十分性・全同型/全AS4OPEN。

## 第229版：非例外親核の全n大域自由四源と余分な親分母の除去

元主P単元ASの非例外内在比率の残余D一/A単元親について、元十二位相の親核を一つの大域自由四源で完全表示した。線形定理は全nで成立しn/n±一/n-三を反転しない。fresh元Mを既知unitだけの二項Bezout行列変換で六pivotと二行六列Nへ戻し、五つの実minorに対する固定QQ重みが八A(u二乗+一)(u二乗-一)二乗(k二乗-一)という既知単元になることを全係数確認。これにより全閉rank下落を除く。五随伴の正結合でNの大域右逆Jを作り、I-JNのrank四projectorを元十二位相へ持ち上げた。Jの二行minor自体が大域既知unitと分かり、その補座標四つからglobal四源B四と左逆L四を構成、全M*B四=零/L四*B四=一を再生。さらに正の全144行projector恒等式と元W*M*T=Rを合成し、一-B四L四=(T*G*W)*Mを得て、係数環上/単元を保つ任意の可換基底変換で核全一致を証明した。未知の親小行列式を一つも反転せず、従来の一般親再構成極を全て除去。元十五Q/実PからのAS排除・認識/全AS4は未完。
次は新しいglobal自由四源へ元十五Qと実主Pを戻し、全非例外比率の元AS支持を縮める。未知の親minorを反転する旧generic sourceへ戻らない。新global四源を列ごとの既知単元だけでpolynomial化すると最高n四u12A七C二k三/五bit/308積/0.188秒、元M kernel/左逆を保持。元十二raw位相と実対称六C枠もfresh sourceから全再構成し、独立globalunit clearing/backwardを2178積/最高n四u14A七C二k三/七bit/1.272秒で確認した。raw総6601項、C枠総31052項。次に各元Qを実各変数百/十万項/120秒のnative積で展開し、parameterunit内容だけを除いた低い二次枠と物理的単元標的を探す。主Pの巨大展開が上限に達する場合は同profile延長せず元Cの低rank因子/真の位相単元から必要な最小の正恒等式を作る。global四源の係数環上完全性とAS十分性を混同しない。全正i親K4/n零/一/反対比率の既証分類は保持。他形式・正規化境界・全被覆/AS十分性・同型/全AS4OPEN。

## 第230版：非例外親全域の物理的対合単元と元十五式・主Pfaffianの三位相表示

全閉の元非例外AS親で物理対合β=w(v正,v負,v正,a)がAS単元と証明し、大域四源の射影位相をb一の三affine位相へ一意に正規化した。既証rankBv二とradical親(v,e)、補空間(z,a)の単元detからβ非零。元巡回全源からβ=(一-i)*(u二乗-一)二乗/(四u三乗)*(v零+二u*v四+二v七)を全係数再生。global四源の既知単元列尺度を取るとb=z三-z一-(n-一)z二-(n二乗-n+二u二乗)z零/二、det一の真phase変換になる。全十五元Qを新座標から直接native展開し全てx二一次、元源十のx零*x二係数が-十六A三乗(u二乗-一)三乗(u二乗+一)二乗(k二乗-一)既知単元と確認。実CSS主六Pfaffianも全係数展開しP=G*b二乗*γ、G既知単元/γ明示一次式を得たので元ASではγも単元。二次閉qplus=k二乗+二k-一零ではγ零/一/二係数が零、γ三=二kA二乗(u二乗-一)三乗*L*JとなりL=uA+uC+一と明示n二次Jが全共役の閉AS単元。未知親minorの局所化を増やさず、全三位相元Q/P必要表示へ接続。n一の他比率既証空を保ち、AS十分性・全排除/認識・全AS4は未完。
次は閉qplus=k二乗+二k-一の全AS排除/認識を、230の実Pから得たL/J単元で進める。新物理r=uA、ell=u(A+C)+一はAS単元、A=r/u,C=(ell-r-一)/u。J=r*n二乗+((r+一)*ell-r二乗-四r-一)*n+ell二乗-三(r+一)*ell+三(r二乗+r+一)へ下がりuに依存しないことを元座標全QQで確認。元十五Qをκ最小多項式で全商再乗算し、r/ellの全forward/backward写像をnative555積/最高n三u20r九ell三k一/16bit/2.826秒PASS。全係数u偶数乗なので真のs=u二乗へ両根を保持して降下可能。元座標の有限体加群120秒と、新座標の残余八成分加群120秒はいずれもTIMEOUT_NOT_PASS、同profile上限は延長しない。真の閉係数体でNorm/共役k↦-二-kをnative再生し既知unit Gauss一pivotまで確認したがrank九でない。現在は既知単元のmonomial列内容除去と二項Bezoutを別の有限枠で試している。未知κを改名・分割せず元u重み二ds+dr+dell百とdr+dell百も保つ。成功しなければ別の必要なPfaffian/物理単元標的へ進む。全AS認識・排除/十分性・同型/他形式・正規化境界/全AS4OPEN。

## 第231版：閉二次比率のr一・h零での単元境界排除と三次二次の六次有限枠

閉qplus=k二乗+二k-一、物理r=uA一、h=二(s二乗-一)x零+四sx一+(三s+一)b零の全閉元ASで、H=(s-一)二乗+s*ellがAS単元と証明した。元十五式を物理r/ell/sへ全forward・backward代入し、r一で実P由来J=(n+ell-三)二乗とhの元源十LCを確認。閉H零を実グラフell=-(s-一)二乗/sで戻すと、元源十の一次式からE=(k+一)s-k+三がAS単元、X=x零/bが一意になる。三つの正のx二消去からn一次必要式、実二minorからs八次必要式を作り、固定QQ重みの正結合がAS単元s+二k+一となるため閉H零が空。Eそのものだけを使い未知NormEは反転しない。七つの実先頭二minorの共役ノルムに対するQQ正単元恒等式と埋込随伴から、大域二行の元Q正結合を全十係数で再生しY=x二/bをXの大域多項式へ一意に戻した。元源十のX二乗LCは-八分の一(s二乗-一)二乗H単元なのでモニックX二次、固定親の位相は高々二点。さらに四つの元binary必要式の三つの実三minorを正随伴で検査し、それぞれn三次で純s/kのLCを持つと確認。固定QQ重みがLCの既知単元sを与えるため、全閉でモニックn三次必要式を得た。純(s,ell,k)基底上のn三次/X二次参照塔は自由階数六、真n/X作用全可換・二次・三次を再生。固定(u,ell,k)元ASは高々六点、両u込み高々十二点。n依存AS単元の追加局所化後の自由階数やAS十分性は主張せず、この枝自体の実排除/全qplus/全AS4は未完。
次は同閉qplus/r一/h零の実AS排除を、証明済みn三次/X二次の真六次代数上で進める。元十五QはY一次なので、基底一,n,n二乗,X,nX,n二乗Xと一,Yの十二成分必要moduleへ正還元し、元Qの真基底作用を生成する。純基底変数はs,ellのみ、kは実二次閉係数代数のまま。nやMの参照ノルムは未知なので反転しない。標的はD=n(n-一)(n+一)(n-三)(n+ell-三)の実AS単元冪として、純基底単元s/s±一/ell/Hだけの正重みを狙う。元全五成分module、各実五minorノルム27/50源のQQ正liftおよび別F4、元affine二位相ideal、真X二次作用四成分moduleはいずれも120秒停止として保存し同profile延長をしない。全r一h単元側/一般r/全qplus排除・認識/AS十分性/同型/他形式/全AS4OPEN。 新しい六次参照上の元15Qを一,Yの十二成分へnative還元し、真基底作用90行を試すと81行後のn二乗X作用で元u重み百を超え停止。degree capは延長しない。完全な作用群一/n/n二乗/X/nXの先頭75行は既に生成済みなので、この小さい必要moduleだけを使う。D二乗へ進まず、実AS単元Dそのもののnative標的を107積・最高s31ell五k二/175bitで確認済み。次は純二変数s,ellの75行十二成分moduleでDの固定QQ正表示を調べる。

## 第232版：閉二次比率r一のh零全閉AS排除とh単元二位相三次表示

閉qplus=k二乗+二k-一、物理r=uA一の元ASでh=二(s二乗-一)x零+四sx一+(三s+一)bが全閉AS単元と証明した。h零を仮定しfresh231全元源・閉H単元を新規固定照合。既存三binary三minorに加え、元十五Q先頭二列の実三行syzygy(一,四,j)、j六/八/十からx二を正に消去し、三つの新binary三minorを全随伴で再生。元四binaryの三つの実四Sylvesterも全最終随伴を再生し、計九つの元scalar必要式を得た。固定九QQ多項式重みの全native正結合は既証AS単元(n-三)s(s-一)ell(n+ell-三)Hに実f補正を加えたものと一致し、h零全閉が空となる。未知κノルムや先頭minorを一つも反転せず全κ共役/両u/負中山を保持。従って全r一qplus ASでh単元。真h位相変換det四sの元十五Q全forward/backwardと、源十Q零=h*x二/(四s)+qを確認し、各C=h*各Q-四s*各L*Q零という正恒等式で全十五式をx二を含まない同次三次式へ移した。b一ではx零とhの二affine位相、h単元、x一/x二の一意グラフとなる。H単元はh零限定のままでh単元側へ延長しない。全r一自体のAS排除/認識、一般r/全qplus/全AS4は未完。
次は全r一qplusのh単元側を、元十五Qと同値の二affine位相三次式から実排除/認識へ進める。新三次係数moduleのproper一有限点ではrank八/十単項式を発見しただけで全閉rankやAS存在を主張しない。h零境界に二次qの余分な射影点が現れるので、単元位相hの三乗等を正に表示する最小標的を調べる。元パラメータ単元はn/n±一/n-三/s/s±一/ell/Mだけ、Hは全r一では未知なので反転しない。大きいGB正liftを同上限で繰返さず、GFで低次数支持を選び、二百万定数cells以内の実QQ線形系と全native多項式恒等式で検証する方法を再利用する。一般r/全qplus/他比率/全被覆/AS十分性・同型・他形式/全AS4OPEN。

## 第233版：閉二次比率r一全域の元AS排除と大域r-一単元性

閉qplus=k二乗+二k-一の物理親r=uA一全域で元ASが存在しないと証明し、全qplus元ASでr-一がAS単元となる。fresh232全gold一致を新規再生した後、231のh零行正規化の対角既知単元だけを全hへ延長し、全十五行h零backmapと先頭Y係数h非依存性を確認。三つの実行差Q二+Q一/Q三-Q一/Q五+Q一は全hでx二を含まない三位相二次式となる。元十四正cubicにその真x零/h/b作用九本を加えた23cubic必要式を、旧column単元を全復元してから共通の係数基底で正規化。全230係数のcolumn逆写像をnative確認。固定23QQ多項式重みの全十係数恒等式は、既証パラメータ単元T=(n-一)s三乗(s-一)三乗(s+一)ell二乗M二乗をhb二乗の列に持ち、他列が零となる実f補正付きの全多項式恒等式に一致。columnを戻すとT*既知単元*hb二乗という元必要式の正単元矛盾。232のh単元と230のb単元を使い、H単元や未知ノルム/先頭minorを一切反転せず全閉r一を排除した。原始元kの積は実二次のまま展開し全共役/両u/負中山を保持。従って同じ全qplus域でr-一AS単元。一般rの残余/全qplus/全AS4は未完。
次は全qplusの残余一般rへ戻り、新しい既証単元r-一で元十五Qの最小正単元標的を調べる。n/n±一/n-三/s/s±一/r/r-一/ell/Jだけがパラメータ単元、Hを流用しない。新単元込みの真κ二次係数Gaussは31.972秒・2821積・最高n六s22r22ell六k二/35bitで一pivotまでの部分枠、全AS排除ではない。以前の巨大飽和加群120秒へ同profileで戻らず、飽和変数なしに既証単元積の冪をb二乗等へ正表示する最小標的、低次数元syzygy、QQ[s]係数比較と独立native恒等式の方法を優先する。真係数環/全閉値/元u重み二ds+dr+dell百/二百万cellsと全335検証を維持。一般r/全qplus/他内在比率/正規化境界/全被覆/AS十分性・全同型・他形式/全AS4OPEN。

## 第234版：閉qplus一般親のh零H零全AS排除とh零全域H単元・モニック二次位相

閉qplus一般親で真の位相h=x零+alpha*x一+delta*b、alpha=s(r+一)/(r(s二乗-一))、delta=(r二乗+(二r+一)s)/(二r(s二乗-一))をdet一で導入し、H=(s-r)(s-r二乗)+sr*ellに対するh零H零の全閉AS候補を元十五式の正の単元恒等式で排除した。従って全qplusのh零全域でHがAS単元となる。fresh233全gold一致とその232/231hash連鎖を再生して一般r物理全15Qを戻し、元Q十anchorの既知unit正規化と全135正係数恒等式、真h零写像を確認。閉H零のell=-(s-r)(s-r二乗)/(sr)から二因子単元、J=N一*N二/(s二乗r二乗)からN一=nsr-s二乗-sr-r二乗、N二=nsr二乗-s二乗-sr二乗-r四乗も単元。元XY/X二乗の二単元pivotと全75正係数恒等式の後、残13二次式は物理AS単元bで割れる正の一次必要式。固定13QQ重みと全三係数の実f補正から、既知unit T=r二乗(r-一)(s-r)(s-一)二乗N一二乗N二二乗をb列に得て矛盾した。H単元はこのh零だけで使い、基準X二乗係数-(s-一)Hを一にして元全15QをモニックX二次と十四Y一次必要式へ全75係数で等価に戻した。固定親で正規化Xは高々二つだがY一意・有限や一般h単元は主張しない。全qplus/全AS4は未完。
次は同じ全qplus h零H単元の元十四Y一次必要式から全閉Y graphまたは全h零AS排除を進める。現在は全91実Y先頭二minorをnative1832積/最高n六s18r26ell八k二/53bitで確認、個別の既知単元minorは零件。数値κ単元正規化後の相異なる53実scalar必要式を得て、GF1009全62原始minorの既知B三乗標的は零だが基準行一だけの九minorはB三乗でも非零。これは全閉rank二の証明ではない。53全源の低次数pruneは三つの実scalar源に縮小できたが、続く単元標的pruneは120.058秒停止。maskで保持された三源だけを再構成し、各因子三回までの有限pruneと全QQ正恒等式へ移る。成功ならliteral QQ正重みを求め、全κ実積/全parameter係数で単元恒等式を証明し、全閉先頭二列の右逆と元Y/XYを戻す。H単元はh零域に限る。Y graphが得られたら元モニックX二次と真X作用に全必要式を正還元し、全h零の排除または認識へ進む。一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型・他形式・全AS4OPEN。

## 第235版：閉qplus一般親h零の全閉Yグラフと位相scheme長さ二以下

全一般qplusのh零H単元域で、元十四Y先頭二列の三実minor[一,十]/[一,四]/[四,十]の固定三QQ正重みからsumWiPi=(s-一)三乗JH二乗+fQを実κ二次まで全係数で証明した。各Piと元minorの倍率は既知パラメータ単元とκ定数単元だけで、κ数値ノルムは-二/二/四。fresh234全gold一致の元15Qから先頭行/列全28逆写像と三実minorを新規構成し、weightedadjugateの正左逆を全四正規化/全四元係数で確認。元十四式への二つの正結合は全八係数でbY+g零b二乗+g一XbとXY+d零b二乗+d一Xbとなり、物理AS単元bからY=-g一X-g零bを全閉に得た。234のモニックX二次と合わせ、b一正規化の元必要位相schemeは既証パラメータ単元環上の自由二次代数の商となる。任意の係数環変換後も成立し、全閉固定親の必要位相fiber長さは非被約も含め高々二、Yと元全位相は各Xから一意。元必要schemeの自由性・平坦性・非空性やAS十分性・全h零AS空は主張しない。全qplus/全AS4は未完。
次は同じ全h零H単元で元残余Qによる実AS排除または認識を進める。大きい全30rational位相還元を延長せず、元行一/二/三/五の三単純差をh零の真二位相へ戻し、三つの小さいbinaryquadとmonic還元線形必要式を584積/最高n三s九r12ell三k二/17bit/1.326秒で構成。元三binary3minorと三4平方Sylvesterの六scalar必要式は389積/最高n六s18r22ell六k四/37bit/7.649秒PASS、GF四変数bareunit探索は120.113秒停止。実n最高次係数の真κnormをnative30積/最高s22r24k二/31bitで因数分解すると全六本がs-r因子を持つ。従って次の具体命題は閉親r=sの全h零元AS排除、またはn位相の実認識。r=sの四binaryquad knownunit Gaussはrank一、残三binary線形moduleの既知B三乗でもGF非零なのでこれだけで排除しない。全十五元h零式をr=sへ直接戻すnativeknownunit Gaussを確認し、元Y先頭syzygy追加/小さい全κQQ正恒等式へ進める。r=s全排除が得られた後だけr-sをh零AS単元とし、n最高次係数の正単元恒等式から全n有限帰着または全h零排除へ進む。一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・同型・他形式・全AS4OPEN。

## 第236版：閉qplus h零のr=s全AS排除と実nモニック六次・全閉必要fiber十二

全一般qplusのh零で物理閉親r=s(すなわちA=u)の全元AS候補を排除し、全h零のr-s AS単元を証明した。fresh235全gold一致とfresh234hash対応の元15h零Qをr=sへ実代入し、H=s二乗ellおよび閉Jの既知単元性、二つの実X二乗/XY pivot、全75正係数写像を確認。残13の物理bで割れる一次必要式の七源に固定七QQ多項式重みを掛け、全三実κ二次補正恒等式で(s-一)*ell*閉Jというb列の正AS単元矛盾を得た。新r-s単元をh零だけで使い、元三単純行差のbinaryquadから二つの実binary3minorと一つの実4平方Sylvesterの正余因子所属を実κ三次/四次まで全係数で確認。原始三scalar源の実n次数は五/五/六。その最高次係数をs/r/s-rの既知unitとκ数値unitで正規化した三源に、固定三QQ重みの全実κ二次恒等式sumWiPi=s二乗r二乗(s-r)二乗+fQを証明した。最高次係数のunit倍率を戻し、真のn一作用で次数を揃えた和nu(n)の分母n/ell非依存とn六次先頭係数一をnative確認。各固定(s,r,ell,k)のn係数代数は六次以下、n/J(n)のAS局所化後も各閉fiberの長さは増えず、235のモニックX二次/Y graphと合わせ降下した正規化(n,全位相)必要fiber長さ高々十二となる。全h零AS空やAS十分性・純base局所化後の自由/平坦は主張しない。全qplus/全AS4は未完。
次は実モニックn六の係数代数で元全h零残余をAS排除または認識へ進める。現在native新frameは六つの元binary3minor/Sylvester scalar必要式をn六で正還元し、元五次三源の真n作用を加えた九行六成分。n基底は実一,n,...,n五でありκ保存分割ではない。係数κは全実二次までnative乗算してfで戻す。全既知base単元行/列正規化と、ONE/n-三/実n(n±一)(n-三)J(n)の正規化標的を606積・最高n六s23r26ell六κ二/134bit/10.923秒で構成。n/J作用素のノルムをbase単元にせず、実n/JのAS単元性は標的多項式として保持。GF三変数(s,r,ell)六係数moduleを120秒/一GiBで実行中、出力を最初に確認する。成功なら全κ/全元パラメータのQQ正表示を探し、固定証明まで戻す。失敗なら同profile延長禁止、三元Y先頭syzygyの小binaryquadや参照n六の単元基底の実前後写像で係数表示を簡約する構造変更へ。三単純binaryquad由来六scalarの四変数GF探索120.113秒停止は保持。位相Z=二X+p bの判別式は真κnormに未知658項因子が残るためZ単元を仮定しない。全h零AS空/一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型・他形式・全AS4OPEN。

## 第237版：閉qplusの実反転と全閉h共変性・反転したn五次必要式

元生成元反転Jの真の親写像と元十二位相の全48係数戻しを証明し、全qplusでb新=u七乗A五乗b、h新=u九乗A五乗hを確定した。文字通りの位相行列Tは既知単元分母だけを持ち、三角形det=-u31乗A19乗および全16係数T反転*T=一をnative確認。従ってh零全域が全閉反転で保たれる。h零のZ=二X+bはZ新=u七乗A三乗Z、Z/bはs/r二乗倍になるがZ単元はこの版で未主張。親(s,r,ell)は(一/s,一/r,ell/r)へ移り、J/H/r-sと十三既証AS単元の像と二重反転を全確認。236の真モニックn六の全七係数を反転し、差G=nu反転-nuは真n五次必要式と確認した。実n五係数は恒等非零だがAS単元とはしない。この係数非零の親開では固定(s,r,ell,k)の(n,全位相)必要fiber長さ上界が十二から十へ下がる。係数零閉部分は旧上界十二を保持。全h零AS空/AS十分性/全qplus/全AS4は未完。
次は反転で保たれるh零閉Z=二X+b零の全元AS排除を固定証明へ戻す。元Q十はこの閉部分でn一次、LCはr/s-r既知単元とκ数値unitなのでn=(r二乗+r+一)/r-ell*(s-一)/(s-r)が一意。元15式を戻してYの既知単元一pivotを取ると、元行十由来のell一次LCもκ数値unit(二k-一)とs/r/s-一だけの単元で、ellも一意。残る純(s,r,k)scalarの三QQκ一次定数重みがHグラフ分子の既知単元倍に一致する全実κ二次恒等式をnative確認。これは固定238のfresh237全再生/元15式全正写像/二graph/三QQ恒等式/本文/独立固定が未了なので、この版ではZ AS単元を主張しない。全h零AS空/一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型・他形式・全AS4OPEN。

## 第238版：閉qplus h零のZ=二X+b零全AS排除と全閉Z単元

全一般qplusのh零で真の位相Z=二X+b零の元AS候補を全閉排除し、全h零のZ AS単元を証明した。fresh237全gold一致と元234hash連鎖から全元15h零Qを戻す。閉Z零ではX=-b/二、元基準Q十がn一次でLC=-(k-二)r三乗(s-r)/四は既知単元なのでn=(r二乗+r+一)/r-ell(s-一)/(s-r)が一意。実J像はell(r-一)二乗H/[r(s-r)二乗]で追加未知ノルムを反転しない。元15式の一つのY単元pivot後に全30正係数を戻し、残余行十のell一次LC=-二sr二乗(s-一)(二k-一)も数値κノルム一の単元なのでellが一意となる。残三つの元純(s,r,k)スカラーに三定数QQκ一次重みを掛けた全実κ二次恒等式はT+fQへ一致し、Hグラフ=sT/[r(s-一)]からTは既証AS単元なので矛盾。NormTの単元性や反転は仮定せず、全κ共役/両u/負中山を保持した。Z単元はh零限定で、全h零AS空/一般h単元/AS十分性/全qplus/全AS4は未完。
次はh零の元基準Z二次式の定数項E=r(s-r)n+r(s-一)ell-(s-r)(r二乗+r+一)零の元AS排除を新239固定証明へ戻す。E零の真nグラフ後にQ十を既証単元Zで割るとZ/b=-(k+二)sr二乗ell(r-一)/[(s-r)H]が一意。元全15式の一Y単元pivot/全30正写像から四必要scalarが得られ、四固定QQκ一次重みの全実κ二次identityが既証単元ell(s-一)(s-r)H二乗となるnative候補を確認した。元全15源2834積/最高n三s18r24ell六κ二/28bit/5.159秒、四QQunitと仮の新E単元後のmonicZ二次/逆元全三係数46積/16bit/.035秒。239fresh238全再生/gen/fixed/本文統合未了なのでE AS単元はこの版で未主張。成功後だけ全h零E単元とし、monicZ二次の定数q単元と明示Z逆元を得て、真自由二次参照代数上で小さい元binary線形必要moduleを調べる。全h零AS空/一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型・他形式・全AS4OPEN。

## 第239版：閉qplus h零の基準Z二次定数E零全排除・E単元と位相逆元

全一般qplusのh零で元基準Z二次の定数項E=r(s-r)n+r(s-一)ell-(s-r)(r二乗+r+一)零の元AS候補を全閉排除し、全h零E AS単元を証明した。fresh238全gold一致の元15式で基準Z二次の定数=-(k-二)r二乗E/四、Z二乗係数=-(s-一)H/四を全確認。閉E零ではn=(r二乗+r+一)/r-ell(s-一)/(s-r)が一意。238の既証Z単元で基準Qを割るとZ/b=-(k+二)sr二乗ell(r-一)/[(s-r)H]、X/bも一意になる。元全15式を真のn/Xグラフへ戻し、一つのY単元pivotと全30正元係数写像から四必要scalarを得た。四固定QQκ一次重みの全実κ二次恒等式は既証単元ell(s-一)(s-r)H二乗+f補正と一致して矛盾。排除後だけEを単元とし、全h零基準式をmonicZ二次へ戻すと定数q=(k-二)r二乗E/[(s-一)H]も単元。真自由二次参照代数でZ逆元=-(Z+p)/qを全三正係数で確認した。未知n/J作用素ノルムは反転せず、E二乗既証因子とκ数値norm七だけを使う。全h零AS空/一般h単元/AS十分性/全qplus/全AS4は未完。
次は新H/r-s/Z/E単元を使い全h零AS排除または認識を続ける。真monicZ二次の六元binary線形剰余と真Z作用六行の十二行二成分moduleはnative446積/最高n七s16r23ell七κ二/43bit/5.583秒で構成したがGF四変数std120.110秒TIMEOUT NOT PASS、同profile延長禁止。具体的代替は物理閉s=r二乗すなわちA=±一の全h零元AS排除。実代入は衝突単項式の係数を加算しH=r三乗ellをguard。閉全15QknownunitGaussはrank一/X二乗、1712積/最高n八s九r28ell八κ二/40bit/4.780秒。元14残余の四成分moduleはGF .200秒だが既知B二乗標的も非零でAS存在は意味しない。次はこの小四成分枠に真X作用14行を足し、monicX二次商の一,X基底とY次数一次を保った28行四成分で最小AS単元標的を調べる。全closedY graphを直接全15へ戻す別nativeは894積/最高n九s15r35ell九κ二/38bit/8.407秒だが係数大、GFstd120秒結果を確認し同profile延長しない。別の逆位相w=b/Zで基準n先頭零ではwが既知単元だけの分母で一意、元全15Q/ell一次式941積/最高n三s13r14ell三κ二/23bit/3.811秒。ell定数は-(s-r二乗)(s-r)三乗/四なので閉s=r二乗排除がその枝にも役立つ。元u重み/実κ/二百万cellsを保持し未知κノルムをAS単元とせず全元Q/P正対応を確認する。全h零AS空/一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型・他形式・全AS4OPEN。

## 第240版：閉qplus h零のA=±一全AS排除とs-r二乗単元

全一般qplusのh零で物理閉親A=±一すなわちs=r二乗の全元AS候補を排除し、全h零のs-r二乗およびA±一AS単元を証明した。fresh239全gold一致の元15h零Qにs=r二乗を実代入し、衝突単項式の係数を加算した全150分子/分母graph恒等式、Hc=r三乗ell、Ec=r(r-一)Kcを確認。Kc=rn+(r+一)ell-r二乗-r-一は既証E単元からの閉AS単元。元X二乗unitpivotの全75正係数を戻し、残十四二次式Riをb倍した十四行と、真X作用XRi-(ei*b+gi*Y)Q零の十四行を共通同次三次基底b三乗/b二乗Y/Xb二乗/XbYへ揃えた。全84真作用係数と全112行/列単元戻しを確認。元行一/二/三/四/五/六/八/十とそのX作用だけの十六源に対し、固定十六QQκ一次重みの全四実κ二次恒等式がT=r(r-一)二乗(r+一)四乗ell*Jc*Kcを第一列に持ち他三列零と一致した。列単元r+一を戻すと既証単元*(物理b三乗)という正矛盾。未知ノルムや未知minorは反転せず全κ共役/両u/負中山を保持。新単元はh零限定。全h零AS空/一般h単元/AS十分性/全qplus/全AS4は未完。
次は全h零の基準二次を逆位相w=b/Zで書いたときのn先頭零閉部分を元AS排除し、先頭単元/真n一意graphへ進める。n先頭はw*(an*w+bn)、anは既知パラメータとκ数値unitなのでw=-bn/anが既知単元分母で一意。元基準のell一次残余A*ell+BでB=-(s-r二乗)(s-r)三乗/四は新240単元なので、未知NormAを反転せず逆ell v=一/ell=-A/Bを一意に取れる。元全15式を実v冪で同次化してellを消し、全必要源をn,s,rの二成分Y一次moduleへnative1227積/最高n六s40r36ell三κ二/72bit/7.851秒で戻した。未知NormA/W/H/J/Eの逆を使わず、逆ell/逆位相/H/J/Eのhomogeneous像は実AS単元標的として保持。各単体とbase二乗、単元積とbase一乗まではGF未所属。物理重み百を保つ高冪scanは120.010秒停止だが、その完了済出力からW/H原始像の積*base三乗の標的零を得た。別の有限prune8.947秒でn依存unit因子全てを除き、s(s-一)二乗r三乗(r-一)三乗(s-r)三乗(s-r二乗)三乗*Wprim*Hprimが九つの元二成分源から正表示されるGF候補を得た。選択元行は一から数えて二/三/四/五/六/八/九/十/十一。まだQQliteral重み/全元native恒等式/241gen/fixed/本文未了で閉n先頭AS空は未主張。Wprim/Hprimは実κ依存AS単元でNormを仮定せず、Hprim=-(k+二)Wprimのtrueκ恒等式も使える。未知κ単元因子をpositive exact quotientで除き、全元係数へ戻すか、小さいQQ正重みを探索する。全h零AS空/一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型・他形式・全AS4OPEN。

## 第241版：閉qplus h零のn先頭位相単元と位相上のn一意グラフ

全一般qplus h零で、実逆位相w=b/Zを用いた基準式n先頭の零閉部分を全元AS排除し、全h零で実位相L=an*b+bn*ZがAS単元と証明した。fresh240全gold一致の元15式で基準n先頭=w(an*w+bn)と確認し、anは既知r/s-rとκ数値norm七だけの単元なので閉先頭零ではwが純s/r/kの一意graphとなる。元15式を全30正係数で戻すと基準ell一次式Aell+B、B=-(s-r二乗)(s-r)三乗/四が新240単元なので、未知NormAを反転せず逆ell v=一/ell=-A/Bが一意。全30成分の実κ四次までの正同次化でellを消し、実κ依存A原始単元をY列から除く十五の文字通り商を全κ二次positive恒等式で戻した。固定器はNormAの計算/反転/単元仮定をしない。九元二成分源への固定九QQκ一次重みは、全実κ二次でT=s(s-一)二乗r三乗(r-一)三乗(s-r)三乗(s-r二乗)三乗W原始H原始を定数列に持ちY列零となり、実AS単元TとZ単元の矛盾を得た。排除後だけLを全h零AS単元とし、元基準n*w(an*w+bn)+C(w,ell)=零からCも単元、固定(s,r,ell,w,k)で元nが一意となる。位相依存グラフであり純親基底上のmonicn一次は主張しない。全h零AS空/一般h単元/AS十分性/全qplus/全AS4は未完。
次は新しい実n先頭位相単元を用い、元全15式からnを正に消去した残余のell/位相条件による全h零AS排除または認識を進める。新nativeでは係数環を実(s,r,ell,w,k)、w=b/Zという実位相に取り、元の真n係数配列を保ってn*An+Bnという一次graphに全成分を戻した。各元行の真n次数dに対しAn冪*元Qからgraph倍を正に引き、全actualκ四次のまま係数恒等式とf補正を確認。nを他の変数へ保存するaliasではなく、実nの係数Cauchy積と実wグラフである。元全15二成分源は1528積・最高(s,r,ell,w,k)=(26,40,六,16,四)/47bit/38.323秒で全正同次化、既知base単元Gaussはrank零。次に実n先頭Anを非標的Y列からpositive exact quotientとして除くと全15商は既知base単元分母で成功し、834積・最高26,40,六,16,二/47bit/25.025秒。この商発見用の形式NormAnはAS単元とせず、今後の固定器ではliteral商の全positive戻しだけを使う。縮小後もGaussrank零、残余ell次数は定数列三/Y列二以下でell先頭単元は未証明。実n±境界/J/Eの同次像は新参照環上のAS単元標的として保持し、未知Normを反転しない。次は残余ell先頭の低次数正syzygy/既証位相単元因子のliteral商でell一次を抽出するか、より小さい元必要moduleから正unit矛盾を求める。旧n消去source全raw/quotientを保存、全h零AS空/一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型・他形式・全AS4OPEN。

## 第242版：閉qplus h零のE像ell先頭位相単元

全一般qplus h零で、実位相V=(s-r)+(k+二)r(r-一)w、w=b/Zの零閉部分を全元AS排除し、全h零で実位相L=(s-r)Z+(k+二)r(r-一)bがAS単元と証明した。元n一次基準からの正E像は既知単元倍を除いて四E原始=(s-r二乗)(s-r)二乗+sr*ell*Vであり、E原始そのものとell先頭srV/四・定数項の全てが単元になる。閉V零ではw=-k(s-r)/(r(r-一))が既知base単元分母だけの一意graph。fresh241全gold一致の元15式で基準ell一次Aell+Bと真n先頭Anを求め、正恒等式(s-r)A=(s-一)Anと241のn先頭単元から、未知Normを一切計算/反転せずA単元を得た。全元15式の真ell次数三以下を実κ四次まで正に同次消去し、実An原始単元UをY列から除く十五literal商を既知base単元分母だけで全κ二次掛け戻しした。九元二成分源への固定九QQ重みは全実κ二次でT=s(s-一)二乗(r-一)(s-r)二乗(s-r二乗)二乗U*Kを定数列、Y列を零にする。KはA*Hの正同次原始像なので実AS単元であり、T単元との矛盾で閉V零を全排除する。UやKの共役Normの単元性は仮定しない。排除後だけ全h零VとLを単元とする。全h零AS空/一般h単元/全qplus/AS十分性/全AS4は未完。
次は全h零AS排除または認識。新V単元により実位相z=(k+二)r(r-一)w/(s-r)と実q=sr*ell*(一+z)/((s-r)(s-r二乗))を取ると、z,z+一,q,q+一,q+z+一がAS単元になる。逆graph w=k(s-r)z/(r(r-一)), ell=(s-r)(s-r二乗)q/(sr(一+z)) は既知κ独立unit分母だけで、元E像はC(q+一)/四、H像は(s-r)(s-r二乗)(q+z+一)/(z+一)。これはκ保存aliasではなく明示の双方向親・位相graphである。新実(s,r,q,z,k)源では元の真n係数配列を保持し、全二方向graphと元15式を4238積・最高14/14/三/五/二、21bit、14.379秒で確認。保守的な各単項式二ds+dr+六dq+二dz百とdr+二dq+二dz百も満たす。全15のn正消去は1076積・最高22/20/三/14/四、37bit、71.324秒PASS。実n先頭をY列から除く全15positive商は542積・最高20/20/四/14/二、44bit、29.811秒、単元Gaussrank零。三つのY自由q二次と三つのq一次正結合は285積・最高24/24/三/22/二、76bit、11.174秒PASSだが先頭単元は未証明。次はこの全域moduleの正AS単元標的、または三q先頭の低次数正syzygyからqを消去する。九源四変数moduleの直接1019進二次体stdは120.074秒TIMEOUTとして保持し、同profileの上限は延長しない。次は三q二次/一次の実n先頭単元の正factor除去と、q先頭三係数の小さい正unit恒等式を調べる。GFだけではQQ証明にしない。全h零AS空/一般h単元/h非零/全qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第243版：一般qplus全h零AS排除と大域h位相単元

元の一般qplusで全h零のAS候補を全閉排除し、h=x0+s(r+一)/(r(s二乗-一))*X+(r二乗+(二r+一)s)/(二r(s二乗-一))*bが一般qplus元AS対象域全体の単元と証明した。第242版の実単元座標z=(k+二)r(r-一)w/(s-r)、q=sr*ell*(一+z)/((s-r)(s-r二乗))を用いると、z,z+一,q,q+一,q+z+一は単元。元237の可逆な実生成元反射Jは(s,r,ell,w,k,n)を(一/s,一/r,ell/r,r二乗*w/s,k,n)へ移し、この真のq,zを保つ。fresh242全goldと五段祖先hashを照合した元n一次基準を全κ三次まで正に戻し、AA*n+BBを得た。既知unit s四乗r四乗で払った反射式AJ*n+BJとの正交差は、全実κ二次でAJ*BB-AA*BJ=(一-三k)S/八 modulo f、S=s二乗(s-一)二乗r(r-一)三乗(s-r)(s-r二乗)z(z+一)二乗(q+一)。全因子が既証AS単元であり、数値因子の逆も-四(七+三k)として全共役で確認した。従って必要式二本から単元が零となって矛盾し、全h零が閉じる。排除後だけhの大域AS単元性を得て、次の元AS位相chartをh=一へ一本化できる。全qplusAS空、他κ、AS十分性・全同型・全AS4は未完。
次は大域h=一で元一般qplusの全AS排除または認識。b=beta/hも230により実AS単元であり、旧h零専用H/E/Z/s-r/s-r二乗単元を一般hへ流用しない。元234の全一般phase frameでx0=一-alpha*X-delta*bを代入すると基準はY+K(X,b)、Y係数一の大域graphになる。全15元式を正にY消去して十四の真X/b三次式へ戻し、4630積・最高(n,s,r,ell,k)=(三,12,12,三,二)/17bit/15.692秒PASS。全10実位相単項式係数の単元Gaussはrank零（1310積・最高六,22,24,六,二/36bit/21.415秒）。位相は真のX=x1/h,b=beta/h、κは元κのまま係数環に置き、phase係数配列で保存する。三次最高部分は基準h零binary K二次と元Y係数一次の積なので、二列Y先頭moduleの正syzygyから三次を消し十二以下の二次necessityへ下げる。旧235の二列minor標的はJ*H二乗を含むため、一般H単元は仮定しない。まず閉親H=(s-r)(s-r二乗)+sr*ell零を調べ、ell=-(s-r)(s-r二乗)/(sr)と大域ell/J単元からD/D0とJ分子の二実因子のAS単元性を正に導いた。元h一全15三次をこのgraphへ戻す新source2732積・最高三,15,12,三,一/17bit/5.120秒PASS、閉H零の三次位相frameもunitGaussrank零（1212積・最高六,30,22,零,二/34bit/8.049秒）。次はYを先に代入して三次化する前の元h一閉H二次frameで、既知Y単元pivotと旧閉HのXY/X二乗単元pivotを保ち、五成分以下の正necessityへ下げてAS排除または認識する。全qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第244版：一般h一の実反転基準式と閉H零の位相単元

大域h単元で正規化した元一般qplusの二本の実J反転Y基準から、a0+a1*b+E*(b二乗/二+X*(b-s-一))=零という小さい二次必要式を得た。E=r(s-r)n+r(s-一)ell-(s-r)(r二乗+r+一)。実輸送のY係数は-r/sで、五位相全係数を元15式と全48輸送へ戻した。閉b=s+一ではn=r+一+一/rが必要になる。閉親H=(s-r)(s-r二乗)+sr*ell零でこの真nグラフを用い、元15二次式のY/XY/X二乗の三単元pivotと全75正backmapから十二(一,X)必要式を得た。十二literal QQ重みの全κ二次恒等式は、X列を零、定数列をB二乗とする。B=(s-一)(s+一)r(r-一)(r+一)(r二乗+一)(r二乗+r+一)(s-r)(s-r二乗)(s-r三乗)は導出済みAS単元の積なので矛盾し、閉親H零・b=s+一の元AS候補を全閉排除した。排除後だけ閉親H零全域でL=s+一-b、斉次位相では(s+一)h-betaをAS単元と結論する。これにより真の反転不変位相t=b/Lとt+一が単元になり、Z=二X+bは既知単元分母だけのt一次グラフ、Yも基準式から一意となり、残余は元一位相必要系へ帰着する。全H零AS空・全一般qplus・全AS4は未完。
次は閉親H零の残りのAS排除または認識。L単元とE=(s-r)N1/s単元により真t=b/Lを使い、b=(s+一)t/(一+t)、Z=(r(s+一)/E)*(二(s-一)*(r(n+ell)-(r二乗+r+一))+(r-一)*(nr-r二乗-r-一)*t)を得た。κを含まない親q=sr/N1,v=s/r（第242版の位相qとは別）ではn=一+v+一/v+一/q、ell=-(v-一)(v-r)/v、Zもq/tの双一次となる。両方向chartと元J基準解の照合84積・最高q/v/r/t/k=一/三/四/一/零、二bit/.010秒PASS。元全15式を真q/v/tへ戻した一位相必要系は906積・最高四/14/13/五/二、19bit/14.710秒PASS。原κは元fのまま、各実単項式四dq+二dv+dr+二dt百を保持しκ保存aliasなし。次はq最高係数に現れる閉t=-二と残余の小さい正係数加群を調べる。閉t=-二の十四親scalar sourceはnative308積/36bit/2.466秒、単独既知unit行はまだ無し。全H零/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第245版：閉H零の真位相t=-二排除と第二位相単元

閉親H零・大域h一の元一般qplus AS域で、真位相t=b/(s+一-b)=-二の全閉部分を排除した。第244版の実J二基準式とE=(s-r)N1/s単元から、この閉部分のb=二(s+一),X=(r-一)(s+一)を正確に導いた。両グラフはnに依らないため、元の実n座標を保ち、元15二次式をell/X/bと基準Yの一意グラフへ早く戻した。十四本の親scalar必要式に対する固定十四QQ重みは全実κ二次で既知単元B二乗N1N2を与え、B=(s-一)(s+一)(r-一)(s-r)(s-r二乗)。従って全閉t=-二が元AS空であり、排除後だけ同じ閉親H零全域でt+二と二(s+一)h-betaがAS単元になる。真の反転不変位相w=t/(t+二)=b/(二(s+一)-b)はw/w±一を単元とし、逆b=二(s+一)w/(一+w)を持つ。全親H零の排除・全一般qplus・全AS4は未完。
次は同じ閉親H零の固定(s,r,n,k)上の元必要位相scheme長さ上界五を固定証明にする。真w=t/(t+二)ではX分母が(一-w)(一+w)、Y分母が(一-w)(一+w)二乗、b分母が一+wで、親分母はD/N1等の既知単元だけ。全元QはY二乗を持たずXY/Yb/X二乗以下なので共通phaseclear(一-w)二乗(一+w)三乗から十五必要五次式へ正に戻る。w無限遠の三位相は新245のt=-二グラフなので、全十四LCを固定245scalarへ未知除算なく正unit尺度で一致させられる。既存十四QQ重みとunit targetから一つの必要monicw五の存在が従う。新native候補は全元15五次と全十四LC戻し12864積・最高n/s/r/ell/k=四/17/15/零/二、18bit、15.173秒、全source20428項PASS。κは元fに保持、phaseは真の指数配列でaliasなし。新246のfresh245/独立fixed/本文はまだ未了。固定親のschemeは体上のmonic五商の局所化商なので長さ五以下だが、親環上の局所化が有限または平坦とはまだ言わない。全H零AS空、一般qplus、他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第246版：閉H零の全閉必要位相ファイバー長さ五

閉親H零・大域h一の元一般qplusで、各閉親(s,r,n,k)を固定した正規化必要位相scheme（元15Q・実J基準式・既証単元開部分）の長さが高々五と証明した。第245版の真w=b/(二(s+一)-b)はw/w±一が単元であり、X分母は(一-w)(一+w)、Y分母は(一-w)(一+w)二乗、b分母は一+wで、親分母は既知AS単元だけ。元15式はY二乗無しの二次なので共通phaseclear(一-w)二乗(一+w)三乗で全15必要五次式へ正確に戻る。w無限遠は第245版のt=-二グラフであり、記録済み正unit尺度で全十四最高次係数を固定245の親scalarへ一致させた。十四QQ重みの全κ二次最高次unit恒等式は各閉親値で少なくとも一本の五次最高次係数が非零と保証する。その固定体上でこの一本をモニック化できるので、必要schemeは五次商の局所化商となり、非被約構造を含む長さ上界五を得る。個別最高次係数を大域単元とはせず、全低次係数の巨大な重み展開、AS十分性・存在、親上の位相開部分の有限性・平坦性を主張しない。全H零AS空・一般qplus・全AS4は未完。
次は全H零の元AS排除または認識。固定親の必要位相長さ五上界を全AS空/被約性/相対平坦性へ読み替えず、全十五の明示五次から小さい正組合せ・親rank minorを得て親AS支持を縮小する。単純な既知phaseunit w/w±一の除去では全十四式の次数は五のまま（native700積/13bit/1.444秒）。実Jが親r=-一を保つため、次の具体的閉部分r=-一,H零では元二次式へ早く戻し、親単元をn,n±一,n-三,s,s±一,Nplus=s二乗+(n-一)s+一,Nminus=s二乗-(n-一)s+一に整理した。元15の三単元pivot/全135係数戻しは7498積・最高八/30/12/零/二、34bit、6.062秒PASSだが単独unit必要行なし。残余十二源は真六位相(一,b,b二乗,Yb,X,Xb)で、列の既知親unit内容を除くと各列総項数515/833/866/105/327/515へ縮小。QQ(k)[n,s]二変数moduleの全processは後続標的で120.009秒TIMEOUTとなったが、最初に完了した十二QQ重みBASE二乗・b列を回収し、全六κ二次成分をnative78積・最高n/s/r/ell/k=14/28/零/零/二、6638bit、15.850秒で正確に掛け戻した。全参照積48172項で上限内、各誤差零なので閉H零r=-一AS空の新247候補を得た。元十二六位相のs八次/純n32比較220行216関数/rank164/451440cells/inputn八でも同じunit標的をGF確認したが、標数零proofは上述literal QQ全六戻しのみを根拠とする。新247のfresh246再生・独立fixed・本文は未了なのでr+一unitは未採用。全r=-一閉部分AS空なら閉H零でr+一AS単元へ進めるが、未証明の間は仮定しない。全H零/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第247版：閉H零r=-一の全元AS排除と親r+一単元

閉親H=(s-r)(s-r二乗)+sr*ell零の元一般qplus AS対象域で、r=-一の全閉部分を排除し、同じ閉親H零全域でr+一をAS単元と証明した。大域h単元でh=一とし、r=-一ではell=(s二乗-一)/s,N1=-Nplus,N2=-Nminus,J=Nplus*Nminus/s二乗、Nplus=s二乗+(n-一)s+一,Nminus=s二乗-(n-一)s+一を正確に戻した。元15二次式からY/XY/X二乗の三既知unitpivotと全135位相係数の正戻しを取り、十二六位相(一,b,b二乗,Yb,X,Xb)必要式へ帰着。列の既知親unit内容だけを除いた源に対する十二literal QQ重みは、全六実κ二次成分でb列にB二乗、他五列に零を与える。B=s(s-一)(s+一)NplusNminus。元のb列unit尺度Uを復元すればB二乗*U*b=零となり、b大域AS単元に矛盾する。全r=-一閉部分を排除した後だけr+一単元を結論する。第246版の固定親必要位相scheme長さ五上界は保持する。H非零でのr+一単元、全H零AS空、一般qplus・全AS4完全分類は未完。
次は全H零のAS排除または認識。新r+一単元で実J商の真Cayley親rho=(r-一)/(r+一),sigma=(s-一)/(s+一),x=sigma*rho,y=rho二乗,z=N1/(sr)を使える。実Jはrhoとsigmaを同時負号にし、x/y/z/真phasewを固定。逆s=(rho+x)/(rho-x),r=(一+rho)/(一-rho),n=一+R1+z、R1=二[((x二乗+y)(一+y)-四xy)]/[(y-x二乗)(一-y)]。N2/(sr二乗)=n-一-R2単元、R2=二[((x二乗+y)(一+六y+y二乗)-八xy(一+y))]/[(y-x二乗)(一-y)二乗]。全二方向graph/実J/偶rho降下は240積・最高z/x/rho/w/k=二/四/十/一/零、九bit/.036秒PASS。元15H零quadraticの早いHorner親graph戻しは9786積・最高三/14/26/一/一、31bit/35.954秒PASS。ctx(z,x,rho,w,k)の各実単項式四dz+三dx+drho+二dw百を守り、rhoは実rのCayleyrootでκaliasではない。次は順序(T,W,B)の実J固定phasebasis、T=(二X+b)/r-s+一/s,B=b/(s+一),W=(s-r)Y/s-(s-r)*(u0+uX*X+ub*b)/(二r)を全affine四係数で証明し、元quadraticを変換する。uは244のnormalizedY_J=-(r/s)Y+u0+uX*X+ub*bのliteral係数をH零ellgraphへ戻したもの。変換detは二(s-r)/(r*s*(s+一))というunit。実Jの二つの真parentrootを同時に扱い、unit-clear元式P(rho)とP(-rho)の和/差・既知unit rhoの除算から偶必要式へ正に戻して全rho偶冪をyへ降下する。新ctx(z,x,y,w,k)で小さい正moduleを探し、座標変更だけでrevisionを加えず、元AS支持縮小/排除/認識という具体命題へ進める。全H零/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第248版：閉H零n=一+r+一/rの全元AS排除と親mR単元

閉親H=(s-r)(s-r二乗)+sr*ell零の元一般qplus AS対象域で、n=一+r+一/rの全閉部分を排除し、同じ閉親H零全域でmR=n-一-r-一/rとr*n-r二乗-r-一をAS単元と証明した。n=(r二乗+r+一)/r、ell=-(s-r)(s-r二乗)/(sr)を元実J基準差の全五係数へ戻すと、(k-一)*E*(s+一)*(B-一)*(X-r(s+一)+(s+一)B/二)=零、B=b/(s+一)、E=-(s-r)(s-一)(s-r二乗)/sというunit因子分解を得る。B/B-一単元により真Xgraphと元Y基準から一位相B三次以下の元15必要式となる。指定した三つのordinaryunitpivotだけを使い全60係数を正に戻すと、十一scalarFi*B二乗=零と、別のB+(T/U)B二乗=零を得る。U=s(s-一)(s-r三乗)既知親単元、実k依存二十項TはTB=-Uから実AS単元である。十一literal QQ重みの全実k二次恒等式はsum wi Fi=BASE*T+fQで、BASEは閉n親graphから導いた既知unit積。全Fi零と実T単元が矛盾する。Tまたはその未知k共役Normを逆にせず、Norm単元性も仮定しない。全閉部分排除後だけ全H零でmR単元を結論。H非零でのmR単元、全H零/一般qplus排除・認識と全AS4は未完。
次は全H零のAS排除または既知族認識。実J商の真親rho=(r-一)/(r+一),x=((s-一)/(s+一))*rho,y=rho二乗,z=N1/(sr)で新mRはK/[(y-x二乗)(一-y)]、K=z*(y-x二乗)*(一-y)+四x*(x*(一+y)-二y)なのでK単元。真固定phasebasis順序(一,T,W,B)の三十必要quadraticは五unitpivotと全270戻しnativePASS。列unit尺度を復元するとT(一-B)+x*C0+C1*B=零。Tinf=C1/(x二乗-y),Delta=(x*C0+C1)/(x二乗-y)=-二yK/[z*(x-y)*(y-一)*(x二乗-y)]、V=T-TinfによりV*(B-一)=DeltaとなりVもASunit。残余二十五行を真四AS単元位相(一,B,B二乗,V)へ戻した全100係数正unitframeは2290積/最高六/16/18/零/二/53bit/12.133秒PASSだが追加unitpivotなし。QQ(k)[z,x,y]所属探索は120.083秒TIMEOUTNOTPASS、上限維持。真B関係を戻した三次源は単元定数pivot一つと全正戻し4789積/最高六/18/20/零/二/62bit/18.517秒PASS、残余はBunitから二次必要式へ降るがscalar係数単元化未了。座標変更だけでrevisionは増やさない。次は真新AS単元m=mRそのものを第三親座標にし、n=(三+y)/(一-y)+mの小さいgraphで同じ元15quadraticから実J偶奇降下を早くやり直し、positive親支持縮小/排除を求める。m/x/yは真の親座標、rhoは元rの実J二重被覆root、元kの共役や記憶aliasではない。全H零/一般qplus/他k/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第249版：閉H零の非零親行列式による真閉AS支持と階数二開の位相一意性

閉親H零の元一般qplus AS全対象を、実J商の三親m/x/yにおける非零行列式detAの零集合という真閉部分へ縮小した。m=n-一-r-一/rのAS単元性248とr±一単元を使い、rho=(r-一)/(r+一),x=rho*(s-一)/(s+一),y=rho二乗,n=(三+y)/(一-y)+mという真親の全双方向graphを保持する。実Jはrhoだけを反転し、元κは固定。実J固定affine位相T=(二X+b)/r-s+一/s,B=b/(s+一),Wの単元基底に、元owner零/一/二/三/四/七の六二次式と実J像だけを正に戻して十二偶奇必要行を得る。literal三親重みは全27位相係数で三行の非零列をB/B二乗/TBだけへ戻し、全既知unit列尺度U一/U二/U六を復元すればA*(U一B,U二B二乗,U六TB)=零。第一成分はAS単元なので通常の随伴行列恒等式から全閉AS点でdetA=零が必要。許容親m四/x三/y五の厳密行列式は非零数値倍の498147-1199441kで、そのκ数値Norm4487592782非零から各κ枝で通常の形式的detAは零多項式でない。従って真開補集合はAS空で、残余をdetA零へ具体的に帰着した。後二列rank二開ではCramerでB/Tを親有理式へ戻し、元unitY基準から固定実親の正規化位相(X,Y,b)が高々一つとなる。rank後二列が高々一の閉部分ではrankAも高々一、全二minor零が必要。既証固定実親必要位相長さ五と親rho/uの代数的被覆から、この正規化必要条件スキームの次元上界は二。detAは表示行列の通常の三行三列行列式で、全展開係数検証を主張しない。全detA零/全H零のAS排除・存在・認識、AS十分性・全同型、全AS4は未完。
次は全H零ASの閉親支持detA零の排除または既知族認識。新goldの三行親多項式行列Aと既知列unit尺度U一/U二/U六を読み、後二列rank二の各2x2minor非零開でCramerのB/Tを元15Q/Pfと主Pへ戻す。まず必要式から親支持をさらに縮小するか、原候補を既知構成族へ認識する具体的含意を求め、行列式での整理だけに止まらない。未知minorを逆にするのはその非零開だけで、閉rank後二列一以下ではrankAも一以下という全2minor零条件を保持して別処理する。真rho二重被覆とu二重根・元κ全共役を失わず、AS十分性・同型認識は未証明とする。閉r二乗+一の原親n/s/r/ell/kには、真w十五quintic、小さい先頭unit標的(s-一)二乗*(-r)*N1のliteral十四QQ重み、全六係数monic五次式と元十五全四次剰余までnative資源内のWIPがある。この閉部分を新Aのrank条件と合わせて早く戻し、さらに小さいparent scalar必要式から排除/認識へ進める。原数値体rは元uAの閉根、原κは元fの根で記憶aliasではなく、未知ASunitのκまたはr共役Normをunitとしない。全detA零/H零/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第250版：閉親の全実r二乗プラス一零の排除と大域親単元

閉親H零の元一般qplus AS対象域で、実r二乗+一零の全閉部分を排除し、同じ全H零AS域でr二乗+一を単元と証明した。実rは元uAで両根を保持し、元κもfの全共役を保持する。採用249の実J固定位相と三親行へ元所有者六の二つの偶奇必要行を追加し、既存十四源から二親行の全十八位相係数を正に戻した。五行三列の共通核ベクトルの第一成分は既知AS単元なので、通常の随伴行列恒等式から選択六つの三行小行列式が全閉で必要となる。既知親単元だけを除いた六scalar必要式に対する文字通りの六QQ重みが、全未簡約κ二次/r二次で既知単元(n-一)二乗を与えることを確認し矛盾を得た。未知小行列式や親依存の未知共役ノルムを逆にせず、階数一以下の閉部分も含む。全H零AS空、一般qplus、他の比率・形式、AS十分性・全同型・全AS4は未完。
次は全H零の形式的親行列式零支持の排除/認識を継続する。新r二乗+一単元は真Cayley親のy+一単元に対応する。採用249と同じ十二源から親行十五を単独正戻しした候補は全九係数参照34496+入力17025項でPASS。四行三列の全四形式的三minorが必要となり、x三/y五の全mファイバーでは旧minorの既知親単元因子を除いたm五次と新三minorの全係数BézoutがPASS、全mのAS排除と旧必要親上界の真閉縮小を次251候補にした。新helper/input/本文/独立fixedまで251は未採用。一般親行列を単元で正規化しても全展開は元物理次数百を超えてNOTPASS、形式的全minorと小さい正の帰結を使い、上限を変えない。全四minor零の一般閉支持を元Q/Pfへ戻すか、元n/s/rの真親へ早く戻してさらに小さい必要式を得る。全H零/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第251版：四つの必要親小行列式と閉親ファイバーの全許容値排除

閉親H零の元一般qplus AS対象域で、採用249の三親行へ同じ十二元偶奇必要源から一つの正の親行を追加した。非零列はB/B二乗/TBだけで、共通核の第一成分がAS単元なので四行三列行列の通常の全四3minorが全閉で必要となる。その共通零は旧単一形式的minor零の必要親上界の真閉部分である。親x三/y五へ特殊化してmは不定元のまま保つと、旧minorの既知親単元因子を除いたm五次Fと各新minorは互いに素で、全親ゲートとも互いに素となる全係数Bézout恒等式を得た。従って当該閉親ファイバーは全許容mでAS空、元r二乗+三r+一零かつs=三r+一の全nを排除した。元r両根/u根/κ全共役を含む。Fの根は全親ゲート非零で旧minor零かつ新minor非零となるので必要親上界の真の縮小も従うが、その根をAS候補とはしない。一般minorの互いに素性や一般親次元一以下をこの特殊化だけから結論しない。全共通零部分の分類・全H零AS空・一般qplus・全AS4は未完。
次252候補は全H零の正規化必要条件chart次元一以下への帰着。四親行を真の元n/s/rへ早く戻すと同じ物理上限百で二つの必要minorを全κ二次まで展開でき、既知親単元を除いた各792項のn五次P零/P一が得られる。二つの先頭係数から既知単元s五乗r五乗を除いた二式A/Bはs六次/平面全次数八で、s先頭係数の差が数値κ単元、r二でのs一変数Bézoutも数値単元なので平面で互いに素、同時零は各κ枝で高々64点。s三/r二でのn五次二式Bézoutも数値単元なので通常の未展開n-resultantは非零、AS親の射影はその曲線に入る。曲線上の先頭係数同時非零開ではnが有限、同時零の有限親点上でもn次元高々一なので、既証固定親位相長さ五と合わせて全H零の必要chart次元一以下を導く。これは特殊化だけの次元推測でなく全式必要性・resultant・平面互いに素・全例外被覆の次元論による。新252helper/inputを作成して単独sourceを検証中、本文/fresh251 WHOLE/gen/独立fixedまで未採用。さらに追加親行十二の全九正戻しもsource原所有者六込み2.044秒PASSで、五親行と残る一変数親支持のAS排除/認識へ進める。全H零/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第252版：閉親全域の正規化必要チャートの次元一への帰着

閉親H零の元一般qplus AS全対象を含む正規化必要パラメータ位相chartの次元を、各κ枝で二から一以下へ縮小した。採用251の四親行を真の元n/s/rへ早く戻し、全十二成分の既知親単元行列戻しを確認した上で二つの必要三minorを元κ二次の全係数へ展開、既知親単元だけを除いた各792項のn五次二式P零/P一を得た。s三/r二で両五次が保たれ、一変数Bézoutが非零な数値κ単元なので、通常の未展開n-resultantは各枝で非零。全AS親のs/r射影はその曲線上となる。二式のn先頭係数から既知単元s五乗r五乗を除くA/Cは平面全次数八かつs六次で、s先頭係数の差が数値κ単元、r二でのs一変数Bézoutも数値単元となり、平面で共通成分がない。従って先頭係数同時零の親対は各枝で高々64点。それ以外ではnファイバーが有限、有限64親対上でもn次元は高々一なので、既証固定実親の位相長さ五と真u二重被覆を合わせて全閉部分を含む必要chart次元一以下が従う。単一先頭係数の大域単元性やAS十分性は仮定しない。残る曲線・有限親点上のn方向のAS排除/認識、全同型、一般qplus・全AS4は未完。
次は残る次元一必要支持のAS排除/既知族認識へ進む。採用252のP零/P一のresultant曲線と先頭係数同時零の有限64親対上のn方向を保持し、追加原所有者六からの親行十二を使う。新行の全九正戻しは一般親でreference41326+input24623項/2.044秒PASS、五親行の元n/s/r map233670積/56bit/33.636秒PASS。選択minor(0,1,4)と(1,2,3),(0,2,4)を単元除算後に772項n六次/484項n五次/1220項n六次の必要式へ戻し、P零/P一と合わせ五scalarを得た。二追加minor同時の参照と全出力が十万を超えた失敗はNOTPASS保持、全組が通ったとはしない。有限体発見ではr二の五scalar理想に既知ASunit積が入るが、三親全域ではまだ境界/例外が残る。既知単元積によるideal quotient後のr消去を発見中で、得た有限体支持を標数零証明にしない。literal QQ重み/元全κ二次の正所属、または小さい真親有限残余の認識へ戻す。未展開resultantを勝手に既約/有限平坦/AS十分とはせず、有限LC例外も捨てない。全H零AS空/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第253版：閉親全域の一様モニック六次親被覆と全閉候補上界

閉親H零の元一般qplus AS全対象のnを含む、一様なモニック六次必要多項式を構成した。係数はK=QQ[k]/f上のs/rと既知基底AS単元Sの逆だけで、追加の一般値条件を課さない。元所有者六を含む十四必要偶奇二次式から第五親行を全九係数で正に戻し、採用252の四親行と同じ単元列尺度で元n/s/r行列へ追加した。二つの新行minorと一つの旧minorを元κ二次の全係数で検証し、既存二式と合わせn次数5/5/6/5/6の五scalar必要式を得た。五つのn先頭係数から既知親単元だけを除いた五式に対するliteral QQ重みがS二乗を与えることと、同じ重みを元多項式全体へ戻して得るモニック六次関係を確認した。従って固定s/r/κの全許容閉値でn候補は高々六、第252版の有限64先頭係数例外でもn方向は有限となる。固定した実u/r/κに対する正規化n/位相の幾何学的候補は高々三十、両u根を含めs/r/κだけ固定なら高々六十。モニック被覆自体は自由階数六だが、追加AS条件を課したschemeが自由/平坦/十分とはしない。全親有限、全H零AS空、全AS4は未完。
次は残る一次元親支持の全AS排除/既知族認識、または小さい真親有限候補への帰着を進める。新monicn六次で固定s/rのn自由方向は消えたが、全親有限とはしない。巨大GFのs七乗/n七乗/r八乗三帰結の重みは元物理百次を超えるため採用不可。新しい真の実J不変親h=n-一,a=r+一/r,d=s+一/s,b=s/r+r/sを試す。a二乗+d二乗+b二乗-a*d*b-四零、c=a*b-d=s/r二乗+r二乗/sという実親関係を保持し、r二乗-a*r+一零の実二重被覆とs=r二乗*(r*b-c)/(r二乗-一)の全双方向graph/全元workingunit像を577参照/315積/六bit/.032秒で確認した。未知共役Normを単元とせず、(r*b-c)*((a-r)*b-c)=四-a二乗という既知単元積を明示導出する。元五scalarのJ-palindromic正規化を107個の真Laurent-Chebyshev恒等式で戻し、trace五必要式を元κのまま44.897秒で検証、全word参照508+五全行参照7656項。trace親物理二da+四dd+四db百を守る真座標で、κ記憶aliasではない。GF発見ではFrickeと五式の既知unit quotient後に商長さ56、先頭a五乗/h五乗/d六乗と既知b二乗Frickeという小さい有限親証拠候補を得た。全QQ重み/元全κ二次nativeまで有限性は未採用、trace親fullunitdivisor最小化と小さい正帰結を求める。全H零AS空/全親有限/一般qplus/他κ/全被覆/AS十分性・全同型/他形式/全AS4OPEN。

## 第254版：閉親全域のr二乗+r+一のAS単元性

閉親H零の元一般qplus AS域でr二乗+r+一零の全閉部分を排除し、同じ全H零域でr二乗+r+一をAS単元と証明した。採用253の元五必要scalarに対する五literal QQ重みの全多項式恒等式が、元κ関係と当該実r関係を法としてn三乗を与える。元のn単元に矛盾するため全閉部分がAS空となる。元r両根と元κ全共役を保持し、未知parentNormや係数別必要性を仮定しない。排除後だけ新単元を追加する。真trace a=r+一/rのa+一単元を得る。全親有限、全H零AS空、一般qplus、全被覆・AS十分性・全同型・全AS4は未完。
次は残る真親曲線の全AS排除/認識または有限帰着を進める。真tracea±一の新ASunitと五元scalarを使い、一般rを不定元のままmRnum三乗へ帰結する正恒等式や非零r多項式の所属を求める。有限体ではr+r逆三の閉上でも(n-四)三乗が元五scalarイデアルに属するが標数零証明は未了、一般のQQ(r)探索時間超過も成功としない。元κ/実親を保ち、未知Normunit、物理次数/全phase項数/二百万cellsの増加や分割をしない。全親有限/全H零AS空/一般qplus/他κ/他形式/全被覆/AS十分性・全同型/全AS4OPEN。

## 第255版：閉親全域のr二乗-r+一のAS単元性

閉親H零の元一般qplus AS域でr二乗-r+一零の全閉部分を排除し、同じ全H零域でr二乗-r+一をAS単元と証明した。採用253の元五必要scalarに対する五literal QQ重みの全多項式恒等式が、元κ関係と当該実r関係を法として(n-二)三乗を与える。採用248の既知単元mRnum=nr-r二乗-r-一が閉上r(n-二)に一致する全graphも確認し、閉上n-二単元と矛盾する。n-二の全H零単元性は主張しない。元r両根と元κ全共役を保持し、未知parentNormや係数別必要性を仮定しない。排除後だけ新単元を追加する。前版と合わせ真trace a=r+一/rのa±一を単元とできる。全親有限、全H零AS空、一般qplus、全被覆・AS十分性・全同型・全AS4は未完。
次は残る真親曲線の全AS排除/認識または有限帰着を進める。真tracea±一の新ASunitと五元scalarを使い、一般rを不定元のままmRnum三乗へ帰結する正恒等式や非零r多項式の所属を求める。有限体ではr+r逆三の閉上でも(n-四)三乗が元五scalarイデアルに属するが標数零証明は未了、一般のQQ(r)探索時間超過も成功としない。元κ/実親を保ち、未知Normunit、物理次数/全phase項数/二百万cellsの増加や分割をしない。全親有限/全H零AS空/一般qplus/他κ/他形式/全被覆/AS十分性・全同型/全AS4OPEN。

## 第256版：元位相グラフからの親必要式と標数零での厳密縮小

閉親H零の元一般qplus AS全対象に、元位相T/Bグラフと五行親行列の余因子から新しい2672項の親必要式Ω零を導いた。元κ関係の全共役を保ち、未知minorを割らず全rank退化を含む。第244版の五係数を真B/T/ell graphへ正に戻し、既知unit列尺度を除いた親kernel(P,B,qT)を確認した。二親行crossの既知unit正規化zはP*z1=B*z0、P*z2=q*T*z0を満たすので、Ω=P*(P*z1-z0)*z2+(Q1*P*z1+Q0*z0)*z0が必要となる。元全κ二次積から既知unitだけを除いたprimitiveΩはn九次/s二十九次/r二十七次/κ一次。旧五scalar上界との厳密な差は、法65537の実親点(n,s,r,ell,k)=(61742,61033,9965,54701,4079)で旧五式零、新Ω3205非零、最初三式のn/s/r Jacobian44113、全四変数Jacobian32876非零、全gateとrow01cross非零を全係数確認し、Henselで標数零の代数的旧上界点へ持ち上げて証明した。最初三式はminor012/013/014なのでrow01独立と合わせ全旧五式が零となる。点をAS例とはしない。必要親上界が真に縮むが全親有限/全H零AS空/一般qplus/全AS4は未完。
次は旧五親scalarと新Ωから既知ASunitのliteral QQ正恒等式を求め、残るH零を全AS排除/認識する。GFで旧trace有限56と新Ωはunitidealだがchar0unit証明ではない。短unit積(a-二)(d-二)(b-二)(h-a)三回quotientの65点とΩには長さ五が残り、a(a±二)(d±二)(b-二)(a*b-d-二)三回quotientの60点とΩは空。既知unit標的を小さくして新六scalarのbounded QQ/native全積へ進む。Ω必要性は全閉rank、Hensel厳密縮小点は旧必要親上界点のみでAS存在とはしない。全親有限/全H零AS空/一般qplus/他κ/他形式/全被覆/AS十分性・全同型/全AS4OPEN。

## 第257版：閉親全域の位相二次モニック被覆と全閉長さ二

閉親H零の全元一般qplus AS域で、逆位相vが既知親単元環上の一様な二次モニック方程式を満たすことを証明した。元五行親行列Rの第三列を既知単元だけで原始化し、真Jトレースへ全係数で戻した五式に、literal QQ五weightの単位恒等式を与えた。標的は(c-二)(η-二)(η-a)(η-e)(η-c)で、元親では(s-r二乗)二乗(n-三)M*N1*N2/(s三乗*r六乗)という既知ASunit。従って第三列は全既知単元親域で単位イデアルを生成し、rank零の閉部分も除かれる。元位相グラフと全五行からv=(B-一)逆の二次式を作り、五weightと正な単元尺度の和の最高次係数が既知単元となるので、一様な二次モニック被覆を得た。全rank退化を含め固定した実親の正規化必要位相長は従来五から二へ改善、元n六次と合わせ固定した実u/r/kでnと位相の幾何候補は十二以下、s/r/k固定でu両根を残すと二十四以下。三十三Chebyshev語と二方向r二次被覆を正に検査し全actualκ共役を保持する。未知minorやn依存単元の共役Normを逆にしない。全親有限/全H零AS空/一般qplus/全AS4は未完。
次は残る親支持を解消する。全第三列unitにより位相の二次モニック被覆を得たが、親支持はなお高々一次元であり、全親有限/全H零AS空は未証明。元五親scalarと採用256Ωに対するknownASunit正恒等式、または一様位相二次式を元Q/Pfへ戻した全AS排除/認識へ進む。単なるGF空性を採用せず、真traceのFricke商で低次数bounded係数系を選びQQ解とnative全積へ戻す新手法を優先する。全親rank二/位相一意のunit証明も未完。全一般qplus/他κ/他形式/全被覆/AS十分性・全同型/全AS4OPEN。

## 第258版：全閉親の階数二と一意な位相の親Cramer表示

閉親H零の元一般qplus AS全域で、元五行親行列Rの階数が正確に二であり、全閉固定親の正規化必要位相チャートが空または長さ一の被約点となることを証明した。真反転traceのa-eが既知ASunitであることから、j=(a-e)/(d-二),t=(η-a)/(a-e),Q=j二乗+a*j+一という全域の有理親座標を構成。r二乗-a*r+一、s=(r+j)二乗/Qの両方向と全主要単元を全係数検査し、未知Norm逆やκaliasを用いない。元逆位相五二次式の十五係数を正に戻し、既知親unitだけを積の前に除いて新五phase式を生成した。その係数(c,d,b)に対する二列(d-c,b)の全十2minorを既知unitで原始化し、十literal QQ weightの全κ二次恒等式でD=(a二乗-四)(j-一)(a+二j)Q(t+一)という既知ASunitを得た。全閉rank一以下の部分が空となり、普通の十項Cramer和で親関数Z,Wを作ってZ=一/B,W=v二乗/(v+一)を認識できる。実際のASunit Zと一-Zをそのまま運びv=Z/(一-Z)、元b/X/Yまで一意に回復する。実u/r/k固定のnと位相候補は前十二から六、s/r/k固定でu両根を残す場合は前二十四から十二へ改善。親線形適合五式とW(一-Z)-Z二乗零が新しい明示的な必要親表示となる。全親有限/全H零AS空/AS十分性・同型/全AS4は未完。
次は認識済み親Cramer関数Z,Wの全線形適合条件とW(一-Z)-Z二乗必要式を元Q/Pfへ戻し、残る親支持をAS排除/認識する。まず十組のCramer分子に既知unit因子が共通かを調べ、積の前に正に除いた親Z/W分子を元上限内で作る。全親支持はなお高々一次元、全H零AS空・親有限は未証明。従来のfullphase unit標的はGFでは得たがbounded QQ未完成、同じcapの名前変更再試行へ戻らず新しい一意な親frameを使う。実際の親ASunit Z,一-Zを逆にしてもκ共役Normやn六枝Normをunitとしない。一般qplus/他κ/他形式/全被覆/AS十分性・全同型/全AS4OPEN。

## 第259版：親小行列式の最高次係数が零となる閉部分の排除

閉親H零の元一般qplus AS全域で、親小行列式P23のt二次最高次係数が非零であることを証明した。最高次係数は既知単元倍Hlcであり、Hlc=a*h1(j,k)+h0(j,k)。Hlc零上でliteral QQ(k) Bezout恒等式からh1非零、Hlc=(j+一)G+(十-二十六k)(a-二)と体定数Norm=-五十六からj+一非零を得た。a=-h0/h1という全閉値を保つ真正な消去により元五位相式を104/114/158/180/188項へ縮め、五literal QQ重みの全κ二次恒等式が既知単元j*(t+一)二乗*(v+一)を与えることを検査した。従ってHlc零の全閉AS部分は空、排除後だけHlcを全現在域の実際のκ依存親AS単元に加える。その共役Normを逆にせず、P23零上の親t二次式を真にmonic化できる。P23零全体、全親有限、全H零AS空、一般qplus全域、全AS4は未完。
次はP23零の全閉部分を処理する。新Hlc単元によって親t二次leadingが全現在AS域で可逆になったので、元五位相式またはP23閉上のCramer分子二本と親012/014必要minorを、未知Norm逆なしの真のt二次商へ戻す。擬除法ではleadingと被除式最高次係数の既知unit gcdを積の前に正に除き、t一次余りと残るa/j親条件を元上限内で生成する。全原積のQQ恒等式が出るまで有限体/数値samplingを証明にせず、Hlc共役Normやn六枝Normもunitとしない。P23零全域/全親有限/全H零AS空/一般qplus/全被覆/AS十分性・全同型/全AS4OPEN。

## 第260版：閉部分s=-rの排除と新しい反転トレース単元

閉親H零の元一般qplus AS全域で、真正な親j=-一、同値に元s=-rの全閉部分をAS排除した。第258版の元五位相式と十九既知単元をj=-一へ全多項式グラフで引き戻し、既知単元だけを正に除くと44/43/64/64/64項の必要式となる。五literal QQ重みの全κ二次恒等式が、既知単元(t+一)*[-二a-(a+二)t]を与えるため閉上AS点はない。排除後のみj+一を全現在域の実単元に加え、元恒等式j分子+j分母=(r-一)(s+r)からs+r、sr(e+二)=(s+r)二乗とQ(e+二)=(a+二)(j+一)二乗から真反転trace e+二の全域単元性も得た。元κ全共役を保ち、r符号反転をAS対称と仮定せず未知Norm逆も使わない。P23閉全域、全親有限、全H零AS空、一般qplus全域、全AS4は未完。
次は新j+一/e+二単元を使い真正な親座標を簡約して残る全親支持へ戻る。その座標のもう一つの自然な境界c+二=(aj+二)二乗/Qはまだ未知。aj+二零上では既知j単元によりa=-二/jという全閉値を保つ消去ができるので、元五位相式を既知unitだけ正に除いて小さくし、同じliteralQQ全κ二次unit法でAS排除/認識を調べる。境界を処理した後、j±一とaj+二の単元graphを用いたFrickeの真正な座標/全P23必要式へ接続する。Hlcと新単元はliteralに運び未知κ共役Normやn六枝Normをunitとしない。全P23閉域/全親有限/全H零AS空/一般qplus/全被覆/AS十分性・同型/全AS4OPEN。

## 第261版：閉部分s=-r二乗の排除と反転トレースc+二の単元性

閉親H零の元一般qplus AS全域で、真正な親aj+二零、同値に元s=-r二乗の全閉部分をAS排除した。既知j単元だけを分母とするa=-二/jという全閉消去を元五位相式と十九既知単元へ正に戻し、98/83/119/98/140項の必要式を得た。五literal QQ重みの全κ二次恒等式は既知単元(j-一)*(t+一)二乗*(v+一)を与え、閉上AS点はない。排除後のみaj+二を全現在域の実単元に加え、元恒等式aj+二=(r二乗-一)(s+r二乗)/(r二乗(s-一))からs+r二乗、sr二乗(c+二)=(s+r二乗)二乗とQ(c+二)=(aj+二)二乗から真反転trace c+二の全域単元性を得た。260と合わせ四真trace a,d,e,cの±二ゲートを全て使える。元κ全共役を保ち未知Norm逆や偽r符号対称は使わない。P23閉全域、全親有限、全H零AS空、一般qplus全域、全AS4は未完。
次は新しい全±二ゲートを使う真正なCayley親座標を構成して全親支持へ戻る。x=(a-二)/(a+二)=(r-一)二乗/(r+一)二乗、y=(一-j)/(一+j)=(s-r)(r+一)/((s+r)(r-一))、z=(η-a)/(a-二)=(nr-r二乗-r-一)/(r-一)二乗を選ぶ。元物理重みは保守的にx/y/z/v=二/三/二/二。逆a=二(一+x)/(一-x),j=(一-y)/(一+y),t=z*(一-xy二乗)/(一-y二乗)、n=(三+x+四xz)/(一-x)を全原親と双方向確認し、元r二次coverの両根を残す。既知単元一±x、一±y、一±xy、一-xy二乗等と全nゲートの正graphを先に確認してから、元五位相式の分母を積前に既知unitだけ除き、小さい全native位相源を生成する。x/y/zは真正な元有理座標でありκalias/チャンク分割ではない。未知共役Normやn六枝Normをunitとせず、全物理百/十万項/二百万cells等の上限を維持。全P23閉域/全親有限/全H零AS空/一般qplus/全被覆/AS十分性・同型/全AS4OPEN。

## 第262版：真正な親・位相座標と全閉四次monic必要被覆

閉親H零の元一般qplus AS全域で、真正な位相p=-四-二kの全閉部分をAS排除し、p+四+二kを新しい実際の位相単元と証明した。260/261の真trace±二ゲートを使い、x/y/zの全二方向、元r二次両根cover、位相p、さらにθ=一-xy二乗=四sr/(s+r)二乗という真正な親へ元五必要式を正に移した。最終五源217/165/336/425/378項、物理35/32/38/41/39。最後のz四次最高次係数は既知の体定数倍(一-θ)*θ四乗*p*(p+四+二k)。閉位相を全κ三次積と正境界補正で引き戻した五必要式に、五literal QQ重みの全κ二次恒等式が既知単元147項を与えAS空となる。排除後だけ実際の最高次係数をliteral分母としてmonic四次の周囲必要被覆を得る。全閉θ/y/p/k固定の必要fiber長は高々四、nはzに関し単元傾きのaffine式なので元r/s/p/k固定のn候補も高々四。pを固定しない旧n/位相全体を四としない。z依存のn/η/N1/N2単元gateは被覆の開部分に保ち四枝Normを逆にしない。全親有限/全H零AS空/一般qplus全域/全AS4は未完。
次は全域の五つの小さいθ/y/z/p必要式を、新しい実単元最高次係数のz四次商で調べ、全H零AS域の既知unit帰結を求める。最後のz四次leadingは体定数倍(一-θ)*θ四乗*p*(p+四+二k)で全現在AS域で可逆。三親数値点θ/y/pのK[z]/四次は元κ二basis八係数を保って候補発見にだけ使い、最後にliteral QQの元全多項式恒等式へ戻す。leadingとのknownunit gcdを積前に除き、可能ならθ*(p+四+二k)等の小さい実単元だけで分母を払う。未知leadingの閉零を落とさず、ここでは既に閉位相が排除済み。全五global単位候補はGFで802項/全degree二十一/物理63を得たがQQ未証明。physical-order真κ二次GF liftをbounded試行中なのでwork/general...genuineUglobalunitのout/weightsを確認し、元百/全phase十万を超える重みは採用せずQQ系を始めない。θは元u二乗=sのuと別でコード内u=四/(e+二)、pは真正位相でκaliasでない。全z依存ASunitの共役/四枝Normを逆にせず、二百万cells等の上限を変更・分割しない。全P23閉域/全親有限/全H零AS空/一般qplus/全被覆/AS十分性・同型/全AS4OPEN。

## 第263版：真のトレース特殊値の全閉AS排除と三次必要被覆

閉親H零の元一般qplus AS全域で、真正なθ=(三-k)/七、同値に真のJトレースe=八+二kの全閉部分をAS排除し、七θ+k-三とe-八-二kを実際の大域親単元と証明した。五源の全単項式でθ指数がz指数以上なので真正なw=θzへ正に移し、元分数graphと逆z=w/θ、全既知unit、全五源の全係数戻しを検査した。閉θの五必要式94/70/134/134/122項、物理31/28/37/37/34に対し、五literal QQ重み636項の全κ二次恒等式が既知AS単元w*(一-y)*(一-y二乗+w)*(w+(三-k)/七-(y-一)二乗)を与え、全閉AS空となる。二番目のw三次式の最高次係数は体定数倍(七θ+k-三)*p*(p+四+二k)なので排除後だけliteral分母としてmonic三次周囲必要被覆を得る。全閉θ/y/p/k固定の必要fiber長を四から三へ改善し、元r/s/p/k固定のn候補も高々三とした。p未固定の旧n/位相六上界は改善せず、w依存のASunit gateは開条件に保ち三枝Normを逆にしない。全H零AS空・全親有限・一般qplus全域・全AS4は未完。
次は実単元最高次係数のw三次商で全五源を調べ、全H零AS域の既知unit帰結を求める。すでに全五源から正のcubic除算をnative全積で行い、他四源のw二次必要式506/673/774/934項、物理44/47/50/57を得た（作業段階20131項、0.814秒PASS、未採用WIP）。その二次leadingを未知のまま逆にせず、実際のκを保ち親単元/位相単元との共通因子を積前に除く。新しい七θ+k-三を加えた既知unit飽和の小さい標的をGFで発見し、可能ならQQ literal恒等式へ戻す。全域w既知unit488項/物理67の直接真κ二次GF liftは120.114秒timeoutで不採用、旧z/w quartic point上限内モデルも不整合のまま保持し同じ系を反復しない。新monic三次は実単元leadingのliteral分母であり共役/三枝Normは使わない。全H零AS空・全親有限・全P23閉域・一般qplus/全被覆/AS十分性・全同型/全AS4 OPEN。

## 第264版：元nの有理親グラフと全閉親例外への構造帰着

閉親H零の元一般qplus AS全域で、真正な親θ/y/p上の明示A/Vにより原始w一次必要式Vw+(y-一)A=零を証明した。採用263の五源からpを正に約して二つのw二次式506/673項を作り、全κ二次cross積で2164項の一次式を得る。実際に既証単元である(七θ+k-三)*(y+一)*(p+四+二k)だけを全式から正に除き、全κ三次積とf補正で1342項/物理65の原始一次必要式を確認した。親A/Vは620/642項、物理62/59。元AS点ではwとy-一が単元なのでA=零とV=零が同値。明示親開V非零ではw=-(y-一)A/V、元nも表示した真正な有理式となり、全閉親固定の必要fiberは空または一被約点。全閉補集合A=V=零では未知Vを逆にせず、元五必要式と263のmonic三次を保つ。全親の二次上界・V大域単元・閉例外空/有限/曲線・全H零AS空・全AS4完成は主張しない。
次は明示閉親例外A=V=零へ元五必要式を戻し、別の正の一次式・元PfによりAS排除またはさらに小さい全閉必要支持へ進む。親開V非零は元nのliteral有理graphとして再利用し、未知Vの共役Normや三枝Normを逆にせず、V二乗/三乗の大きい全展開が元百を越える場合は作らない。全域leading親単元のQQ証明は依然未完で、100素数CRT/単純補助列/原始整数列は予算または40000bitsで不採用。活性集合とtail整理のGF列も600対予算で失敗したので同じ列を反復しない。元A/V全文は新goldの全式単元内容除去段にある。A=V閉域のGF観察は発見だけとし、全κのQQ正恒等式へ戻るまで採用しない。全閉例外空/有限/曲線・全親有限・全H零AS空・一般qplus/全被覆/AS十分性・全同型/全AS4 OPEN。

第265版（2026-11-18 JST）　一般q+の閉条件H零の全排除

第一形式対角・主P可逆・一般q+の正規化域で、H=(s−r)(s−r²)+srℓ が零となるAS候補を、元の比率の両共役と全閉値で排除した。第263版の五必要式から位相の一次式を得て三変数に移した。四式の多項式倍の和が既知単元に一致する整数係数恒等式を全係数で検査した。異なる標的を使う六式の恒等式でも同じ排除を検証した。従ってこの一般q+域でHは単元である。

次はH非零域の反転基準式を用い、係数Eが零となる部分と位相b=s+1の閉部分を処理する。既存のH零専用の単元はこの領域にそのまま用いない。


第266版（2026-11-18 JST）　一般q+の反転係数の非消滅と位相の有限性

一般q+の正規化域全体で反転基準式の係数Eが零となるAS候補を排除した。HとEは全域で単元である。元十五二次式と実反転側の十五二次式を同時に課し、無限遠の唯一の被約点を除くと、全親上で正規化位相は有限となり、無限遠の二方向で三次式を評価すると、bも含めた各幾何学的ファイバーの長さは高々五である。親像の次元は高々三である。b=s+1では固定親の位相長は高々二であり、s=rとs=r²の両閉部分を標数零の単元恒等式で排除した。

次はb=s+1上では(s−r)(s−r²)を単元として親を消去する。b≠s+1上では反転基準式からXを、次いで元の基準行からYを回復し、残るbと親を元方程式で判定する。一般q+全体の存在・排除と他の分類領域は継続する。

第267版（2026-11-18 JST）　一般q+の親次元二と閉位相の有限候補化

第一形式対角・主P可逆・一般q+で、四つの親パラメータの候補集合の次元は高々二である。二つの境界で元の行列の一次ジェットを検査して必要小行列式の既知因子を除き、残った式に共通の超曲面成分がないことを証明した。各固定親の位相は重複度込みで高々五である。M=nr−r²−r−1 が零のAS候補では b=s+1 が必要で、逆も成り立つ。この閉部分で(s,r)は高々720組、各組のℓは高々五つ、位相は高々二つとなる。uの両根を含め、各k共役の正規化候補は高々14400個である。

M非零の開部分では三十必要式を一変数六次以下に移し、許容位相の存在を親だけで決まる210行13列の階数比較で判定できる。次は閉位相の有限候補に元の単項式間の関係を課し、標数零の恒等式で排除または認識する。開部分ではこの階数条件を使い、高々二次元の残る親を絞る。全AS4の被覆・正則性・同型は継続する。

第268版（2026-11-18 JST）　閉位相の全排除と一般q+全域の位相消去

第一形式対角・主P可逆の一般q+で、閉位相 b=s+1 のAS候補を全て排除した。二つの必要小行列式と余因子の二次関係が定める射影スキームの長さは高々281である。標数零で六つの許容外境界点の局所長の下界を求めると合計が281となり、そこで全長が尽きる。第267版の別のグラフの排除と合わせ、M=nr−r²−r−1 と b−s−1 はともに元の全AS域で単元となる。従って残る全域に210行13列の位相存在判定を適用できる。親像は高々二次元、各固定親の位相長は高々五である。さらに(n,s,r,k)を固定したときℓはモニック八次式に従い、ℓと正規化位相を合わせたファイバーの長さは高々四十である。

次は閉条件を再探索せず、一般q+の全域で元の位相の係数行列を使う。階数八では核の唯一の候補を二次単項式の恒等式と元の関係で判定し、階数七以下では親の小行列式と一変数の位相判定を合わせ、高々二次元の親から残るAS候補を排除または認識する。他の未被覆領域、AS正則性の十分性、同型判定は継続する。

第269版（2026-11-18 JST）　一般q+の二変数への射影制約と重複度込み八上界

一般q+の全AS候補の二変数(s,r)は、標数零の非零な一つの多項式を満たす。四親変数の必要小行列式を用い、固定した(s,r)の平面で二つの許容外点の重複度を証明して結果式から除いた。同じnをもつ他の点も別の二つの結果式で扱った。また(n,s,r,k)を固定した正規化候補の長さは、ℓの重複と全位相を合わせて高々八である。八次被覆の判別式が非零のところでは各許容ℓの候補は被約一点または空であり、非空なら位相行列の階数は八である。

次は(s,r)の曲線に沿うn方向の成分および他の二変数射影を調べ、全親像を曲線以下へ落とす。特別な位相と親の部分でも元の方程式に戻して排除を試みる。一般q+でのAS正則性の十分性と全AS4の残余、同型は継続する。

第270版（2026-11-18 JST）　一般q+の全候補の次元一上界と対角の有限性

第一形式対角・主P可逆の一般q+では、四つの親パラメータと正規化位相を合わせた全AS候補の閉包は高々一次元である。対角線s=r上ではrの候補を有限個に限定し、各rで全親・位相を合わせた長さが高々31であることを証明した。対角線外では、親平面の無限遠方向を三つの斉次式で調べると、固定(s,r)上に曲線が残り得る組は有限個に限られる。第269版の射影制約と合わせると、二次元成分は存在しない。

次は一次元成分の存否を決める。有限個の例外的な(s,r)では無限遠の式と元の有限位相の式を併用し、(s,r)を動かす曲線では実反転も含む元の関係に戻る。特殊な位相の排除を並行して用いる。元代数のAS正則性の十分性と全AS4の被覆、同型は継続する。

第271版（2026-11-18 JST）　実反転の不変座標と位相排除、rが負一の全候補の有限性

一般q+の全域で位相b=2(s+1)を排除した。元の実反転で固定される四つの基底座標を使うと、残りのパラメータを一つの変数で復元でき、必要ファイバーはどの許容基点でも長さ高々二である。r=−1では二つの位相・親条件を標数零で排除し、残る全正規化候補が有限であることを証明した。各kで、元の平方根の選択を含めて高々47872個である。

次は高々一次元となった一般q+の候補について、曲線成分を排除または認識する。反転で固定される四つの座標、全域の二次被覆、位相bと(s+1)の比が二でないことを使い、真の親と位相の式を突き合わせる。有限と分かった閉部分では残る点の存在・AS正則性を判定する。

第272版（2026-11-18 JST）　rが負一の全排除と二つの親曲線の有限性

一般q+ではr=−1の元AS候補が存在しない。元十五式の必要条件を平面に移し、四つの境界を除いた結果式の同時消滅を標数零で排除した。またs=r²上とsr=1上の元候補はそれぞれ有限であり、固定rの長さは全親・位相を含めてそれぞれ68、80以下である。対角s=r上のねじれ元rを全位数について除き、実反転を使う座標でも一つの新たな閉条件を全域で除いた。

残る曲線では二つの必要結果式を実反転で照合する。特別な親n=1+s/r+r/sでは二つの境界が合流する場合を含め、元の行列から消去を行う。全域の位相二次式と閉部分の単元条件を合わせ、AS候補を絞り、存在・正則性と他領域の被覆および同型の証明を続ける。

第273版（2026-11-18 JST）　対角の全AS排除と無限遠に残る位相条件

一般q+の対角s=rには元AS候補がない。二つの親必要式の結果式から境界で強制される重複度を標数零で除くと、次数4682以下の一変数式が残る。実反転で求められる逆数側の式との結果式が非零であり、両方のk共役と全許容値が排除される。また固定(s,r)上の曲線があれば、その無限遠方向では四つの明示値および位相の三つの境界値を取れず、n=3の特殊化ではℓ=0の境界も使えない。

以後、s−rとr+1を全AS域の単元として用いる。平方と逆数の親部分では有限候補を、それ以外では実反転も含む必要式の共通曲線を調べる。親n=1+s/r+r/sでは合流する境界点を除いた結果式を、元行列から独立に計算する。全AS4は継続する。

第274版（2026-11-18 JST）　平方部分の全排除と全固定親に対する一様有限性

一般q+ではs=r²のAS候補が存在しない。実反転の両向きで必要な次数19334の式の共通根を、標数零で排除した。さらに全ての許容(s,r,k)で、親(n,ℓ)と全正規化位相を合わせた必要スキームは有限で長さ80以下である。従って残る曲線は必ず(s,r)を動かす。特殊な曲線s²+r³=0と親条件n=1+s/r+r/sでもAS候補が有限である。後者ではkごとに平方根uを選ぶ前の候補数は297936以下である。

動く(s,r)の上に残る曲線の可能性を、反転した必要式と元の別の行を併用して調べる。n=1+s/r+r/sとs²+r³=0はこの次元判定から切り離せる。有限個に限定した候補の実在、他領域の被覆と全同型は継続する。

第275版（2026-11-18 JST）　逆数部分の全排除と四不変量からの位相の一意復元

一般q+のsr=1上にはAS候補が存在しない。次数34587の必要式に実反転を適用し、原始三乗根・十乗根も別途調べた。一般の親についても二つの除算後の射影式がn=1+s/r+r/sを含む全候補で必要になる。さらに四つの反転不変量を固定すると、残りのμは親の正則関数であり、反転の向きごとに位相は空または長さ一である。固定(s,r,q)と固定(s,r,v)における長さの上界はそれぞれ17、12で、(ℓ+m)(ℓ+rm)=0上も有限である。

親(s,r)が動く曲線について、元の必要式と反転式を同時に満たすかを検査する。実不変量上では一意に定まる位相を使って残りの元行の条件を課す。全域の被覆、残った点の正則性、全同型の決定は継続する。

第276版（2026-11-18 JST）　全固定sの有限性と親の三小行列式の全係数

一般q+では、任意のs,kを固定した全親と正規化位相は有限である。rに関する恒等式をr=−1で特殊化し、標数零で得た次数21463の必要式と逆数側の式の共通根を排除した。さらに元の三小行列式を四変数で全係数復元した。二段の親消去では境界r=0,1,s、r²=sの付値下界を確定し、一般のsに関する消去式のr次数を17815以下に抑えた。

固定sに残る曲線はない。一般のsでの消去式、反転側、元の基準行を替えた式を合わせ、一次元成分の可能性を決める。有限性から元のAS正則性や候補の存在は帰結しないので、全ての残余条件は元式から検査する。

第277版（2026-11-18 JST）　一般q+の全正規化候補の有限性

第一形式対角・主P可逆の一般q+では、元AS候補の全正規化係数組は有限であり、超越的な係数をもつ新たな候補はない。元三式、実反転、基準を替えた消去の三条件を合わせ、sが動く成分を標数零で排除した。固定sの有限性と全固定親の位相長さの定理により従う。さらに、これまで有限であった特殊条件n=1+s/r+r/sは、その全点で元AS候補が存在しない。

次は有限な一般q+候補から実際の台を決定する。元の十五式の全適用、複数の低次数不変量の組合せ、正の単元恒等式を用い、残る各点について存在・AS正則性・同型を調べる。他の第一形式、被覆全体、単冪ねじり後の全同型の統合は継続する。

第278版（2026-11-18 JST）　全候補の長さ上界とカスプ・反対角の全排除

一般q+の有限候補について、元の三小行列式と実反転三式だけで全ての許容親が孤立することを示した。四つの八次式と全六式の支持から混合体積115770を整数で確認した。これは各kで平方根uを選ぶ前の、全親と位相を合わせた正規化必要スキームの長さの上界になる。s²+r³=0とs=−rの部分は全て排除された。さらに六つの元の位相二次式とその反転に関して、四不変量上の親像を六次式二十本、九次式十五本で表した。

有限候補の実在を四不変量の式と残りの元行で調べる。新たにs+rとs²+r³を全AS単元として用いる。115770の上界で高い代数次数を除き、特別な位数のパラメータでは真の反転をもつ必要式に戻る。全AS4の被覆・正則性・同型は継続する。

第279版（2026-11-18 JST）　sが二冪位数をもつ全許容値の排除

一般q+ではsが二冪位数をもつ元AS候補は存在しない。位数が2の19乗以上であれば、原始根の体次数が全候補の長さ上界115770を超える。8から2の18乗までの各原始根は、二つの数体埋込みを法786433で個別に検査し、モニックな反転式と基準を替えた元式で標数零に持ち上げた。位数4ではr=1の特殊な接触を元の三小行列式から166以上と示して追加の四乗を除いた。s=1,−1は既に許容外である。

元の全関係式を使い、有限個の一般q+候補の実在を判定する。有限体で位相方程式に共通解がないという計算は、標数零の正の恒等式または正当な持ち上げが得られた部分だけを確定とする。他領域の被覆・AS正則性・全同型は依然として必要である。

第280版（2026-11-18 JST）　一般q+分岐の標数零における全排除

第一形式対角で元の主Pfaffianが可逆、nが−1,0,1,3以外、u(u²−1)(u²+1)≠0、内在比率κ=ikでk²≠1の残余域では、k²+2k−1=0を満たす元AS正則代数は存在しない。二つの冪零元の親から位相を復元する式を得たうえ、元の十五行から六つの二次式と十四の三次式を再構成した。既証単元だけで局所化した環で、十八本から非零定数を導く1278段の証明書を標数零で全件再生した。両方のk共役、平方根、負中山符号を含む。これにより一般q+の有限残余は空であり、以後この残余域ではk²+2k−1を単元として使える。

第230版の物理的β=1チャートに戻り、kを変数のまま扱う。一般q+だけで示した位相や親の単元を他のkへ移さない。元十五式における最後の位相の係数行列、真の主Pfaffian、もう一方の冪零元の内在比率を使い、残余親の全域を調べる。他の半単純型の被覆、存在と正則性、全同型を含むAS4全体は未完である。

第281版（2026-11-18 JST）　一般の比率における位相の有限射と二つの冪零元による復元

第一形式対角・主Pfaffian可逆・第230版の非例外域で、比率kを変数のまま扱った。元十五式の最後の座標x₂は残り二座標から正則に一意復元され、位相環は親とx₁の上のモニック三次代数の商となる。従って親とx₁を固定したファイバーの長さは三以下である。二次双対の二冪零元が生成する部分代数は、その二つの親平面が直線で交わるか横断するかで表示が決まる。二親と二比率を指定した共同線形条件の空間は、元の主Pfaffianが非零となる点を含めば、交わる場合に二次元、横断する場合に一次元である。後者では全射影位相が一意に復元される。

元十五式と二親の相反式を併用し、交わる親の境界と横断親に残る位相を調べる。閉条件ごとに主Pfaffianが非零であることを追跡し、元ASに必要な式を使って候補を除く。他の半単純型の被覆、全特殊値の存在・正則性および全同型は引き続き必要である。

第282版（2026-11-18 JST）　二つの平面が交わる場合の次数二上界と二つの閉条件

第230版の第一形式対角・主Pfaffian可逆な非例外親について、二つの冪零元の親平面が直線で交わるとき k と親式 e がともに単元であり、固定した第一親の全正規化位相の必要スキームは長さ二以下、両方の親と第一比率を固定すれば長さ一以下となる。別の閉条件 n=1+u/A+A/u では、k を動かした四座標の親像の次元が二以下である。さらに uA=1 と k=0 が同時に成り立つ場合は、元十五式から有理係数の766段の恒等式で全ての元AS候補を排除した。

横断親の位相、両方の冪零元の比率が零となる場合、および無限遠に別の位相点を生じる親を調べる。片方ごとの式と二つの親の相反式を突き合わせ、一般比率で正次元の候補を載せる親がどこに残るかを決定する。全対象の被覆、全特殊値での存在とAS正則性、全同型の確定は継続する。

第283版（2026-11-18 JST）　非例外の全比率での親の余次元二と射影境界の決定

第一形式対角・主Pfaffian可逆・第230版の非例外域で、元ASの五つの親座標(n,u,A,C,k)への像の閉包は次元三以下である。一般の(n,u,A)上の(C,k)は有限であり、(2,3,2)上では全ての(C,k)を排除した。元十五式の射影位相で、無限遠の固定軸点以外には被約な点が高々一つだけ現れ、その存在を親の二式L,Jで特徴付けた。LJが非零なら各親の位相長さは七以下、LJが零でも正次元成分は一般点で被約な直線一本に限られる。二つの冪零元の親平面が交わる場合は、親と位相を合わせても次元二以下である。n=1+u/A+A/u上の二つの無限遠切片では親次元を一以下に下げ、k=0を全排除した。

正次元の位相直線を許しうる二つの親因子について、元の主Pfaffianと無限遠での接空間を調べる。二つの冪零元の交換を用い、少なくとも一方から必ず正則に復元できる親座標を選ぶ。全体の被覆とAS十分性、族内外の全同型は未完である。

第284版（2026-11-18 JST）　一つの非可換かつ非退化な冪零親による全被覆

第230版の非例外対角域では二つの冪零元の選択を交換することで、第一親の比率kと親式eを同時に非零にできる。両比率が零の場合を二親の相反式と元の主Pfaffianから全排除した。両親でeが零の場合と、一方でk、相方でeが零の場合は、真の二親の座標を決めてから元十五式に戻し、それぞれ724段と832段の有理係数恒等式で排除した。さらにk=e=0も、元の一親十五式から279段の別の証明書で排除した。第一親が可換なら第二の比率は元位相の明示的な一次式である。よって元候補を表すには、第二親の三行写像が階数三で、真の主Pfaffianの一次因子を位相座標として使える親だけを選べばよい。

選んだ非退化な親の逆写像と元十五式を組み合わせ、残余候補の次元、存在と同型判定に進む。無限遠でありうる唯一の直線を二つの親因子上で個別に検査し、固定親の位相が全域で有限であるかを解決する。第一形式対角以外の半単純型を含む全分類は継続する。

第285版（2026-11-18 JST）　親式の退化の全排除と全正規化候補の次元三上界

第230版の非例外対角域では、二つの冪零元のどちらで測っても親式eは非零である。元十五式から可変kの恒等式を作り、残る十一の一変数因子の全根を各商環の恒等式で排除した。さらに、無限遠の固定根と移動根の両方について、射影位相に直線成分が生じないことを元十五式で示した。許容親上の射影位相スキームは有限射であり、正規化した各位相の長さは七以下、二つの無限遠因子上では六以下、そのうちk=0では五以下である。従って五親と全位相を合わせた元AS候補像の閉包も次元三以下となる。片側零積の候補には点加群の左右の全Betti数を与え、存在すれば左右いずれもNoetherianでないことを導いた。

有限な位相を元AS必要式へ戻し、三つの親座標への一般射影と、二冪零親が交わる低次元分岐を調べる。可換親では第二比率が元位相で決まることを使う。片側零積の可能性にはNoetherian性を仮定せず取り組む。全対象の被覆、全特殊値での存在・AS正則性、全同型は未完である。

第286版（2026-11-18 JST）　親座標による全同型判定、交わる二親の全候補を曲線以下に限定

第230版の非例外対角域に属する元AS同士について、符号とnの一致および二つの冪零元・親平面・比率の組に対する高々八つの変換で、同型の必要十分条件を得た。全次数付き自己同型群は通常はスカラー群で、k=j、Aa=1、Ac=uCの三条件が揃う対象ではスカラー群と反射の二元群の直積になる。単冪元は恒等のみで、その中央化群は表示した群全体である。また(u,A,k)の三座標への元AS像は次元二以下である。二つの親平面が直線で交わる場合は、片側零積の両比率を含めて親と位相を合わせた全候補の次元が一以下となる。特殊な四つの親では片側零積の場合は空、その他の比率でも候補は有限である。

交わる二親の残る曲線上で元AS条件を課し、横断親では三座標への射影が正次元ファイバーをもつ例外を調べる。可換な比率の残余、および反射が実際のASを固定できるかを元の式で判定する。ここでの同型判定は当該域に属する実在する対象に適用され、全特殊値の存在・正則性および他の半単純型を含む全分類は未完である。

第287版（2026-11-18 JST）　全親・全位相における可換な内在比率の排除

第一形式対角・主Pfaffian可逆、第230版の非例外域では、二つの冪零元のどちらもその親と可換にならない。第二の内在比率jを位相座標に採り、元十五式から二つの可変jの単位恒等式を再構成した。共通の例外は五つの値に限られ、それらを四つの係数商環でそれぞれ排除した。全5780段を有理係数で検査し、n,u,A,Cまたは元位相を追加特殊化していない。この結果と退化親式の全排除により、二つの親写像は区別なく階数三で、双方の主Pfaffianの一次因子を座標にできる。途中の二つの第二親条件と固定無限遠因子上の可換候補も別の恒等式で全排除した。

非零の二比率と二親平面だけで残余位相を復元し、三つの親座標上で正次元ファイバーを許す成分を決定する。交わる親の曲線と反射固定条件には元十五式と真の主Pfaffianを戻す。他の半単純型を合わせた全被覆、全特殊値でのAS十分性、全族の接合は未完である。

第288版（2026-11-18 JST）　全非例外対角親の自己同型群の決定と二親平面の次数九上界

第230版の非例外対角域で、生成元反射が元ASを固定する可能性を元四次テンソルと主Pfaffianによって全排除した。従ってこの域の実際の全AS代数の次数付き自己同型群はスカラー群だけで、単冪元の共役類は恒等のみ、中央化群もスカラー群である。族内・族間の同型は前版の二親座標による有限判定で決まる。さらに(n,u)と二つの親平面だけを固定すれば、両比率を指定しなくても標識付き候補は長さ九以下である。可換比率への形式的な特殊化で主Pfaffianが消える極限も含め、430段の別の恒等式から比率の必要多項式が非零であることを証明した。固定無限遠因子上ではk²−2k−1=0の両根およびk=2も全排除した。

交わる親では残る曲線を親・位相の元式に戻す。横断親では二つの親平面に対する次数九の比率式、位相の一意復元、および三座標への射影を用い、実際の存在と正則性を判定する。第一形式対角の非例外域以外にまたがる全分類・全同型の接合は未完である。

第289版（2026-11-18 JST）　二平方零元の親平面の全域直和、二つの親因子の全排除

第230版の非例外対角域で、二つの平方零元に付随する親平面が交わる可能性を全閉値で排除した。一般の比率では三つの表示と四つの例外親を、片側の積が零となる比率では四つの表示と既証の例外親を調べ、元四次テンソルと元二次式に戻して確認した。従って両平面の直和は二次双対の次数一全体で、二元部分代数のHilbert関数は常に(1,2,2,2)である。二親二比率を与えたときの線形入射は常に射影一点である。さらに、どちらの親でもA=uおよびuA=1を全比率で排除した。

横断する二親の六行二列の入射と元十五式を用い、残余親の存在を判定する。射影の例外因子および二親の間の対称条件を調べ、候補が正則となるための十分条件と他の半単純型との接合を進める。

第290版（2026-11-18 JST）　反射が交換する二親の全排除と境界因子上の七値上界

非例外対角域で、生成元反射が平方零直線とともに二つの親平面まで交換する可能性を、二比率が異なる場合も含めて排除した。第一親座標が相反しかつ両比率が等しいとき、残りの尺度の二つの例外値も全排除され、この部分の親と位相の全候補は次元一以下である。また固定位相無限遠因子L=0上では、(u,A,k)を任意に固定したときのnは七値以下、位相を含む幾何点は四十二点以下である。従ってこの因子上の候補全体は次元二以下である。

二親の共通位相を復元し、横断域全体を扱う新しい一次の位相恒等式と反転商を用いて元十五式を解く。等比率の相反親に残った曲線、および境界因子に残った次元二以下の候補を元条件に戻す。全分類の被覆と全特殊値での存在・AS十分性を引き続き求める。

第291版（2026-11-18 JST）　全域での六座標、両親座標の分離と固定境界の全排除

二つの親が横断する全域において、元十五式の十八段の恒等式から六つの反転不変量への復元式を得た。この式の尺度Tは全域で単元であり、二つの規格化親座標rと第二親のrは必ず異なる。元十五式の280段と683段の有理係数恒等式によって、等しくなる二つの場合を全閉値で排除した。さらに主跡因子Mおよび固定位相無限遠因子ℓはいずれも全域で非零である。従って同じ六座標が固定境界や主跡零による例外を伴わず、両方の平方零元に適用できる。

二親の相反式と大域位相グラフを合わせて二比率の間の必要式を求め、相反親座標および二比率の残余を判定する。親の次元上界を下げ、元テンソルの存在と正則性を決定する。

第292版（2026-11-18 JST）　全非例外対角域の二次元上界と親係数の全閉十値上界

非例外対角域の全標識付きAS候補について、親と位相の像の閉包は次元二以下である。一般の(u,A)上の(n,C,k)を有限にし、三次元成分が存在するときの無限遠方向を二つの元結果式で調べ、残り五方向も元の有限繊維で排除した。さらに(n,u,A,k)をどの許容閉値に固定しても、Cは十値以下である。元九小行列式を二つの既知境界因子の積の二乗で割った必要式が、動く境界の例外点でも成り立つことを別位相座標で検算した。片側比率の(u,A)像は次元一以下で、その例外境界点には解がない。

二次元以下となった残余上で二つの内在比率の関係式を決定し、相反する親と一般の二親に対し元位相の存在を判定する。他の中山型との接合・全特殊値の正則性は継続する。

第293版（2026-11-18 JST）　全非例外対角域の二つの内在比率を異なる二対応に限定

非例外対角域の全ての元AS対象で内在比率k,jは異なり、j=2−kまたは(k−1)(j−1)=2を満たす。相反親Aa=1における等比率を元二次式の609係数の有理恒等式と残る二根の別式で排除した。相反親以外でも共同親の四行および位相グラフにより等比率はその二根に限られ、元の二行で両者を排除した。さらに標識によらず相反親を含めて二対応の和集合で全対象が被覆されることを、元の相反式および共同親式の行列式で証明した。

二対応の各々に共同親式と元十五式を代入し、二親が相反する場合も含めて残る元ASを判定する。正則性・他の半単純型までの全被覆は継続する。

第294版（2026-11-18 JST）　動く境界の全排除、有限アフィン位相と相反親の対合尺度

非例外対角域で固定位相境界に続き動く境界Jの全閉値を排除した。従って全ての実在候補を覆う親開集合上で、元十五式のアフィン位相スキームは親への有限射であり、各ファイバーの長さは七以下である。また二親の座標が相反する場合、二比率の積が負一となる対象は存在しない。二比率の二つの対応のどちらでも、対合尺度に課した代数的条件δ²=r²を全排除した。位相の最初の六行が残る尺度に一次となることを利用し、閉値で消える可能性のある最高係数で割らずに結果式の共通因子を検査した。

二つの比率対応を別々に元の親と位相に戻す。相反親では新しい二尺度単元および相反跡による復元を使い、二親が相反しない場合も共同親式と双方の元位相式で閉値を判定する。全AS4分類は継続中である。

第295版（2026-11-18 JST）　二標識を交換する対称座標、相反親の跡の全閉復元

平方零元の二標識を交換する作用を、二つの座標の交換と尺度の逆数化にする六座標で記述した。二つの元相反式は同一の四項の等式となり、二親が相反しない域では、この式からnを含む尺度が一意に復元できる。相反親上では、両比率と対合尺度Dから親の跡ηを全閉値で正則に復元できる。候補分母と分子が同時に零となる残余は二次共役の一組に限られ、元位相の二十式から182段の有理係数恒等式でこれも排除した。従って相反親で跡が任意になる例外ファイバーは存在しない。

相反親では全域復元した跡を元の最初の六行へ戻し、kと尺度Dへの射影およびその特殊ファイバーを調べる。ほかの二親では対称四項式で尺度を消去し、両方の元位相式に照合する。

第296版（2026-11-18 JST）　二次の両比率の全排除と任意の二親座標上の曲線上界

非例外対角域で比率の積kjが負一となる元対象を全排除した。二対応と等比率排除を合わせると二つのk²−2k−1の根はいずれの平方零元にも現れない。元二次式のノルムと結果式で七つの開域因子と三つの閉境界数体を検査した。また(u,A)を任意に固定したとき、(n,C,k)と位相を含む全候補の次元は一以下である。これで一般点に続き、特殊な親一点上に二次元族が生じる可能性もなくなった。片側比率の和対応は全域で次元一以下であり、相反親では空である。もう一つの対応でも二つの特定位相尺度を排除した範囲を本文に明記した。

次は二対応の一般域と相反親を元十五位相式に戻し、曲線と有限例外を分離する。特に、共同位相から直接復元した最後の成分が第十の元二次式の解と一致する必要性を使う。全域の存在、正則性、他の中山型との全接合は継続する。

第297版（2026-11-18 JST）　相反親の二比率・対合尺度の有限性と片側の和対応の全排除

相反する二親の全候補は位相も含めて次元一以下で、両内在比率と対合尺度の組は有限個である。特殊な閉値で二次元の例外繊維が生じる可能性を全て調べた。また実内在比率が片側零積を与えるとき、和対応j=2−k上は元の位相二次式からの標数零の恒等式により全排除した。第二対応で残る片側候補は次元一以下で、相反親ではこちらも空である。全比率に共通して規格化された親座標は負一にならない。

有限となった相反親の比率・尺度の閉点に復元位相を代入し、実在の判定を行う。相反しない親では二対応の位相復元と標識交換で得た式を結合し、片側の残余および一般の二次元以下の像を解く。

第298版（2026-11-18 JST）　相反する二親と分数一次の比率対応の全排除

第一形式で主Pfaffianが非零の非例外対角域を考える。相反親Aa=1は二つの比率対応のいずれにも存在しない。分数一次対応では、跡が未決定となる二つの数体と、跡を決めた後に残る三つの数体を元の方程式へ戻して排除した。相反しない親では、位相の三行の間の明示的な恒等式によって分数一次対応を和対応との交点に絞り、交点の二つの比率も排除した。この結果、内在比率が例外値をとらない場合に残るのは和対応のみである。

和対応に端点の和・積と標識交換を適用し、全ての閉比率で元位相を検査する。その結果を既分類の内在比率・正則な十二点被覆・射影正規化群に接続する。

第299版（2026-11-18 JST）　第一形式の三対角面の全閉分類と非零t全域の自己同型群

スカラー中山が±iで第一形式の対称射影を持つとき、x³=y³を満たす全許容係数で存在・正則性・全同型を決定した。対角代表nに対して存在するのはnが−1、3以外のときに限る。t非零では長さ十二の構成被覆の主Pfaffian非零の幾何点が全ての表示を尽くし、いずれもKoszulである。未処理だった非例外内在比率を、二標識交換による一変数の結果と最後の四次体の正の恒等式で排除した。第一形式の非零t全域では、三対角面の外も含めて自己同型群はスカラー群で単冪持上げは自明となる。

第一形式では、t非零・x³≠y³・三次判別式非零で残る係数を扱う。元の平方零元の全域対合と各比率の親位置をこの三変数上で構成し、既分類の構成族への必要包含を調べる。ほかの射影形式およびスカラー中山−Iも並行して扱う。

第300版（2026-11-18 JST）　中山が負恒等の四交換子層の全分類と三交換子の混合成分

スカラー中山−Iで純交換子の次元が四の全代数を、二つの二元二次形式の束に分類した。四単点の場合は一パラメータを逆数と同一視し、重複点を持つ場合は五つの孤立類となる。判別因子とその印が同型を決め、全許容値の正則性・自己同型群・単冪持上げの自明性を得た。純交換子次元が三で反転の奇成分が非零なら、唯一の代数は一生成元が他の三つと反可換な量子多項式環である。その全単冪共役と中央化群も決定した。

純交換子次元三の反転偶成分だけが残る場合、交換子の消滅平面とKlein二次曲面の交わりを用いて分類を進める。第一形式の対角外と第三射影形式についても元の位相・平方零元の構造を調べる。

第301版（2026-11-18 JST）　第一形式全域の平方零元・二つの三次被覆と第三形式の自己同型群

対角外と座標軸を含む第一形式全域で両平方零元の対合が階数二となり、各親比率が一意に定まる。正の中山符号で比率iの親は元三次式の根を標識し、両比率がiなら標識は同じ根に限られる。反対比率−iの親位置と規格化線形位相は二つの三次式の積で正確に表せる。二枚が重なる全係数の方程式と各繊維の相異なる親位置の数を決定した。第三射影形式は全ての非零係数で自己同型群がスカラー群であり、二つの平方零元の少なくとも一方が非零対合を持つ。一点Fermat型では対称な非零係数の一曲線を全排除した。

第一形式の正比率同根の射影三空間と、反対比率の六次被覆に、元の二次必要式と主Pfaffianを戻す。第三形式の両平方零元および中山−I三交換子の残りの交わりの型も個別の元式で判定する。

第302版（2026-11-18 JST）　第一形式の正比率対の四次候補と反対比率の一次元上界

第一形式では、両比率がiの元候補から構成に用いた三一次式が全係数で従う。標識根が単純なら、二本の二次式が有限平坦四次の候補を定め、元の境界Pfaffianもその上で消える。少なくとも一比率が−iの元AS対象について、二つの三次被覆の一方を全排除し、他方の射影係数を明示的な既約曲面上の次元高々一の集合に制限した。一係数消滅面では長さ十二の構成被覆の分岐と主Pfaffianの退化を記述した。親位置の射影境界では、内在比率が零と正負iを除くと三つの位相条件のうち一つを全排除した。

正比率対の主Pfaffian非零の全閉点で正則性を証明し、他比率および反対比率の残る閉集合を処理する。第三形式の親比率も元Pfaffianで調べる。

第303版（2026-11-18 JST）　被約一点の平方ネットの全分類・非分裂Ore拡大と第三形式の親方向

被約一点の六係数平方ネット全体を分類した。射影の六補正が全て零のときだけ対象が存在し、各中山符号で非零パラメータの六乗が同型を決める。一点の平面ネットが完全交差で最高テンソルの指定成分が零なら、Hesse基底の明示曲線上に非分裂Ore拡大が存在する。固定係数での非分裂同型類は射影平面の九元群による商であり、自己同型群も決まる。第三形式では両平方零元の親は常に横断し、両親とも通常の方向にある場合を全比率で排除した。一つの軸対は既分類の係数二分の一の正則族だけを与える。

第一形式の全閉係数での存在と両比率による被覆を処理する。第三形式では少なくとも片方が特殊方向となる残余を、比率と位相の元条件で判定する。

第304版（2026-11-18 JST）　中山が負恒等の三交換子における滑らかなKlein円錐曲線

三交換子で反転奇成分が零、消滅平面がKlein二次曲面と滑らかな円錐曲線で交わる場合を二つの表示に還元した。接線型は全係数で指数増大を示し、対象から外れる。割線型の係数空間は十次元既約有理で、幾何学的一般点が正則である。全ての実在する正則点に対する同型判定を直交相似群、一次元トーラスと一つの対合に帰着し、一般の同型類の次元は五となる。さらに割線型の一径数族が全閉値でKoszul正則であり、径数の符号だけを同一視し、自己同型群と単冪元を決定した。

割線型で正則性が特殊化し得る例外と、Klein円錐曲線が特異な場合を扱う。第一形式の平方自由全射影での存在と、正比率のない対象の候補を詰める。

第305版（2026-11-18 JST）　第一形式の全射影での存在判定と正比率を持つ全対象

第一形式の任意の許容係数と各中山符号で、対象が存在する必要十分条件は標識三次式が平方自由であることと確定した。対角外かつ非零tなら三つの標識根それぞれの四次被覆で、主Pfaffianが非零の部分の長さは少なくとも二である。正の中山符号で一方の比率がiなら他方もiとなり、両者が同じ根を標識する。これら全対象は標識四次の主Pfaffian非零点にちょうど対応し、分岐を含む全特殊値でKoszul正則となる。負符号にも共役で従う。一般比率の親位置の射影境界では、三分岐のうち二分岐を排除した。

第一形式では正比率を一つも持たない対象の排除または分類に集中する。両親の交わり、加法的な比率条件、負比率や比率零を元条件に戻す。第一形式の存在判定自体は完結した。

第306版（2026-11-18 JST）　第三射影形式の全分類と第一形式の二つの親比率の条件

スカラー中山が正負iの第三射影形式を全係数で分類した。存在する射影係数は二分の一だけで、各符号ごとに一つの非零数が同型類を一意に指定する。全対象はKoszul、自己同型群はスカラー群、単冪元は恒等元である。第一形式では両親がともに反対比率となる場合を排除した。両親が横断する有限・非零座標で、通常の二比率が非零ならその規格化した和は二となる。親が交わり、どちらも正比率でなければ、各規格化比率に一を加えた値の積は二でなければならない。射影親境界のうち指定非零条件を持つ通常比率の部分は全排除した。

第一形式の横断する通常比率の和が二の層、親が交わる場合の積条件、零比率および閉端点を解く。中山が負恒等の三交換子でも特異Klein切断を処理する。

第307版（2026-11-18 JST）　中山が負恒等で三つの純交換子を持つ代数の全分類

スカラー中山が負恒等で独立な純交換子がちょうど三つある全対象を分類した。最高テンソルの反転奇成分が非零のときは既知の一つの量子多項式環である。反転偶成分の場合は滑らかなKlein割線型と、二直線を成す二つの階数型だけが残る。各型で元係数の全閉正則条件と同型の必要十分条件を得た。一般の同型類の次元は順に五、三、四であり、全許容点で次数付き自己同型群を明示的安定化群で与える。反転偶の三型では非自明な単冪元はなく、量子多項式環の単冪共役と中央化群にも既証の式を適用できる。

中山が負恒等の二交換子以下に対し、対称部分と交代部分を結ぶ線形写像の型ごとに元代数を認識する。第一形式の通常比率の和と積の二層についても全閉例外を判定する。

第308版（2026-11-18 JST）　第一形式の全係数での横断性と非構成候補の比率条件

第一形式全体で、中山符号に対して反対の例外比率を持つ親を排除した。両平方零元の親の端点座標はすべて非零であり、比率零も存在しない。交わる親平面を、片側積が零の場合と両側積が非零の場合に分けてともに全排除した。したがって、既分類の同根の四次被覆に入らない元対象があれば、二つの横断する親の規格化比率の和が二である。さらに親座標の比が平方零根の比に一致する場合は排除され、残余の二係数への像は高々一次元である。

残る横断通常比率において、元の八行三列の係数表、標識交換・生成元反射による他の位相条件、および主Pfaffianを同時に使う。正比率の全分類、全射影存在、反対比率・零比率・交わる親の排除は保持する。

第309版（2026-11-18 JST）　中山が負恒等の二交換子混合階数四と一点射影の三次係数

中山が負恒等で二つの純交換子を持つとき、反転奇成分の対称射影が階数四となる全代数を二つの可換平面の交差関係に分類した。全特殊値での正則性、同型判定、各群の単冪共役が決まる。混合階数三の一対三固有空間型でも、追加対称方向の自乗係数が零なら全閉正則条件を得た。自乗係数が非零の低い水平階数も判定した。スカラー中山が正負iの被約一点で平面ネットが完全交差なら、二個の横断生成元成分が非零の場合にその根基方向の指定三次係数が必ず消える。第一形式の横断加法比率で一つの二次数体と二つの位相境界も全排除した。

第一形式の残る係数条件に、親を交換する作用と元の高次式を入れて候補を消去する。二交換子の残る混合階数三、反転偶成分、ならびに一点の三次係数が消えた場合も続ける。

第310版（2026-11-18 JST）　スカラー中山の二基点第一射影形式の完全分類

スカラー中山が正負iで二つの被約基点を持つ第一射影形式を全係数で分類した。指定射影に対象が存在する必要十分条件は、付随する三次式の判別式が非零であることである。平方自由な各射影で三つの標識根に付随する長さ四の交わりを求め、元の主Pfaffianが非零の幾何点を取ると、全対象が得られる。各対象はKoszul正則で、標識の変更も含む通常同型を十二行列で判定できる。全次数付き自己同型群はスカラー群またはその位数二の群との直積であり、非自明な単冪元はない。

二基点射影の他の型を既証の正規形と照合する。被約一点の射影、非被約基点、中山が負恒等の二交換子、および非スカラー半単純スペクトルの被覆を続ける。

第311版（2026-11-18 JST）　被約一点の完全交叉ネット全体と特異巡回三次式の分類

スカラー中山が正負i、純交換子が零で被約基点が一点のとき、射影した三つの二次式が完全交叉をなす全対象を分類した。二つの横断生成元を含む最高テンソル成分の最後の例外比も、元の方程式から全て排除した。対象は分裂Hesse族と、共鳴曲線上の既知の非分裂Ore族に尽くされる。ネットに基点がある場合にも、この成分が零で三次テンソルが巡回する全対象を分類した。節点三次曲線では二次元アフィン空間を位数三の群で割った族、円錐曲線と割線の和では一次元アフィン空間を位数五の群で割った族、三角形では一同型類を得る。各族の正則性と全自己同型群も求めた。

基点を持つネットで、三次テンソルがねじれ巡回となる場合と二つの横断生成元を含む成分が非零の場合を扱う。二つの被約基点で階数が低下する乗法束については、旗と平面ネットによる帰着から進める。

第312版（2026-11-18 JST）　中山が負恒等の二交換子における一対三分解および対合の認識

中山が負恒等で純交換子が二つあり、反転奇成分の混合階数が三となる一対三の半単純型を全閉値で分類した。最後の非零等方ベクトルの場合には、係数関数体上で元代数の五次の次元が五十九になり、すべての特殊化も所要の五十六を超える。反転偶の場合には、二次関係からある対合を線形方程式で一意に復元する条件を求めた。この対合を持つ全対象を二つの五次元の族に分類し、正則性、二重標識の境界、同型および自己同型を全許容値で判定した。

反転偶で一致方程式の解が零となる場合と、混合階数三で成分が冪零の場合を扱う。非スカラー中山では二重固有値の分解と、有限位数スペクトルへの還元を調べる。

第313版（2026-11-18 JST）　二基点の釣り合い非退化型の五形式全体と階数低下束の横断旗

二つの被約基点を持つ対称射影の釣り合い非退化型について、五つの射影正規形の全対象と全閉同型分類を統合した。さらに乗法束の階数が低下し、その核が当該一次式を含まない場合の全射影軌道を求めた。第一平面ネットでは二つの射影だけに対象があり、各々で一径数の正則Ore族と全ての同型を求めた。第二平面ネットでは四つの射影のうち三つを標数零の元Pfaffianで排除した。

階数低下束では第二平面ネットの残る横断射影、および核が当該一次式を含む旗を解く。負恒等の混合二交換子と有限位数への還元も進める。

第314版（2026-11-18 JST）　中山が負恒等の混合二交換子の全分類と反転偶のKlein直線

中山が負恒等で純交換子が二つのとき、最高テンソルの反転奇成分が非零の全対象を、互いに交わらない五つの型に分類した。最後の冪零型では全許容値で正則な一変数族と三つの境界類を与えた。反転偶で交換子の直線がKlein二次曲面に含まれる場合も全閉分類を得た。内在的な中心一次元の乗法階数が三なら既知の対合型、四なら四次元可換Frobenius代数、一次汎関数と単元で全対象を表示できる。分裂可換代数を用いた一般の族は六次元である。

反転偶の二交換子でKlein二次曲面への割線・接線となる場合、また純交換子が一つ以下のときの層に進む。スカラー中山が正負iの被約・非被約基点と、一般の半単純スペクトルの有限帰着を並行して検証する。

第315版（2026-11-18 JST）　全半単純中山スペクトルから有界な有限位数の二百八十候補への帰着

全ての半単純中山基底を、十四通りの有限位数を持つ二百八十個の順序なし参照スペクトル上の実在する正則基底と、各固定元スペクトルで有限個の標識に帰着した。参照位数の最大は二十八であり、元の作用素が無限位数なら参照位数は八または十二の約数にできる。トーラスの最高次指標が生成空間の行列式であることを重み付きHilbert級数から導き、実際の四次テンソルの支持格子によってtwistを選んだ。標識間の通常同型と自己同型群を元基底の正規化群作用と中央化群で判定する。固有値が逆数の二組の二重固有値を持ち、四乗が一でない場合は、Calabi–Yau基底ごとに高々六個の平面分解で全対象を得た。

参照スペクトルごとの実在性と全AS分類を解く。高位数で固有値が全て相異なる少数の型から共鳴係数を特定し、二次関係の階数とOre表示で全閉値を調べる。参照集合にはスカラー中山も含まれるので、負恒等の反転偶二交換子と正負iの有限基点の研究を続ける。

第316版（2026-11-18 JST）　二被約基点で乗法束の階数が低下する全対象の分類

中山が正負iで純交換子が零、基点が二つの被約点であるとき、乗法束の階数が低下する全対象を分類した。核が当該一次式を含む旗では一つの一径数正則族に尽くされる。横断旗の第二平面ネットでは一つの射影だけに対象があり、元の全Pfaffianと同値な曲面、二つの同型変換および全次数付き自己同型群を求めた。曲面の開部分の同型類は二つの独立な一変数で指定され、残る二本の曲線の交点も一回だけ数える。全許容値でKoszul AS正則であり、この階数低下層全体で非自明な単冪元はない。

二被約基点の一様乗法束には六つの射影配置があり、残る釣り合い特異配置と非釣り合い三単根配置を扱う。被約一点ネットと有限位数参照スペクトルの正則対象も同時に解く。

第317版（2026-11-18 JST）　被約一点で横断生成元を二個含む最高次成分が零の場合の全分類

スカラー中山が正負iで純交換子が零、基点が被約一点のとき、横断生成元を二個含む最高次成分が零の全対象を分類した。平面ネットに基点がある場合には、左右の三次収縮の階数が落ちる場合も含め、正則な代数は節点三次曲線、円錐曲線と割線、三角形に付随するOre拡大に尽くされる。基点スキーム上の行列の階数条件を非被約点の一次近傍にも適用し、直線基点および残る長さ三の型で新しい対象がないことを証明した。

被約一点では、ネットに基点があり横断生成元二個の成分が非零である場合だけが残る。二基点の一様束の残る配置と、有限位数の非スカラー参照スペクトルを進める。

第318版（2026-11-18 JST）　第一射影形式の二重点境界の全排除

第一射影形式の二つの基点が重なる境界を、二つの補正係数の全値と正負の中山符号の双方で排除した。接ベクトルとの積の非消滅と三次の必要条件を導き、平方零方向の交代形式が階数二の場合を元のSchur条件で消去した。階数零の場合も三次式の単根条件と最高テンソルの収縮を用いて排除した。これにより第一形式を二次式の重根まで含めた全係数で扱え、存在条件は二次式と三次式の判別式がともに非零であることに尽きる。

二被約基点の一様配置で残る二型、被約一点の横断生成元二個の成分が非零となる非完全交叉ネットを進める。有限位数参照スペクトルからは高位数の閉分類を順次取り出す。

第319版（2026-11-18 JST）　有限参照スペクトルの位数七・十四・二十・二十八および位数十六の単純スペクトル

有限参照集合で位数が七・十四・二十八の全スペクトルを、一つの三巡回型のOre拡大で分類した。位数二十の二つの参照スペクトルでも、欠けた巡回支持を含めて全分類した。各スペクトルでの同型類は三次元トーラス一つ、二次元トーラス四つ、一次元トーラス六つおよび四つの個別の同型類により与えられる。位数十六で四固有値が全て相異なる二つの参照スペクトルには、各々ちょうど十六の正則同型類がある。これらの族の全許容値で正則性と全自己同型群を求め、非自明な単冪元がないことも示した。

位数十六で重複度が二・一・一の場合、位数五・十の残る参照スペクトルと、多重固有値の低位数参照を優先する。スカラー中山の二基点に残る一様束も続ける。

第320版（2026-11-18 JST）　二進位数の百四スペクトルへの全半単純分類の帰着

全半単純中山基底の参照先を、位数一・二・四・八・十六の百四スペクトルに縮めた。元の二百八十候補のうち奇数位数成分は中山作用素自身の冪によるtwistで除去できる。逆変換では参照基底の全次数付き自己同型群の中で、位数が一・三・五・七のいずれかを割る元を標識する。非連結群も含めて各固定基底の標識共役類が有限であることを接空間から証明した。位数別の候補数は順に一・四・十八・五十五・二十六であり、通常同型・自己同型・単冪持上げもこの段階を逆にたどって判定できる。

二進位数の表で位数十六の重複固有値、位数八の各重複度、さらに低位数のスカラー・非スカラーの実在基底の被覆を進める。奇数位数成分の明示的な同型類表は、元基底の有限標識と整合させる。

第321版（2026-11-18 JST）　一様三単根配置の境界全体の分類と主射影の冪零収縮

二被約基点の非釣り合い三単根配置で全射影軌道を求めた。追加二次式が境界にあるときは、補正零で既知の節点族、片側補正で一つの正則Ore拡大が存在し、両側補正では全係数で正則対象が存在しない。排除には元Pfaffianの多項式恒等式と元代数の四次商を用いた。主射影でも全係数で二つの平方零標識に付随する交代収縮がともに階数二であり、それぞれの核平面は二標識を結ぶ平面と異なる。

三単根配置の主射影で、二つの親平面の比率と三次式の根の対応から全対象を求める。釣り合い特異配置では二つの正規化射影について親の階数と元テンソルの条件を調べる。

第322版（2026-11-18 JST）　位数十六の全参照スペクトルと負恒等二交換子の単冪元

位数十六の残る二重・単純・単純固有値の二十四参照スペクトルを扱った。高階数支持の三型は一つの一次元トーラス、四つの同型類、二つの同型類をそれぞれ与える。低階数ではCalabi–Yau基底の有限標識、既知の最小共鳴型または三次元正則代数上の符号を指定した対合に帰着した。従って未知の四次元正則基底の探索は位数八以下の参照先に限られる。負恒等の反転偶二交換子についてはKlein割線・接線を含む全層で次数付き自己同型群の単冪元が恒等のみであることも示した。割線上の低い混合積階数を分類し、高い階数の一部を四次元Frobenius代数で記述した。

位数八以下の参照先で、位数二の一対三分解と二対二分解、スカラー中山で残る有限基点や反転偶型を扱う。三次元基底の有限標識は実際の自己同型群内で同定する。

第323版（2026-11-18 JST）　スカラー四分位中山・純交換子零で被約一点をもつ全対象

スカラー中山が原始四乗根で、純交換子が零、対称射影の基点スキームが被約一点の場合を全分類した。標識を二度含む最高テンソル成分が非零なら、根基と結合の条件から比率が有限集合に入り、全ての比率と無限遠で第二基点の存在が従う。消去像を射影入射の閉性で扱い、二十六チャートのイデアル積の所属を検証した。従って実在するのは既知の分裂型・非分裂型Hesse拡大、節点型、円錐曲線と割線の型、三角形型であり、正則性・通常同型・自己同型群は各正規形で確定する。

二被約基点で残る一様な釣り合い特異型と非釣り合い三単根型について、親平面と元関係から正則性および閉じた係数の全候補を決める。

第324版（2026-11-18 JST）　一様二基点の釣り合い特異射影と三単根型の正比率二標識

釣り合い特異型では二種類の追加二次式と係数同型の全作用を決めた。第二射影の両標識の交代収縮は全係数で階数二であり、両核平面が互いの標識を含まない。非釣り合い三単根型の主射影では、二標識がともに正比率を持つ対象を全係数で決定した。両標識は同じ三次式の単根を選び、平方自由なら各根上の二つの二重被覆の全ての閉点・分岐点で正則である。三次式が重根を持つ場合は単根標識の候補でも四次のHilbert次元が少なくとも三十七となり正則対象はない。

両型の主射影で残る比率を有限分割し、被覆に必要な候補を取り出す。負恒等の二交換子と位数八以下の参照スペクトルも並行して分類する。

第325版（2026-11-18 JST）　全半単純基底の七十四スペクトルへの帰着と割線・低位数の実在分類

実トップ支持の対角群の成分群で中山作用素そのものの位数を計算し、奇数位数成分の除去と強い帰納法で組み合わせた。全半単純基底の参照先は七十四スペクトル、二十八円分共役軌道に縮まる。位数十六の二十六個を除くと、既知の局所分類と照合すべき上限は位数八以下の四十八個となる。位数五・十の四単純参照と位数八の偶奇混合四単純スペクトルを全支持・全閉係数で分類した。負恒等の二交換子割線では分解可能な混合核の階数三を全分類し、非分解核側でも四つの二元等方点の四角形をもつ四次元族の全許容値で正則性を証明した。後者を含む八次元族は幾何学的一般点で正則である。

位数八以下の低位数基底を対象に、全奇数の四単純型、三対一の符号分割、スカラー二基点の親比率を進める。負恒等の非分解混合核の一般モデルについては未判定の閉値を扱う。

第326版（2026-11-18 JST）　二基点主射影の正比率の全係数分類と負比率の除外

釣り合い特異型の差射影で、二つの親がともに正比率をもつ全対象を二変数の開部分と明示的な自由対合で記述した。全許容値でKoszul性と自己同型群を決定し、三次式の重根上は二つの通常枝と二つの例外直線の全てで次数四が少なくとも三十七となる。もう一方の射影では、三重交互語が消えると最初の不一致が次数六に現れ、実在点を一つの非零の四次語で規格化できる。三単根型主射影では一方の親が正比率なら他方も正比率となり、負比率は一方に現れるだけでも全係数で不可能と判明した。

両二基点型で親比率がともに通常値となる残余の十分性・存在・同型を進める。位数八の全奇数四単純と低位数の符号対合も扱う。

第327版（2026-11-18 JST）　位数八の全参照と二つの符号平面における純成分の欠けた全層

位数八の全奇数四単純スペクトルの全支持・全閉係数を分類し、二つの孤立表示には元の二次双対に九つのコロン等式を与えた。重複度二・一・一の十二スペクトルでは、二型が各々四つのClifford型Ore拡大、一型が符号対合の均衡三対一型で尽くされる。既知の三対一・二対二の結果と併せ、位数八の二十七参照と位数十六の二十六参照は全て扱え、七十四のうち残る参照先は位数四以下の二十一以内となる。符号対合の二対二で片側の純四次成分が欠ける領域を全分類した。負恒等の二交換子割線では巡回作用素の全Jordan型で幾何学的一般点の正則性を示し、四点スキームの射が閉埋込みでない全体を閉値ごとに判定した。

位数四の四単純・重複固有値で全支持を分類し、符号対合の両純成分が残る領域およびスカラー二基点の通常比率を解く。

第328版（2026-11-18 JST）　位数四の四単純スペクトルの全閉分類

四固有値がちょうど一・原始四乗根・負一・反対の原始四乗根となる全AS正則代数を分類した。三つの関係指標について、支持の必要条件と元の全小行列式により九つの許容支持を得た。通常同型類は四つの一次元トーラスと二十八点である。混合関係の射影が全許容点で可逆で、二つの二元関係も非退化であることから、純四次成分が加わる支持を含めて全係数で二次PBW性と正則性を証明した。全自己同型群も決定し、非自明な単冪元は存在しない。

位数四の重複度二・一・一と二固有値型、スカラー中山の二基点に残る親比率、負恒等の反転偶型を進める。

第329版（2026-11-18 JST）　三単根二基点全体と釣り合い特異境界、位数四の二・一・一型

二被約基点の一様非釣り合い三単根型を全て分類した。主射影は明示曲面の自由対合による商で、分岐点を含む全閉値で自己同型群は次数倍率のみである。釣り合い特異型の境界射影も各符号で射影直線から三点を除いた族と確定し、全許容値で正則、自己同型は次数倍率のみである。主射影で一標識が正比率なら他方も必ず正比率となる。位数四の重複度二・一・一の十スペクトルについて全閉分類を得た。全大域参照から、位数四のこの十個および四単純一個をも除けるので、残る四次元基底の参照先上限は十スペクトルである。

釣り合い特異型の主射影の両通常比率を処理し、スカラー以外の低位数参照では真の符号対合と原始四乗根の二固有値型を解く。負恒等では正準二平面の乗法が単射である場合と小交換子を扱う。

第330版（2026-11-18 JST）　反対代数による残り七基準スペクトルと四乗根三対一の内在的平面

既存のCalabi–Yau分類を用い、反対代数による同型・群・単冪共役の保存を合わせると、分類を続けるべき四次元の半単純基底は高々七種類のスペクトル上に限られる。スカラーは負恒等と原始四乗根の二種、真の符号対合が三種、原始四乗根の二固有値型が三対一と二対二の二種である。四乗根三対一型では全対象が内在的な二次元空間をもち、その二つの奇関係は可逆な二元相似変換のグラフに出る。全混合係数と純成分の階数を決定し、残る存在条件を交代階数四の三元四次テンソルに帰着した。

七スペクトルの各々で未被覆の実在層を解き、二基点に残る親比率、負恒等での二交換子の接線と割線、真の符号対合および四乗根二固有値の元関係の分類を進める。

第331版（2026-11-18 JST）　四乗根三対一型の完結、負恒等の巡回割線、二基点の負例外排除

原始四乗根の三対一固有値の基底について、全対象・全閉値の正則性・同型・自己同型と単冪を決定した。従って四次元の未完の半単純基準スペクトルは反対代数を用いて高々六種類となる。二対二の原始四乗根型では両純成分のある偶階数二の反対角枝が一本のアフィン直線で、各自己同型群は乗法群と二個の位数二群の直積である。真の符号対合三対一では第四冪層が零の三次型を完結した。負恒等の二交換子・割線型における巡回な混合階数三では退化する二元束も含め、因子曲線と二つの定数二次代数の次数九の成長から全閉値を判定した。スカラー四乗根の二被約点の差射影では、負の例外比率は他方の親によらず存在しない。

六スペクトルに残る全対象を分類する。二被約点では主差射影の両通常比率、負恒等では割線の階数四および接線、真の符号対合では四次層と二固有平面、原始四乗根二対二では残る混合成分を調べる。

第332版（2026-11-18 JST）　三重負の真の対合と負恒等二交換子の割線型全体

三重負・単純正の真の符号対合中山型を全係数で分類した。五つの四次表示を含む全層の存在、同型条件と自己同型群を決定し、非恒等の単冪元は存在しない。これで未完の半単純基準スペクトルは負恒等、スカラー四乗根、三重正の符号対合、二対二の符号対合、二対二の四乗根の高々五種類となる。負恒等の二交換子・Klein割線型は混合階数四が整数係数の普遍恒等式で排除され、全層の判定が揃った。二基点の差射影では交差する両通常親の片側積を排除し、残る比率の積は巡回符号に等しい。横断する両通常親の一方が水平方向の無限遠にある場合も全て排除した。

残る五つの基準スペクトルで全層の閉分類を続ける。二基点の通常親では交差する有限非零共鳴比率と横断する有限水平チャート、負恒等では接線の残る高階数、符号対合では三重正の第四冪層と二対二、原始四乗根では二対二の残る成分を扱う。

第333版（2026-11-18 JST）　残る四基準スペクトルと負恒等の二交換子型全体

三重正・単純負の真の符号対合を完結した。単純方向の第四冪が非零の残余は正確に八同型類で、全群は乗法群と位数八巡回群の直積である。他層を合わせ、未完の四次元半単純基底の参照先は負恒等、スカラー原始四乗根、二対二の符号対合、二対二の原始四乗根の高々四スペクトルとなる。負恒等では二交換子型の最後のKlein接線で、全固有値・全Jordan型をスペクトル模型に統一し、この交換子数の全対象を分類した。原始四乗根二対二では両純四次成分が非零で純ブロックが階数二の全体を分類した。正則 locus、例外閉点、全点での自己同型群と単冪を決定した。

負恒等の零・一交換子などの残余とスカラー四乗根の基点退化層、真の二対二対合および四乗根の二固有平面で残る関係階数を分類する。スカラー四乗根の二被約点では交差または横断する通常親を扱う。

第334版（2026-11-18 JST）　四参照の全体表と二基点で交わる親の二軸排除

反対代数と全既分類を合わせて未完の四参照を一つの系にまとめた。釣り合い特異型の差射影で二つの通常親が交わり、いずれかの水平座標軸を共通方向とする場合は全閉値で存在しない。水平方向yでは一変数行列式の最大公約数、方向xでは元語の七相の消去と一つの八次および一つの六次Pfaffianの恒等式から判定した。

交差する両通常親の残りはx+hyでhが非零のときのみである。横断する両通常親は有限水平チャートに限る。これらと四基準スペクトルの残余を分類する。

第335版（2026-11-18 JST）　交差する通常親の全排除、負恒等の反転偶一交換子、二固有平面

スカラー原始四乗根の二被約点の差射影で、二つの通常親が交差する場合をすべて排除した。残っていた共通方向x+hyは元語のCramer解で二変数有理関数に還元され、八次Pfaffianの自由相係数は必ず非零、さらに全対称六方向のPfaffianに対する一次恒等式が得られる。負恒等の一交換子反転偶型は全閉値での正則性、同型と自己同型を決定し、定階数束では二つの二元四次式と一個の終結式で条件が尽くされる。二対二の原始四乗根では片側のみ純成分が生じる純ブロック階数二を完結した。真の二対二符号対合の分離混合関係が双方可逆な場合はちょうど三代数である。

二被約点の両通常親に残る横断有限チャートの階数低下、および他の局所基点型を処理する。負恒等では一・零交換子の反転奇成分、二対二の符号対合と四乗根では残りの混合ランクを分類する。

第336版（2026-11-18 JST）　二被約基点型の全分類と二重点の非零交代収縮排除

スカラー原始四乗根で対称六関係の基点が二つの被約点となる全域を分類した。差射影で横断する両通常親は片側比率、通常の線形階数三、階数低下、両可換を含めて全閉値で排除される。従って釣り合い特異型の差射影は平方自由な正比率族のみであり、境界射影、一様な残り五配置、非一様型と合わせて二被約点の全対象を被覆する。長さ二の一点局所では非零交代収縮を全て排除した。原始四乗根二対二の混合二関係では五つの非零混合束候補を確定し、接線型の二対象、零混合ブロックの一対象を決定した。二対二符号対合では分離混合係数が零の指定層を完結し、補方向一文字の場合には全閉点でOre表示を得た。

原始四乗根二対二の割線型、符号対合二対二の残余、スカラー四乗根の局所二重点と基点なし、負恒等零・一交換子の反転奇層を分類する。

第337版（2026-11-18 JST）　負恒等の巡回欠損零、符号不変四固有線、一交換子混合階数五全体

負恒等の零交換子・最大混合階数では対称射影の基点を特性多項式の長さ四スキームと同定し、四単根の全同型・全群を四文字置換と整数格子で決定した。積一の符号変換を全て保つ部分は三つの四次行列の階数・非零条件のみで全特殊値を含めて分類でき、対角量子環以外の実例もある。一交換子反転奇の混合階数五はすべてのJordan型で閉分類を得た。零交換子混合階数五の二重固有面の一部も判定した。スカラー四乗根の長さ二一点は全て三元正則Ore拡大に帰着し、基点なしでは次数二の射と巡回制約が最大階数六十の射影を排除した。多重次数のコサイクル降下は七十四の広い参照先を三十八に圧縮するが、現在残る四スペクトルの個数はこの圧縮で減らない。四乗根二対二の主要割線曲線で正則性と全同型を確定した。

負恒等零交換子では四固有線の一般支持と退化Jordan型、一交換子では低い混合階数を処理する。スカラー四乗根の空基点の階数降下、二対二スペクトルの残る共鳴係数で存在と全群を決める。

第338版（2026-11-19 JST）　原始四乗根の二固有平面と非空スカラー基点の完結、三参照への帰着

原始四乗根の二対二の固有平面は最後の二つの共鳴曲線を含めて全閉分類を得た。半単純四次元基底の未完のスペクトルは負恒等、スカラー原始四乗根、二対二の符号対合の高々三つとなる。スカラー原始四乗根の局所二重点はアフィン直線、一孤立類、射影平面から二直線を除いた部分の位数二商に分類され、これで非空基点の全分割と正次元の場合が完結した。基点なしでは逆三次形式を持つヒルベルト関数の二部分をともに排除した。負恒等の最大混合階数では全Jordan型で三次Koszul空間に分解テンソルがなく、四単根の少なくとも一固有線で明示親関係が必ず生じる。混合階数五の四固有点上の一部を共鳴込みで分類し、真の符号対合には新たな二元束の閉分類を得た。

三参照のうちスカラー四乗根では基点なし・逆三次零・巡回階数降下の層を判定する。負恒等では零・一交換子に残る混合成分、二対二符号対合では残る二混合関係を分類する。

第339版（2026-11-19 JST）　スカラー原始四乗根の全分類と残る二符号スペクトル

スカラー原始四乗根の空基点は、逆三次形が消える場合も、線形シジジー空間の自己随伴作用と元の純平方関係の矛盾から全て排除された。非空基点・全交換子数の分類と合わせると、未完の四次元半単純基底は負恒等と二対二符号対合の二参照に限られる。負恒等では一交換子・混合階数四の半単純二対二を全係数で分類し、零交換子・混合階数四の平衡部分と一定の四次変形、最大階数の単一Jordanブロックの排除、混合階数五の二重点と二単点の排除を得た。符号対合の両純関係・奇階数四も全閉値で完結した。

二対二符号対合では両純関係の残る奇階数二の束を、負恒等では零・一交換子それぞれの残る反転奇作用素と四次位相を分類する。非半単純逆twistの全群と中央化群の最終照合も残る。

第340版（2026-11-19 JST）　負恒等の二固有値巡回型と一交換子混合階数四の完結

負恒等・零交換子の最大混合階数で二固有値の二通りのJordan型を完結した。三と一の分割は空、二と二は二点を除くアフィン直線と別のアフィン直線の非交和となり、両族で全自己同型と単冪中央化群を決定した。四単根では三文字項の反復文字または欠字が一種類だけの全場合を、残りの係数に制約を課さず排除した。一交換子の混合階数四は冪零二ブロックの全排除により半単純・非半単純の双方で完結した。

二つの残余スペクトルについて、負恒等の一交換子混合階数三、零交換子の三から六、二対二符号対合の奇階数二で残る位相を決定し、非半単純逆twistの群監査へ進む。

第341版（2026-11-19 JST）　負恒等・最大混合階数の全重根と四固有点の階数五

負恒等の零交換子・最大混合階数において、二重根と二単根についても全閉係数を決定した。これで重根を持つ反転奇作用素の全Jordan型が完結し、同階数の残部は四単根だけである。混合階数五の半単純な四被約固有点は片側の全閉値を排除して完結し、中心二次元が反復固有平面を消すより広い層も分類した。混合階数四では半単純で二つの平方関係が横断する場合および冪零で二元核が割線の場合を、一交換子では星の中心平方を含む束を分類した。二対二符号対合の奇階数二では両母線型の排除と接線の階数降下部分の全分類を得た。

負恒等の零交換子の四単根、低い混合階数の残部、一交換子・混合階数三に残る束を決定する。符号対合では割線と接線に残る係数条件のAS正則性を検査する。

第342版（2026-11-19 JST）　負恒等・零交換子の混合階数四の完結と二符号対合の全境界

負恒等・零交換子の混合階数四について、半単純二平面・冪零二ブロックの全ての閉パラメータ、存在、通常同型、全群を決定した。冪零型の同型類は二つの非零座標と一つのアフィン座標で一意に指定される。階数三の冪零型も中心一次元の完全零化元対と三元完全交差の判定で決着し、半単純型では四元数関係から非零な中心二次元と三元部分環を得た。階数五の非等方中心部分には一般化Weyl代数の族を得た。一交換子の水平束と符号対合の隣接階数降下の全境界も完結した。符号対合でなお正則性の判定が必要な箇所は開いた平面族と曲線族だけである。

負恒等では零交換子の階数三半単純・階数五・四単根最大階数、および一交換子の冪零または中心平方と結合する束を処理する。符号対合の開平面と開曲線では全点の正則性を直接判定する。

第343版（2026-11-19 JST）　四単根の非中心対称スペクトルにおける二文字項零の全分類

負恒等・最大混合階数の四単根で相補二対の固有値和がどれも等しくないとき、二文字交互項が全て零なら、既分類の符号不変部分以外に正則な通常同型類はちょうど二個ある。三文字項の頂点支持を二十八型に絞り、閉値を含む有理数上の消去で一型だけが残った。三固有値が正三角形型の位数三アフィン対称性を持ち、残る固有値はその中心となる。二個ともねじれ三元正則代数のOre拡大であり、全群と単冪条件を決定した。別に三つの固定固有値型では二文字項に制約を課さず、全係数が符号不変部分に限られることも証明した。

四単根の二文字交互項が非零の領域と中心対称スペクトルについて、反復文字の支持と対称ブロックの階数からさらに絞る。他の負恒等混合階数と符号対合の二開族も並行して進める。
