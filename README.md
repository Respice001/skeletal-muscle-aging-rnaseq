# ヒト骨格筋の加齢と遺伝子発現

[技術報文｜ヒト骨格筋の公開RNA-seqから加齢関連の所見はどこまで一致するか](report.pdf)

同じ骨格筋データから得た結論が、統計手法、検定対象遺伝子、コホート、標本数によってどの程度変わるかを調べる。遺伝子別効果、Hallmark経路、共発現モジュールの3つの水準を扱う。
具体的には公開RNA-seqデータを使い、試料と検定対象遺伝子を揃えたうえで、解析手法の違いが結果の解釈にどう影響するかを検証した。
例としてMayo・GSE97084では、手法間の有意遺伝子数の差は29件だったが、両手法の和集合5,147件のうち433件（8.4%）は片方でのみ有意だった。



| データ | 発現入力 | 対象と対比 |
|---|---|---|
| [GESTALT・GSE129643](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129643) | Salmon定量値からtximportのlengthScaledTPM | 53人（22–83歳）。性別で調整した10歳当たりの傾き。群間比較は40歳未満17人と65歳以上18人 |
| [Mayo・GSE97084](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97084) | 公開された2つの遺伝子カウント表 | 訓練前の異なる52人。若年29人と高齢23人 |
| [Wageningen・GSE159217](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159217) | 試料別カウント | 男性38人。若年20人と高齢18人 |

## 解析を読む順序

1. **試料を確認し、連続年齢の効果を推定する。** [gestalt.R](analysis/gestalt.R) で試料IDと属性をGEOに照合し、発現量の分布・PCA・試料間相関を確認する。性別を調整した10歳当たりの発現変化を推定し、試料の接頭辞や組成マーカーを考慮した場合の感度を調べる。
2. **別の集団でも同じ方向の効果が見えるか。** [mayo.R](analysis/mayo.R) は反復測定のうち訓練前のみを使う。[wageningen.R](analysis/wageningen.R) は男性の試料別カウントを照合する。どちらも高齢群と若年群を比較する。
3. **手法と検定対象を揃えると何が残るか。** [compare_cohorts.R](analysis/compare_cohorts.R) はGESTALTも年齢の両端で群分けし、3コホート共通の13,415遺伝子でedgeR・voomを比較する。Hallmark経路はGSEAとcameraで調べる。[diagnostics.R](analysis/diagnostics.R) ではGESTALTの連続年齢モデルをvoomでも評価し、QC除外の感度を調べる。
4. **共発現構造は外部でも保存されるか。** [discovery_network.R](analysis/discovery_network.R) は年齢を使わず発現量とMADで対象遺伝子を選び、GESTALTでモジュールを推定する。[mayo_network.R](analysis/mayo_network.R) と [wageningen_network.R](analysis/wageningen_network.R) は、外部での構造保存と、発見側の固定PC1負荷量で投影したスコアの年齢群差を調べる。
5. **標本数を揃えると有意判定はどれほど変わるか。** [module_sampling.R](analysis/module_sampling.R) は外部コホートから若年11人・高齢13人を各500回抽出する。Wageningenについては、固定したハブ遺伝子の共発現密度の群間差も検討する。

GESTALTの連続年齢モデルではBH FDR < 0.05の遺伝子がedgeRで4件、voomで0件だった。高齢群対若年群の比較では、酸化的リン酸化経路が3コホートで低下方向を示し、GSEAとcameraの両方でFDR < 0.05だった。

## 再現手順

Linux x86-64またはWSL2のLinuxファイルシステムで実行する。Conda環境にはR 4.5.3、edgeR 4.8.2、limma 3.66.0、fgsea 1.36.2、WGCNA 1.74、Python、curlを含む。ネットワーク接続と数GiB以上の空き容量が必要。リポジトリのルートで以下を実行する。

```bash
conda create -n muscle-aging --file environment/linux-64.txt
conda activate muscle-aging
python run.py all
```

| コマンド | 入力と出力 |
|---|---|
| `python run.py inputs` | 配布元の8ファイルを取得し、展開・メタデータ生成を含む101件を照合。既存入力の不一致はエラーとして表示 |
| `python run.py reference` | 同梱の参照表から集計し、図2–4、S1–S2のPDFを `results/reference_figures/` に生成。モデル計算・ダウンロードは不要 |
| `python run.py all` | 入力照合、9段階の解析、保存値との照合、図2–4、S1–S3を順次実行。表は `results/tables/`、図のPDFは `results/report_figures/` |
| `python run.py verify` | 全解析後のモデル出力を再照合し、`results/refit_check/` に差異と図用データを出力 |
| `python run.py figures` | 全解析後の照合と6図の再描画。S3にはWGCNAで生成される `data/derived/wgcna/discovery.rds` が必要 |

`all` は上記の順に毎回再計算する。入力のURL・SHA-256は `sources/`、WGCNAの設定は `config/wgcna.json`、比較基準となる表は `reference/`、再描画用スクリプトは `figures/` にある。ステップ名と実行メッセージは端末に表示される。

### 照合基準

参照値がある列は、まず文字列として完全一致を調べる。遺伝子・経路・モジュールはIDで照合し、図用表では行順も確認する。件数、モジュールの部分抽出有意頻度、FDR < 0.05の判定は一致を要求する。連続値は相対差1e-5、絶対差1e-8を基本とし、p値・調整p値の絶対許容差は0とする。logFCの絶対許容差は1e-5とし、同一環境での再計算で観測された最大絶対差（約6.35e-6）を含む。図用表では相対・絶対許容差をともに1e-5とする。完全一致セル数・許容差内セル数・超過例は各検算先の `comparison.json` で確認できる。

### 解釈上の制約

- 年齢との関連は横断データに基づく。10歳当たりの効果と高齢群対若年群の効果は単位が異なる。3コホート比較でも年齢幅、性構成、定量法は異なる。
- 主解析の有意水準は原則BH FDR < 0.05。共通集合で検定対象外の遺伝子（TGFAなど）に、有意・非有意の判定はできない。図3の95%信頼区間は遺伝子別の区間である。
- モジュール構造の保存と、投影したモジュールスコアの年齢群差は別々に評価する。図S3の辺は発現相関に由来する。部分抽出の有意頻度は、この外部標本と固定済みモジュールに条件付けた値である。
- 合成した検定統計量の順位に同値がある。GSEAの微小なp値や並列計算の再現性は、固定した環境でも個別に照合する。

解析の起点はGEOで配布される定量値・カウントである。GESTALTの定量値はhg19に基づく。GEOに注釈リリースの記載がないため、配布ファイルの遺伝子IDとシンボルを用いる。経路集合にはMSigDB Hallmark 2024.1.Hsを使用する。

### 生成AIの利用

解析方針の検討、コードの作成・修正、実装の検証、結果の解釈とその限界の検討、図表・報文の作成に生成AI（ChatGPT）を利用した。
