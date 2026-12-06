# RabbitTree

RabbitTree 的建树入口是 C++ 程序 `rabbittree`。它为每份组装 FASTA 构建一个 BinDash
Sketch，用倒排索引求阈值连通分量，均衡选择骨架，用 CCPhylo 的 DNJ 构建骨架树，再按
Sketch 距离放置其余样本。输入的每个组装在完整树中占一个叶节点。

## 从 FASTA 到树

在 Linux 上使用 C++17、OpenMP 和 zlib 编译。运行时提供 CCPhylo 可执行文件。

```bash
make -j
./rabbittree --samples taxa.tsv --dnj /path/to/ccphylo --threads 128 --output result
```

可用 `make check` 检查双侧序列采样、骨架选样和原生放置。

`taxa.tsv` 至少包含以制表符分隔的 `taxon`、`path` 两列。标签必须唯一，可使用字母、
数字、点、连字符和下划线。每个路径相对于清单所在目录解析。支持多 contig 和 gzip。
使用新的输出目录，完整树写入 `result/tree.nwk`，计时、骨架大小和放置数量记在
`result/summary.json` 中。

默认使用 k=19、16,384 个桶、0.05 的分组阈值和最多 2,000 个骨架样本。样本都能进入
骨架时直接得到全量 DNJ 树。超过骨架预算时，C++ 程序按分量均衡选样，再并行进行
Fitch–Margoliash 加权最小二乘放置。每个工作线程复用一行查询到骨架的距离和树遍历缓冲区。
`--backbone-size` 可调整预算，`--mode full-dnj` 可显式使用全部组装建树。

近缘距离实验可加 `--distance-model flanks`。程序只在 BinDash 阈值分组中存在邻居的
组装上采样双侧序列，每个桶保留一个锚点和中间 32 个碱基。直接 BinDash 距离达到近邻
条件的样本对，使用两端都唯一的共享锚点估计中间序列的替换距离。证据不足或距离较远
的样本对沿用 BinDash 距离。默认距离仍为 `mash`。

`--distance-model flanks-core` 是另一项可选实验：使用四倍桶数的双侧序列采样，在每个
BinDash 连通分量中建立采样锚点索引，重新扫描组装，找回每个成员都恰好出现一次的
位置。近邻距离优先在这批共同位置上计算，避免不同样本对比较不同的区段。共同位置
不足时退回成对双侧匹配，远缘样本对仍使用 BinDash 距离。此模式增加 FASTA 扫描和
内存开销；共同位置可能随分量的多样性减少，需要分别评价近缘和跨类群数据。

## 代码范围

| 入口或模块 | 内容 |
| --- | --- |
| `rabbittree.cpp`、`sketch_store.h`、`placement.h` | C++ 主流程、BinDash 距离内核、均衡骨架选样与距离放置 |
| `flank_sketch.h`、`core_flanks.h` | 双侧序列采样、唯一锚点检索和分量共同位置恢复 |
| `run.py` | 共用 C++ Sketch 内核的 Python 实验入口，可调用 APPLES-2 重放历史骨架实验 |
| `marker_pipeline.py` | 独立标记实验的 DNA 位置索引、核苷酸 profile 检索、部分命中回填、密码子相位筛选、位运算 p-distance、全量 DNJ |
| `pooled_fasta.py` | 31 个核苷酸标记的完整 B 流程，包含 DNJ 和局部拓扑精修 |
| `marker_budget.py` | 固定预算 single/paired NNI 与较宽 wide 候选对照 |
| `marker_nni_audit.py`、`marker_local_refit.py` | 全树双 NNI 离线评分、首个淘汰阶段追踪与固定局部范围的数值重拟合；不作为默认精修 |
| `marker_refine*`、`marker_crosscheck*`、`marker_spr*`、`marker_pooled*`、`marker_scope*` | 位点评分、跨标记复核、SPR、冲突选择和局部复评分 |
| `nni_reachability.py`、`tree_regions.py` | 完整树上的单步 NNI 可达性、共有分支及差异区域诊断 |
| `marker_quartets.py`、`split_pool.py` | 用各 DNA 标记的四元组为候选分支评分，再用动态规划从 B 树和快速树中选择相容分支 |
| `marker_phase.py`、`marker_columns.py`、`marker_scale.py`、`marker_panel.py`、`marker_stability.py`、`locus_extension*` | 相位与列质量、标记尺度、扩展标记、配对稳定性和额外 DNA 区段实验 |
| `test_*.py` | 对应模块的正确性与不变量测试 |
| `vendor/` | 编译所需的共享 C++ 源码快照和许可证 |

独立标记实验自带固定细菌标记库。重放标记 B 对照使用 HMMER 和 CCPhylo，
历史快速似然对照使用 IQ-TREE。另提供下述不调用 IQ-TREE 的原生 C++ 精修实验入口。

## 原生 DNA 位点精修（实验选项）

```bash
make -j rabbittree-site-refine
make check-sites
./rabbittree-site-refine --alignment selected_markers.fna \
  --tree sketch_backbone_placed_B.nwk --output refined.nwk --report refine.json \
  --threads 32 --rounds 4 --candidates 64 --model-sites 2048 \
  --model-passes 2 --branch-passes 2
```

该入口接受已有 Sketch 分组、骨架和放置产生的完整树，以及相同叶集的 DNA 比对。
它只改变后续拓扑精修，不替换 Sketch 构建和骨架选样。起始树必须是无根二叉树；
度为二的 Newick 根会被抑制。真正的多分叉须先用下文的 DNA 解析步骤处理。
恒定位点与缺失状态保留，重复位点模式压缩后按出现次数计权。

核心全部为 C++，只需 C++17 和 OpenMP，不调用 IQ-TREE、Python 或其他似然库：

- 从输入 DNA 估计碱基频率，并在确定性抽取的列上有限轮拟合 GTR 交换率和 Gamma 形状。
  `--calibrate-branches 2` 可先用初始模型校准两遍枝长，再拟合模型参数；默认关闭，供配对消融。
- 四个速率类别各自保存缩放因子，先混合各类别似然，再取对数；不是给位点硬分档。
- 每轮生成每条内枝的两种 NNI，用子集似然排序，再对最多 64 个候选使用完整比对评分。
  原连接和替代连接都重新拟合相同的五条局部枝，不沿用 F81 的正分筛选名单。
- 并行处理互不冲突的换枝，随后重新计算整树似然；未改善时缩小批次或回滚。

模型参数、枝长与候选评分只读取 DNA 和当前树，不接收参考拓扑、分类标签或 IQ-TREE
拟合参数。报告保留拟合轨迹、每轮候选和实际接受的连接。有限轮模型拟合和 NNI 搜索
不等于最大似然收敛；预算内没有通过的换枝也不代表全部 NNI 都已排除。
此入口不保证参考一致性改善，仍为实验选项，不修改默认流程；
报告中的时间始于缓存比对，不能称为 FASTA 到树耗时。

`dna_site_model.h` 的 GTR 概率、导数、Gamma 条件均值经过解析式及独立数值核验。
`test_dna_site_tree.cpp` 用小树祖先状态穷举核验完整似然、两种 NNI、五枝拟合，
同时检查缩放、换根、线程确定性和整树回滚。检查代码不依赖外部建树工具。

## Python 实验模块的构建与检查

需要 Python 3.11+、Linux 上的 C++17/OpenMP 编译器（现有脚本使用 `g++`）、
Python 开发头文件和 zlib 开发头文件。使用当前 Python 环境安装依赖并编译：

```bash
cd RabbitTree
python -m pip install -r requirements.txt
python build.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m unittest discover -s . -p 'test_*.py'
```

也可只编译所需部分：

```bash
python build.py --targets markers refinement
python build.py --targets sketch
```

原 `build_native.py`、`build_marker_seed.py`、`build_marker_refine.py`、
`build_locus_extension.py` 入口仍可单独使用。编译产物位于 `_build/`，不纳入源码。
编译沿用 `-march=native`；换 CPU 或 Python 环境后重新编译，不复制旧 `.so`。

## 独立的 31 标记实验对照

`taxa.tsv` 至少有 `taxon` 和 `path` 两列，以制表符分隔；每行是一份 FASTA，
一个 assembly 的全部 contig 对应一个叶。DNA 入口的 `path` 请使用绝对路径，
标签使用唯一的字母、数字、下划线、点或连字符。

```bash
python pooled_fasta.py \
  --manifest /path/to/taxa.tsv \
  --hmmer /path/to/hmmer/bin --dnj /path/to/ccphylo \
  --output /path/to/new-result --threads 128
```

B 流程用于重放已有的标记树实验。程序提取 31 个编码 DNA 标记，在相位可靠的第 1、2 位上计算
p-distance，以全量 DNJ 生成起始树，再用标记位点对 NNI 和短程 SPR 候选评分。
程序内置冻结的 15／16 个标记分组，按本次标记库推导列范围。
输出目录使用新路径。完整树写入 `tree.nwk`，同一次运行的 DNJ 对照保存在
`pipeline/tree.nwk`，B 树保存在 `refinement/tree.nwk`。子支 SPR 供单独的实验使用。

需要快速最大似然精修时，给同一命令加上 `--iqtree-fast /path/to/iqtree3`，并指定新的输出目录。
程序从 B 树出发，在相同的第 1、2 位 DNA 比对上运行 IQ-TREE 的 `--fast` 搜索，
使用 GTR+Γ4、种子 42，线程数取 `--threads` 与 32 中的较小值。
程序核对全部叶名后将精修树写入 `tree.nwk`。`metrics.json` 记录 FASTA 到最终树的耗时，
以及 IQ-TREE 的命令和阶段耗时。

实验性选项 `--iqtree-fast /path/to/iqtree3 --marker-quartets` 在同一份比对上并行推断
31 棵标记树。它按各标记的有效变异位点数、重复序列和内部枝长加权，只从 B 树与
快速树已有的分支中选择彼此相容的连接。`tree.nwk` 包含全部输入叶，枝长由原始
第 1、2 位 p-distance 重新估计。可以用 `iqtree_fast/iq.treefile` 查看同次搜索的
原始快速树。不同组装面板上观察到了改善和退步。

内置的 `markers/bac31/` 共 4.83 MiB。31 个细菌标记基因的名单沿用 AMPHORA2。
DNA 模板由 19 个固定版本的 NCBI RefSeq 参考组装提供，共 529 条注释编码序列。
参考序列已用 MAFFT 完成核苷酸比对，并用 HMMER 为每个标记建立 DNA 模型。
组装编号、来源和模型校验值随库提供。[AMPHORA2 论文](https://pubmed.ncbi.nlm.nih.gov/22332237/) · [参考序列来源](markers/bac31/references.json) · [模型清单](markers/bac31/profiles.json)

处理新一批细菌组装时，程序直接从本地模板建立位置索引，在输入 FASTA 中搜索标记并重新
生成比对、距离和树。端到端计时涵盖这些步骤。单个组装命中的标记可在
`pipeline/calls.json` 中查看。要重放使用其他兼容库的运行，可传 `--library /path/to/library`。

## 历史 BinDash 与 APPLES-2 对照

```bash
python run.py --samples /path/to/taxa.tsv --output /path/to/new-sketch-result \
  --dnj /path/to/ccphylo --apples-source /path/to/apples \
  --threads 128 --backbone-size 200
```

默认使用 C 的 `balanced` 连通分量均衡选样、k=19、16384 桶、分组阈值 0.05。
骨架预算默认 2000，小批输入以实际样本数为上限。`--selection farthest`
保留 D；`--mode full-dnj` 不做放置，也不需要 APPLES-2。

## 可选精修

```bash
python marker_budget.py --alignment /path/to/selected_markers.fna \
  --initial /path/to/dnj.nwk --configuration /path/to/marker-config.json \
  --output /path/to/new-refinement --mode paired --threads 128
```

配置只包含 `marker_ranges` 和 `split`：前者为当前选列比对中各标记的
零起点、右端开区间；后者为冻结的 `propose`/`check` 标记分组。
范围必须对应实际使用的比对，不能把另一个标记库的列号直接套用。
`single`、`paired` 均保留 64 个精评分名额；`wide` 为较宽预算对照。
`pooled_fasta.py` 支持通过 `--configuration` 重放已保存的分组和列范围。

C++ 精修内核可以保留放置产生的多分叉：仅在两端均为三度节点的内部边
提出 NNI，短程 SPR 也只穿过三度内部节点。多分叉子树仍参与全树 DNA
似然计算，不会自动二叉化；`wide` 没有合法候选时保留原树。

对于必须接收二叉起始树的外部搜索器，实验性头文件
`distance_resolution.h` 提供单独的 DNA 解析步骤：计算一个多分叉各侧
固定子树之间的平均 DNA 距离，用完整 Q 搜索的局部 NJ 解析，保留全部
原有分裂、叶和原枝长。它记录新增零长度边，不能把这些边算作已获支持的
关系；该步骤不接入默认流程。后续调用 IQ-TREE 时，似然搜索属于复用
IQ-TREE 的算法，不能归为 RabbitTree 自研内核。正确性检查：

```bash
make check-resolution
```

## 全树 NNI 诊断

```bash
python marker_nni_audit.py --alignment /path/to/selected_markers.fna \
  --initial /path/to/dnj.nwk --configuration /path/to/marker-config.json \
  --output /path/to/new-nni-audit --threads 128
```

该入口在完整无根二叉树上保留每条内部边的两种 NNI，共 `2*(N-3)` 个，
并追加固定的 16 个 SPR。另运行同一边排序前 24 条边各留一种 NNI、
加相同 16 个 SPR 的对照。少于所需候选时会报错，不自动改变配额；
小树可显式指定 `--compact-edges` 和 `--spr-slots`。

两组均复用现有 DNA 拟合、复核、冲突选择和整树似然回滚规则。
每个候选记录预评分排名、拟合/复核分数、局部边替换及首个淘汰原因，
无需为每个候选重复序列化整棵树。输入不含参考树或分类标签；参考一致性
只能在候选、分数和结果冻结后独立评价。此处计时始于缓存比对，
**不能作为 FASTA 到树的端到端时间**。

`marker_local_refit.infer_local_refit` 可对冻结候选做有限轮的局部枝长重拟合，
保留相同候选拓扑、模型、分组、阈值和冲突图。它用于检查数值拟合是否影响排序，
有限轮优化不等于已收敛，也不保证提高参考一致性。正式入口及默认参数不变。

`fixed_topology_likelihood.py` 提供另一个仅用于离线诊断的 IQ-TREE 包装器：
对给定拓扑优化全树枝长，或在枝长和显式模型参数都固定后计算似然。
它不运行拓扑搜索，不下载工具，也不接入生产入口。可先在拟合标记上估计
共享 GTR+Γ4 参数，然后冻结参数比较候选；复核标记不能再参与拟合。
掩蔽观测时保留缺失叶及完整树，检查输出叶集、拓扑以及固定枝长均未改变。

可用本机已有 IQ-TREE 运行独立剪枝似然、GTR+Γ4 与缺失叶回归检查：

```bash
RABBITTREE_IQTREE=/path/to/iqtree3 python -m unittest test_fixed_topology_likelihood -v
```

此处耗时只代表离线评分，不是 FASTA 到树性能；具体数据、候选名单和
GTDB 诊断结果应保存在源码仓库之外。由参考结果挑选的候选仅能用于归因，
不能作为独立精度验证。

## 迁移兼容性

在原 RabbitTClust 工作区，`experimental/phylo` 是指向本目录的兼容链接，
旧命令仍可使用，源码只维护一份。原有本机缓存与旧二进制保留在
`experimental/phylo-local-artifacts/`，不是新目录的构建依赖。
RabbitTClust 的聚类源文件、现有实验记录和 GitHub 远端均不因本次拆分而改变。
