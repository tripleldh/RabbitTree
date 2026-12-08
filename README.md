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

`--distance-model auto` 由 Sketch 分组决定距离：全部组装落在同一个阈值分组时使用
`flanks-core`，否则使用 `mash`。`summary.json` 的 `distance_model` 记录实际采用的模型，
`sketch_groups` 记录分组数。建立了索引的运行还会写出 `components.tsv`，列出每个组装的
分组编号以及是否进入骨架。

`--backbone-rule cover` 让每个 Sketch 分组至少有一个骨架样本：骨架大小取
`--backbone-size` 与分组数中的较大值，样本数低于默认预算时同样先选骨架再放置。
`--evidence-alignment markers.faa`（配合 `--evidence-type protein|dna`）读取与清单同序的
比对，用其中的 p-distance 代替 Sketch 距离来计算骨架 DNJ 矩阵和放置距离。分组和骨架
成员仍只由 Sketch 决定；距离按需从比对计算，不保存 n×n 矩阵。

## 分层 Sketch 树：分组、代表与组内子树

`--group-resolution flanks-core|mash` 切换到分层流程：每个 BinDash 阈值分组恰好选一个
代表组成骨架，其余成员不进入骨架。多成员分组的子树由组内距离（`flanks-core` 为分组
共同的双侧序列位置，`mash` 为 BinDash 距离）单独建立：两个成员直接成对，三个以上用
DNJ；再用最小二乘放置把最近的组外代表（按 BinDash 距离）放到未定根的组内树上，以此
定根。子树挂在该组代表的叶上，代表叶原来的枝成为承载整组的枝。组内关系因此不依赖
代表树的精修，代表树的似然工作量只随分组数而不随组装数增长。

- `--stage groups`：只做 Sketch、分组和组内子树。`components.tsv` 在分组完成后立即
  原子写出（`index/taxon/component/backbone`），`group_trees.tsv`（`representative/size/newick`）
  在组内子树完成后写出。只有一个分组时 `tree.nwk` 就是完整树。
- `--stage backbone --components-file components.tsv --evidence-alignment markers.faa`：
  读取既有分组，用比对 p-distance 建代表树 `backbone.nwk`。比对可以覆盖全部组装
  （清单顺序），也可以只含代表（升序的清单顺序）；成员从不需要标记。
- `--group-alignments 1`（配合 `flanks-core`）：为每个至少四个成员的分组写出组内有差异的
  共同列（`groups/groups/g<id>.fna`）、组外距离（`g<id>.outside`）和 `group_refine.tsv`，
  供实验性的组内似然精修使用。
- 默认 `--stage all`：Sketch 距离下的完整分层树 `tree.nwk`。
- `group_graft.py --tree refined.nwk --group-trees group_trees.tsv --output tree.nwk`
  把子树挂回（精修后的）代表树。

## Sketch 架构下的高精度路线

```bash
make -j rabbittree rabbittree-ml-refine
python sketch_marker_tree.py --manifest /path/to/taxa.tsv --output /path/to/new-result \
  --dnj /path/to/ccphylo --hmmer /path/to/hmmer/bin --threads 128
```

Sketch 先决定分组、代表和路线：

1. `rabbittree --stage groups --group-resolution flanks-core` 构建 Sketch 与分组，并行建
   组内子树。
2. 只有一个分组（例如同一物种的菌株）：组内子树就是完整树，不提取标记。两个分组：
   两个代表成对，同样不提取标记，整棵树使用 Sketch 距离。
3. 三个及以上分组：分组一出来就只对代表提取 31 个细菌标记（与组内子树的构建重叠），
   密码子比对翻译成氨基酸（`marker_protein.py`），`rabbittree --stage backbone` 用氨基酸
   p-distance 建代表树的 DNJ。
4. `rabbittree-ml-refine --type protein` 只在代表树上做 LG+Γ4 并行 NNI，随后做半径 4 的
   SPR（`--spr-radius 0` 关闭）；NNI 收敛时的树另存为 `refined_nni.nwk`。
5. `group_graft.py` 把组内子树挂回，得到 `tree.nwk`；同一次运行的 NNI 阶段树写为
   `tree_nni_stage.nwk`，便于配对比较。

`metrics.json` 记录路线、FASTA 到树的耗时和各阶段的起止时间。分组阶段与标记提取
重叠，各阶段耗时不能相加。`--route sketch` 完全不用标记（对照），`--no-refine` 停在
代表树之后。推断不读取参考树或分类信息，也不调用 IQ-TREE。

### 代表标记的提取

`sketch_marker_tree.py` 以 `--markers-only --profile-context --uniform-posterior
--codon-positions 12` 调用 `marker_pipeline.py`，只处理各分组的代表：

- **位置索引与候选窗口**（`marker_seed.cpp`）。参考 DNA 的种子默认读取六个密码子的前两位
  （`--seed 11011011011011011`），同一条对角线带内至少三个种子成链，并要求这条链在
  整份组装上按随机匹配出现的期望次数低于 `--seed-chance`。窗口两侧保留一个 profile
  `MAXL` 的真实上下文。相同 DNA 的窗口只检索一次。仍缺显著命中的标记再用较短的种子
  （`--sensitive-seed`）找一遍。
- **profile 检索**。窗口按估计的工作量（profile 列数 × 碱基数，加上每个真实位点的比对
  代价）分批交给 `nhmmer`，大的先跑。同时运行的进程受 `--dp-memory-gib`（入口默认 24）
  约束：长 profile 的动态规划矩阵受内存带宽限制，放更多进程并行反而更慢。
- **整份组装的回退检索**。窗口里没有命中、或命中贴着窗口边界的（组装，标记）对，在
  原始 contig 上重新检索；预计耗时长的组装按整条 contig 切成几份并行。
- **比对**。默认（`--marker-alignment search`）直接使用 `nhmmer` 为每个命中给出的
  profile 比对和后验概率，不再提取序列交给 `hmmalign` 重新比对；
  `--marker-alignment hmmalign` 保留原来的做法。两种比对约有 0.6% 的单元格不同
  （没有碱基被改写，只是个别位置是否达到后验 9/* 的取舍不同），命中与取舍规则完全
  一样。参考评分的变化在搜索噪声之内，见下表。
- 比对写完即写出 `pipeline/markers.ready`，入口随即开始翻译和建树；`calls.json`、
  `hits.json` 等审计文件在后台继续写。

| 面板 | `hmmalign` 四元组不一致 / nRF | `search` 四元组不一致 / nRF | FASTA 到树（秒，`hmmalign` → `search`） |
| --- | --- | --- | --- |
| development1000（开发） | 1.965% / 0.1667 | 1.965% / 0.1667 | 30.9 → 27.7 |
| new_assemblies1000（开发） | 7.491% / 0.2429 | 8.188% / 0.2714 | 24.6 → 20.7 |
| original10000（验证） | 5.919% / 0.2764 | 5.778% / 0.2736 | 175.3 → 151.4 |
| holdout10000（留出，定稿后各跑一次） | 3.626% / 0.2821 | 3.630% / 0.2811 | 172.8 → 145.6 |

new_assemblies1000 的参考树只有 143 个叶，差别是四条分支；在该面板上，新比对得到的树
在**两种**比对下的似然都更高（旧比对下高 114 个对数单位），差别来自搜索落点而不是比对
质量。耗时是同一台 128 核机器在有其他负载时的单次结果，包含进程树 PSS 采样；峰值
PSS 约 23 GiB（`nhmmer` 约 17 GiB，与分组阶段重叠）。

### 实现上与性能有关的几点

- **线程自带工作内存。** 多线程进程里，glibc 的线程 arena 每次只把堆扩大几页
  （`mprotect`），大块内存则反复 `mmap`/`munmap`；这些调用都要独占进程的地址空间锁，
  会挡住其他线程的缺页，CPU 被抢占时尤其明显。种子扫描因此让每个线程在开工前取好
  读取缓冲区和锚点数组，稳定阶段不再调用分配器，保留的窗口写进成块的存储，结束后由
  一个线程统一释放（original10000 的 2,882 个代表：单独扫描 3.6 → 2.0 秒，与 128 线程的
  分组阶段重叠时 11.9 → 2.9 秒，结果逐字节相同）。`fasta_reader.h` 把同样的每线程读取器用于
  Sketch、双侧序列采样和序列提取。
- **分配器设置**（`allocator.h`，`rabbittree` 与 `rabbittree-ml-refine` 启动时调用）：
  堆一次成形、32 MiB 以下的块取自堆、成片归还。10,000 个组装的分组阶段系统时间
  150–210 → 约 80 秒，缺页 310–380 万 → 约 200 万，分组结果在 5.9 秒（原 7.0–7.8 秒）
  写出，常驻内存峰值 5.50 → 5.55 GiB，输出相同。
- **距离矩阵的文本**（`phylip_rows.h`）按行并行格式化后顺序写出，2,882 个代表的矩阵
  1.75 → 0.2 秒，文件逐字节相同。
- 试过但没有采用的做法：小任务与长 profile 抢占并行（CPU +34%，耗时 +9%）、给分组
  进程降优先级、精修结束时跳过析构、对消息存储请求大页或按 NUMA 节点交错放置
  （均无稳定收益）。精修阶段受缓存与内存带宽限制：64 个线程挤在一个插槽上时耗时翻倍。

组内关系只来自该组的共同双侧序列位置，用组内 DNJ 建树。分组很大时共同位置会随组内
多样性减少，而且 DNJ 对近乎相同的菌株不稳定：AF29 单独输入时与参考完全一致；与另外
95 株同属分组的 E. coli 混在一起时，诱导子树有约 3% 的四元组不一致。

`--group-refine`（实验选项，默认关闭）在每个至少四个成员的分组上，用该组共同位置里
有差异的列做 GTR+Γ4 似然精修（`rabbittree --group-alignments 1` 写出这些列，
`rabbittree-ml-refine --type dna --constant-sites N --outside FILE` 精修并按最近的组外
谱系定根；分组很大时均匀抽取列以限制内存）。它与标记提取重叠运行，不增加 FASTA 到树
的耗时，合计似然（含枝长重估）大幅上升（第一批面板约 +6.1 万），失败的分组保留 DNJ 子树并记入
`metrics.json`。但在唯一有参考的近缘数据 AF29 上结果并不一致：单独输入 0% → 0.69%，
混入 95 株同属基因组时 2.96% → 7.06%；去掉常量位点校正时混合输入为 0.69%，说明组内
拓扑对速率模型很敏感。证据不足以设为默认，两个 1,000 组装面板的参考评分不变。

## 原生似然精修 `rabbittree-ml-refine`

```bash
make -j rabbittree-ml-refine
make check-ml
./rabbittree-ml-refine --alignment protein_markers.faa --type protein \
  --tree backbone/tree.nwk --output refined.nwk --report refine.json --threads 64
```

`ml_model.h`、`ml_engine.h`、`ml_search.h` 是不依赖外部似然库的 C++17/OpenMP 实现，
DNA（GTR+Γ4，经验碱基频率）和蛋白（LG+Γ4）共用同一套代码：

- 可逆模型做特征分解；四个 Gamma 类别分别保存二的整数次幂缩放指数。
- 整树似然按位点分块并行，保存每个内部节点两个方向的消息；枝长用谱系数做带保护的
  牛顿迭代，整树 Jacobi 更新只在完整似然上升时接受。
- NNI 每轮先用中央枝筛选全部内枝，再对候选的原连接和替代连接重新拟合五条局部枝，
  并行挑选互不冲突的换枝，整树复核后接受，未改善则减半或回滚。后续轮只重筛被改动
  区域附近的内枝；同一邻域已经判负且筛选分数未变的候选不再重复拟合。
- 可选 SPR：在给定半径内按中点插入做惰性评分，对排名靠前的候选精确拟合三条枝，
  同样成批复核；第一轮扫描全部子树，之后只重扫上一轮改动可达的子树。
- 起始树中的多分叉用最短枝长展开成二叉，数量记在报告的 `resolved_polytomy_edges`。
- `--checkpoint-tree FILE` 保存 NNI 收敛（SPR 之前）的树；`--converge X` 在一轮 NNI+枝长平滑的
  相对似然增益低于 X 时停止外层循环（默认 0，跑到没有 NNI 被接受）；`--model-sites N`
  限定模型参数拟合所用的位点数（0 为自动：DNA 4,096，蛋白 2,048）。
- 线程数不影响结果。每条内枝的两个方向各保存一条消息（每个位点 4 个类别 × 20 个状态的
  单精度向量和缩放指数）：504 个叶、约 6,850 个位点模式时 2.1 GiB，2,882 个叶时 12.6 GiB。

`make check-ml` 用独立的祖先状态穷举、与 `dna_site_model.h` 的数值对照、局部与整树
似然的一致性、线程确定性以及模拟数据上的拓扑恢复来检查实现。报告中的时间从缓存的
比对开始，不是 FASTA 到树耗时。似然提高不保证与参考分类更一致。

## 代码范围

| 入口或模块 | 内容 |
| --- | --- |
| `rabbittree.cpp`、`sketch_store.h`、`placement.h` | C++ 主流程、BinDash 距离内核、均衡骨架选样与距离放置 |
| `alignment_evidence.h` | 从比对按需计算 p-distance，供 Sketch 骨架的 DNJ 与放置使用 |
| `group_trees.h`、`group_alignment.h`、`group_graft.py` | 分层 Sketch 树：组内子树的最小二乘定根、挂接、组内有差异列的提取，以及精修后的文本挂接 |
| `sketch_marker_tree.py`、`marker_protein.py` | Sketch 架构下的高精度路线入口；密码子比对翻译为氨基酸 |
| `ml_model.h`、`ml_engine.h`、`ml_search.h`、`ml_refine.cpp` | 原生 DNA/蛋白似然引擎、并行 NNI 与 SPR、`rabbittree-ml-refine` 入口 |
| `flank_sketch.h`、`core_flanks.h` | 双侧序列采样、唯一锚点检索和分量共同位置恢复 |
| `fasta_reader.h`、`allocator.h`、`phylip_rows.h` | 每线程复用的 FASTA 读取器、多线程程序的分配器设置、并行格式化的 PHYLIP 距离矩阵 |
| `marker_seed.cpp` | 标记位置索引与种子扫描、窗口存储与去重、序列提取与按 contig 切分、`nhmmer` 命中比对的读取、位运算距离计数 |
| `run.py` | 共用 C++ Sketch 内核的 Python 实验入口，可调用 APPLES-2 重放历史骨架实验 |
| `marker_pipeline.py` | 标记前端：DNA 位置索引、按内存预算调度的核苷酸 profile 检索、整份组装回退、部分命中回填、密码子相位筛选；独立运行时还做位运算 p-distance 和全量 DNJ |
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
