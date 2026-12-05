# RabbitTree

RabbitTree 从组装 FASTA 构建完整系统发育树，提供基于 31 个核苷酸标记的 B 流程、
B 加 IQ-TREE 快速精修，以及 BinDash 骨架与放置流程。本目录可独立编译。

## 代码范围

| 入口或模块 | 内容 |
| --- | --- |
| `marker_pipeline.py` | DNA 位置索引、核苷酸 profile 检索、部分命中回填、密码子相位筛选、位运算 p-distance、全量 DNJ |
| `run.py` | BinDash、倒排索引、阈值连通分量、骨架选样、DNJ 与 APPLES-2 放置；也保留全量 DNJ |
| `pooled_fasta.py` | 31 个核苷酸标记的完整 B 流程，包含 DNJ 和局部拓扑精修 |
| `marker_budget.py` | 固定预算 single/paired NNI 与较宽 wide 候选对照 |
| `marker_refine*`、`marker_crosscheck*`、`marker_spr*`、`marker_pooled*`、`marker_scope*` | 位点评分、跨标记复核、SPR、冲突选择和局部复评分 |
| `nni_reachability.py`、`tree_regions.py` | 完整树上的单步 NNI 可达性、共有分支及差异区域诊断 |
| `marker_quartets.py`、`split_pool.py` | 用各 DNA 标记的四元组为候选分支评分，再用动态规划从 B 树和快速树中选择相容分支 |
| `marker_phase.py`、`marker_columns.py`、`marker_scale.py`、`marker_panel.py`、`marker_stability.py`、`locus_extension*` | 相位与列质量、标记尺度、扩展标记、配对稳定性和额外 DNA 区段实验 |
| `test_*.py` | 对应模块的正确性与不变量测试 |
| `vendor/` | 编译所需的共享 C++ 源码快照和许可证 |

纯 DNA 入口自带固定细菌标记库。运行 B 需要本机 HMMER 和 CCPhylo，快速似然精修另用
IQ-TREE。BinDash 骨架放置使用 APPLES-2。

## 构建与检查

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

## 从 FASTA 构建纯 DNA 树

`taxa.tsv` 至少有 `taxon` 和 `path` 两列，以制表符分隔；每行是一份 FASTA，
一个 assembly 的全部 contig 对应一个叶。DNA 入口的 `path` 请使用绝对路径，
标签使用唯一的字母、数字、下划线、点或连字符。

```bash
python pooled_fasta.py \
  --manifest /path/to/taxa.tsv \
  --hmmer /path/to/hmmer/bin --dnj /path/to/ccphylo \
  --output /path/to/new-result --threads 128
```

纯 DNA 建树推荐使用 B 流程。程序提取 31 个编码 DNA 标记，在相位可靠的第 1、2 位上计算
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

## BinDash 骨架与放置入口

```bash
python run.py --samples /path/to/taxa.tsv --output /path/to/new-sketch-result \
  --dnj /path/to/ccphylo --apples-source /path/to/apples \
  --threads 128 --backbone-size 200
```

默认仍为 C：`balanced` 连通分量均衡选样、k=19、16384 桶、分组阈值 0.05。
骨架数默认 2000，输入不足 2000 时须显式指定较小值。`--selection farthest`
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

## 迁移兼容性

在原 RabbitTClust 工作区，`experimental/phylo` 是指向本目录的兼容链接，
旧命令仍可使用，源码只维护一份。原有本机缓存与旧二进制保留在
`experimental/phylo-local-artifacts/`，不是新目录的构建依赖。
RabbitTClust 的聚类源文件、现有实验记录和 GitHub 远端均不因本次拆分而改变。
