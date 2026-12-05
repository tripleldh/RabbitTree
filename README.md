# RabbitTree

从 FASTA 到完整系统发育树的独立源码目录。可以将整个 `RabbitTree/` 目录
复制到别处编译，不需要旁边再放一份 RabbitTClust 或 RabbitSketch 源码。
本次拆分只改变代码位置和构建路径，不改变算法、阈值、候选预算或默认开关。

## 代码范围

| 入口或模块 | 内容 |
| --- | --- |
| `marker_pipeline.py` | DNA 位置索引、核苷酸 profile 检索、部分命中回填、密码子相位筛选、位运算 p-distance、全量 DNJ |
| `run.py` | BinDash、倒排索引、阈值连通分量、骨架选样、DNJ 与 APPLES-2 放置；也保留全量 DNJ |
| `pooled_fasta.py` | 可选的完整 DNA 流程加 protected wide-B NNI/SPR 精修 |
| `marker_budget.py` | 固定预算 single/paired NNI 与较宽 wide 候选对照 |
| `marker_refine*`、`marker_crosscheck*`、`marker_spr*`、`marker_pooled*`、`marker_scope*` | 位点评分、跨标记复核、SPR、冲突选择和局部复评分 |
| `nni_reachability.py`、`tree_regions.py` | 完整树上的单步 NNI 可达性、共有分支及差异区域诊断 |
| `marker_phase.py`、`marker_columns.py`、`marker_scale.py`、`marker_panel.py`、`marker_stability.py`、`locus_extension*` | 相位与列质量、标记尺度、扩展标记、配对稳定性和额外 DNA 区段实验 |
| `test_*.py` | 对应模块的正确性与不变量测试 |
| `vendor/` | 编译所需的共享 C++ 源码快照和许可证 |

历史实验的输入、profile 资源、日志、结果、数据集专用调度脚本和冻结快照不搬入。
它们不是运行时隐式依赖。HMMER、CCPhylo、APPLES-2 和 DNA 标记库通过显式参数提供；
本目录不自动下载工具或数据，不调用参考树来决定生产算法。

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

## 当前 DNA 第 1、2 位基线

`taxa.tsv` 至少有 `taxon` 和 `path` 两列，以制表符分隔；每行是一份 FASTA，
一个 assembly 的全部 contig 对应一个叶。DNA 入口的 `path` 请使用绝对路径，
标签使用唯一的字母、数字、下划线、点或连字符。

```bash
python marker_pipeline.py \
  --manifest /path/to/taxa.tsv --library /path/to/dna-marker-library \
  --hmmer /path/to/hmmer/bin --dnj /path/to/ccphylo \
  --output /path/to/new-result --threads 128 \
  --profile-context --uniform-posterior --dp-memory-gib 64 \
  --search-batch 64 --codon-positions 12
```

这是明确指定的研究基线配置，不是本次迁移偷偷改写的 CLI 默认值。
`marker_pipeline.py` 原有 `--codon-positions all` 默认值保留，NNI/SPR、
额外区段和其他实验仍需主动启用。输出目录必须不存在；完整树为 `tree.nwk`。

标记库是外部的固定资源，至少包括：`profiles.json`、`references.json`、
`reference_dna/<gene>.fna`、`alignments/<gene>.afa`、`profiles/<gene>.hmm`。
相位检查还会核对参考 CDS 注释、HMM 坐标映射和资源校验值，不能用测试集的缓存比对替代。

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
`pooled_fasta.py` 从 FASTA 新算前端，再生成、评分候选，接受相同的配置文件；
它没有成为 DNA 或 BinDash 入口的隐式默认流程。

## 迁移兼容性

在原 RabbitTClust 工作区，`experimental/phylo` 是指向本目录的兼容链接，
旧命令仍可使用，源码只维护一份。原有本机缓存与旧二进制保留在
`experimental/phylo-local-artifacts/`，不是新目录的构建依赖。
RabbitTClust 的聚类源文件、现有实验记录和 GitHub 远端均不因本次拆分而改变。
