# RabbitTree

RabbitTree 从细菌组装的 FASTA 建一棵系统发育树。分组和组内关系来自 BinDash Sketch，
组与组之间的关系来自 31 个细菌标记蛋白的似然树。程序不读取参考树或分类学，也不调用
外部似然程序。

## 编译

在 Linux 上用支持 C++17 和 OpenMP 的 g++，以及 zlib。

```bash
make -j
make check
```

`make check` 核对 Sketch 分组与组内子树、标记的密码子相位、翻译、嫁接，以及似然
搜索的数值。产物是 `rabbittree` 和单独的精细化程序 `rabbittree-ml-refine`。

## 从 FASTA 到树

清单是制表符分隔的表，至少有 `taxon` 和 `path` 两列，至少四条组装。路径相对于清单
所在目录。标签唯一，由字母、数字、点、连字符和下划线组成。支持多 contig 和 gzip。

```bash
./rabbittree --manifest taxa.tsv --output result \
  --dnj /path/to/ccphylo --hmmer /path/to/hmmer/bin --threads 128
```

输出目录必须尚不存在。完整树在 `result/tree.nwk`，这次运行的记录在 `result/metrics.json`。
`metrics.json` 里的秒数是从读入 FASTA 到写出树的墙钟时间。Sketch 分组和标记提取互相
重叠，各阶段的秒数不能相加。

Sketch 先决定分组、每组一个代表，以及走哪条路线：

- 只有一个 Sketch 组：组内子树就是整棵树，不提取标记。
- 两个 Sketch 组：整棵树只用 Sketch 距离。
- 三个及以上：只对代表提取 31 个标记，翻译成蛋白质，用 p 距离做 DNJ，再做 LG+Γ4 的
  NNI 和有限半径 SPR。组内子树挂回代表。标记和似然的工作量随分组数而不是组装数增长。

标记搜索默认是 `nhmmer`（`--marker-search nhmmer`）。`--marker-search native` 改用
扫描里自带的带状剖面比对，这时只要比对也来自这次搜索（`--marker-alignment search`，
默认如此），就不需要 HMMER。`--marker-alignment hmmalign` 会再用 hmmalign 重比对。

精细化默认使用 `min(线程数, 64)` 个线程，SPR 半径 4、8 轮。`--no-refine` 在代表的
DNJ 之后嫁接并停止。`--route sketch` 不做标记，代表之间只用 Sketch 距离。
`--group-refine` 是实验选项：对每个至少四个成员的组，在其有差异的共有侧翼列上做
DNA 似然精细化。

标记库默认是可执行文件旁边的 `markers/bac31`，可用 `--library` 换。
