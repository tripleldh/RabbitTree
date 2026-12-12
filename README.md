# RabbitTree

RabbitTree 从细菌组装 FASTA 构建系统发育树。一个 C++17 程序完成 BinDash Sketch 分组、组内建树、代表标记提取、蛋白似然精修和子树嫁接。距离建树调用 CCPhylo 的 DNJ。建树不读取分类标签或参考树。

## 编译

当前优化内核支持 Linux x86-64。需要支持 C++17 和 OpenMP 的 GCC、zlib、GNU Make、awk，以及已编译的 HMMER 3.4 发布版源码目录（包含 Easel 0.49 和 SSE 实现）。

```bash
make -j HMMER_SRC=/path/to/hmmer-3.4
```

`HMMER_SRC` 指向执行过 `./configure && make` 的源码根目录，需要其中的
`src/libhmmer.a`、`easel/libeasel.a`、头文件和 `src/p7_domaindef.c`。
如果目录在 `./hmmer-3.4` 或 `../hmmer-3.4`，可直接运行 `make -j`。
本地文件 `.hmmer-src` 记录源码路径，执行 `make clean` 后仍可复用。更换位置时重新指定 `HMMER_SRC`。

默认只生成 `rabbittree`。标记搜索静态链接 HMMER 和 Easel，运行时无需另装或调用 `nhmmer`、`hmmalign` 或 Python。程序随附 `markers/bac31` 标记库，复制可执行文件时请一并保留该目录，或用 `--library DIR` 指定库的位置。

## 从 FASTA 到树

至少准备四个组装，每个 FASTA 文件对应一个叶节点。同一文件中的多个 contig 归入同一个组装。支持 gzip 压缩。将 CCPhylo 的可执行文件 `ccphylo` 放在 `rabbittree` 旁边或加入 `PATH`，也可在下面任一命令中指定 `--dnj /path/to/ccphylo`。

可以沿用 RabbitTClust 的单列路径清单，每行一个 FASTA 文件。程序按行序读取，忽略空行和以 `#` 开头的注释。相对路径以清单所在目录为准。`-l` 可省略，也可将 `-l -i genomes.list` 写成 `--list genomes.list`。

```bash
./rabbittree -l -i genomes.list -o result -t 128
```

也可以直接给出目录。程序按文件名排序，只读取该层的 `.fa`、`.fna`、`.fasta`、`.fas`、`.fsa` 及其 `.gz` 文件，扩展名不区分大小写。

```bash
./rabbittree -i ./genomes -o result
```

这两种方式都使用去掉 FASTA 和压缩扩展名的文件名作为叶名。字母、数字、点、连字符和下划线会保留，其他字符替换成下划线。重名时依次追加 `_2`、`_3` 等后缀。重复指向同一文件的路径会报错。输出的 `result/samples.tsv` 记录每个叶名与绝对路径，可作为下一次的 `--manifest` 输入。

需要指定叶名时，继续使用以制表符分隔的 `taxon` 和 `path` 两列清单。标签必须唯一，字符范围同上。相对路径以清单所在目录为准。

```bash
./rabbittree --manifest taxa.tsv --output result
```

输出目录必须尚不存在。完整树写入 `result/tree.nwk`，运行摘要写入 `result/metrics.json`。其中 `fasta_to_tree_seconds` 记录从读取清单或目录到写出完整树的墙钟时间。组内建树与标记分析可以并行，各阶段耗时有重叠。对需要回查完整组装的压缩输入，程序会在输出目录暂存解压后的 FASTA，完成搜索后自动清理。

| 参数 | 默认值 | 用途 |
| --- | --- | --- |
| `--threads` | 128 | Sketch、标记提取和距离计算使用的线程数 |
| `--refine-threads` | `min(threads, 64)` | 代表树似然精修使用的线程数 |
| `--dp-memory-gib` | 24 | 并发搜索批次的预估工作集预算，单位为 GiB。整次运行还需为索引、比对和似然计算分配内存 |
| `--library` | 可执行文件旁的 `markers/bac31` | 标记库根目录 |

## 默认流程

1. 读取每个组装，使用 k=19、16,384 个 16 位桶生成 BinDash Sketch。每个工作线程将最终桶值和压缩签名直接写到样本对应的行。随后按桶分块构建倒排表，将桶值原位替换为本桶的表项编号。分组和查找组外代表时可按编号直接读取样本列表。分组以距离 0.05 为阈值求连通分量，每组选一个代表。
2. 用组内共享侧翼定位可比较的序列，构建组内子树。双成员组直接按组内距离取中点。较大的组在有组外代表时用最近的组外代表辅助定根。
3. 只有一组时，组内子树即为完整树。只有两组时，用 Sketch 距离连接两组。三个及以上组时，只对代表提取 31 个 DNA 标记，用命中的逐列比对确定标记坐标，按参考 CDS 相位翻译。用蛋白 p-distance 和 DNJ 构建代表树。
4. 至少四个代表时，使用 LG+Γ4 进行 NNI 和短程 SPR 精修。SPR 半径为 4，最多 8 轮。最后将组内子树接回各自的代表位置。

标记搜索使用内置 `nhmmer-cpp`。进程列表里的 `rabbittree --nhmmer-batch` 是同一可执行文件启动的工作进程，批次结束后归还动态规划内存。启用 AVX2 的构建可对种子和 Viterbi 窗口进行向量化筛选。Viterbi 每次处理 16 个分数，并按 HMMER 原顺序输出并列命中。未启用 AVX2 时，两步都使用链接库的实现。

大型搜索受 `--dp-memory-gib` 限制时，程序将工作内存较小的窗口分成更短的批次，利用大批次之间剩余的内存。长序列搜索的随机回溯按行缓存最近一次匹配的转移概率阈值，每次仍按原顺序抽样，直接向聚类步骤传递区间端点。

在 Linux 多 NUMA 节点上，代表树精修按各节点可用的逻辑 CPU 数量分配线程。每个线程在计算循环内使用独立的 CPU 集合，退出循环时恢复原来的亲和性。程序沿用进程已有的 CPU 和内存范围。单节点、拓扑探测失败、线程数超过可用 CPU 数或启用 OpenMP 动态线程时，保留系统调度。显式设置 `OMP_PROC_BIND`、`OMP_PLACES` 或 `GOMP_CPU_AFFINITY` 时，程序也会跳过自动分配。

分组和组内树保存在 `groups/components.tsv` 和 `groups/group_trees.tsv`。使用标记时保留代表名单、`pipeline/markers.fna`、`protein_markers.faa`、`backbone/` 中的距离矩阵和初始树。执行精修时另有 `refined.nwk`。成功处理后删除搜索窗口、批次报告和临时日志。搜索失败时可按报错路径查看日志。

## 回归检查

```bash
make check
```

检查覆盖阈值分组、组内子树、Viterbi 合并前的窗口及顺序、随机回溯的区间坐标与随机数状态、标记命中和逐列比对、相位及翻译、嫁接、似然和 SIMD 数值一致性。测试代码在 `tests/` 下，测试二进制只写入 `_build/`。命中对照默认使用 `HMMER_SRC/src/nhmmer`，也可用 `make check HMMER=/path/to/reference/bin` 指定另一份 HMMER 3.4 对照程序。
