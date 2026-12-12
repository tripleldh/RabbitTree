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

准备一个以制表符分隔的清单，包含 `taxon` 和 `path` 两列，至少四个组装。标签必须唯一，可以使用字母、数字、点、连字符和下划线。相对路径以清单所在目录为准。支持多个 contig 和 gzip 压缩的 FASTA。

```bash
./rabbittree --manifest taxa.tsv --output result --dnj /path/to/ccphylo
```

输出目录必须尚不存在。完整树写入 `result/tree.nwk`，运行摘要写入 `result/metrics.json`。其中 `fasta_to_tree_seconds` 记录从读取清单到写出完整树的墙钟时间。组内建树与标记分析可以并行，各阶段耗时有重叠。

| 参数 | 默认值 | 用途 |
| --- | --- | --- |
| `--threads` | 128 | Sketch、标记提取和距离计算使用的线程数 |
| `--refine-threads` | `min(threads, 64)` | 代表树似然精修使用的线程数 |
| `--dp-memory-gib` | 24 | 并发搜索批次的预估工作集预算，单位为 GiB。整次运行还需为索引、比对和似然计算分配内存 |
| `--library` | 可执行文件旁的 `markers/bac31` | 标记库根目录 |

## 默认流程

1. 读取每个组装，在生成 BinDash Sketch 时直接写入倒排索引。使用 k=19、16,384 个 16 位桶，以距离 0.05 为阈值求连通分量，每组选一个代表。
2. 用组内共享侧翼定位可比较的序列，构建组内子树。双成员组直接按组内距离取中点。较大的组在有组外代表时用最近的组外代表辅助定根。
3. 只有一组时，组内子树即为完整树。只有两组时，用 Sketch 距离连接两组。三个及以上组时，只对代表提取 31 个 DNA 标记，用命中的逐列比对确定标记坐标，按参考 CDS 相位翻译。用蛋白 p-distance 和 DNJ 构建代表树。
4. 至少四个代表时，使用 LG+Γ4 进行 NNI 和短程 SPR 精修。SPR 半径为 4，最多 8 轮。最后将组内子树接回各自的代表位置。

标记搜索使用内置 `nhmmer-cpp`。进程列表里的 `rabbittree --nhmmer-batch` 是同一可执行文件启动的工作进程，批次结束后归还动态规划内存。编译时启用 AVX2 且数值范围允许时使用向量化种子扫描，其余情况使用链接库的种子过滤器。

分组和组内树保存在 `groups/components.tsv` 和 `groups/group_trees.tsv`。使用标记时保留代表名单、`pipeline/markers.fna`、`protein_markers.faa`、`backbone/` 中的距离矩阵和初始树。执行精修时另有 `refined.nwk`。成功处理后删除搜索窗口、批次报告和临时日志。搜索失败时可按报错路径查看日志。

## 回归检查

```bash
make check
```

检查覆盖阈值分组、组内子树、标记命中和逐列比对、相位及翻译、嫁接、似然和 SIMD 数值一致性。测试代码在 `tests/` 下，测试二进制只写入 `_build/`。命中对照默认使用 `HMMER_SRC/src/nhmmer`，也可用 `make check HMMER=/path/to/reference/bin` 指定另一份 HMMER 3.4 对照程序。
