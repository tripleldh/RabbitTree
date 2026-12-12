# Bundled sources

RabbitTree builds these sources locally. No parent checkout is required.

- `rabbittclust/` contains the streaming BinDash index, threshold connected
  components and NUMA support adapted from RabbitTClust. Postings use the
  input ordinal of each assembly throughout construction.
- `rabbitsketch/` contains BinDash and supporting headers from RabbitSketch
  revision `79d799ddb0984a522c2953a5f250d8fb9c6290cb`, plus parallel-hashmap
  headers used by the index.
- `hmmer34/` contains the optimized seed scan, Forward/Backward, posterior
  decoding and optimal accuracy kernels. The domain adapter uses
  `domain.awk` to generate an include in the build directory from HMMER 3.4's
  `src/p7_domaindef.c`. The supplied HMMER sources stay unchanged. The
  executable links HMMER 3.4 and Easel 0.49 from `HMMER_SRC`.

RabbitTClust's license is in `../LICENSE.txt`. The RabbitSketch, HMMER
and Easel licenses are in `rabbitsketch/LICENSE.txt`, `hmmer34/LICENSE.txt`
and `hmmer34/easel/LICENSE.txt`. Retain the copyright notices in the
individual headers, including kseq and parallel-hashmap.
