# Bundled source dependencies

These are regular source files, not links to a parent checkout. The ordinary build uses a C++17/OpenMP compiler and zlib. The optional
embedded nucleotide search also links HMMER 3.4 and Easel 0.49 from HMMER_SRC.

- `rabbittclust/`: the BinDash inverted index, threshold components, optional
  MST grouping, NUMA allocation, and their header dependencies from RabbitTClust.
  This is a snapshot of the working source used for the extraction, including
  the component-query interface; it is not claimed to match an older release.
  The original shared clustering sources are deliberately left untouched.
- `rabbitsketch/`: BinDash and its transitive header dependencies from
  RabbitSketch revision `79d799ddb0984a522c2953a5f250d8fb9c6290cb`.
  Some other Sketch type declarations are needed by the shared `SketchInfo.h`;
  only `BinDash.cpp` is compiled, not the other Sketch implementations.

- `hmmer34/` contains the C++ Forward/Backward kernels and a fused posterior
  decoding and optimal-accuracy fill for HMMER 3.4. The small `domain.c`
  adapter compiles the pinned domain rescorer against the fused kernels. The worker also uses HMMER's
  nucleotide search conventions and the linked C libraries. The accompanying
  license files cover HMMER and Easel respectively.

The snapshot retains the upstream source and license notices unchanged.
RabbitTClust's license is included at `../LICENSE.txt`; RabbitSketch's is in
`rabbitsketch/LICENSE.txt`. Individual headers retain their own notices,
including kseq, parallel-hashmap, and robin_hood. Keep these notices when copying
this directory. Updates to the parent checkout are not automatically applied
to this snapshot; update and test these dependencies explicitly.
