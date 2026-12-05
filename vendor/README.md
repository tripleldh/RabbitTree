# Bundled source dependencies

These are regular source files, not links to a parent checkout. RabbitTree's
build scripts use only this directory and the RabbitTree source directory.
Python packages, a C++17/OpenMP compiler, and zlib remain external dependencies.

- `rabbittclust/`: the BinDash inverted index, threshold components, optional
  MST grouping, NUMA allocation, and their header dependencies from RabbitTClust.
  This is a snapshot of the working source used for the extraction, including
  the component-query interface; it is not claimed to match an older release.
  The original shared clustering sources are deliberately left untouched.
- `rabbitsketch/`: BinDash and its transitive header dependencies from
  RabbitSketch revision `79d799ddb0984a522c2953a5f250d8fb9c6290cb`.
  Some other Sketch type declarations are needed by the shared `SketchInfo.h`;
  only `BinDash.cpp` is compiled, not the other Sketch implementations.

The snapshot retains the upstream source and license notices unchanged.
RabbitTClust's license is included at `../LICENSE.txt`; RabbitSketch's is in
`rabbitsketch/LICENSE.txt`. Individual headers retain their own notices,
including kseq, parallel-hashmap, and robin_hood. Keep these notices when copying
this directory. Updates to the parent checkout are not automatically applied
to this snapshot; update and test these dependencies explicitly.
