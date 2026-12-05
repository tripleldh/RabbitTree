"""Build RabbitTree's Sketch adapter using only sources in this directory."""
import argparse
import json
from pathlib import Path
import subprocess
import sysconfig

import pybind11


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cxx', default='g++')
    parser.add_argument('--output-dir', type=Path, help='Isolated build directory for frozen experiments')
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    core = here / 'vendor/rabbittclust'
    sketch = here / 'vendor/rabbitsketch'
    build = args.output_dir.resolve() if args.output_dir else here / '_build'
    build.mkdir(exist_ok=True, parents=True)
    output = build / ('_native' + sysconfig.get_config_var('EXT_SUFFIX'))
    command = [args.cxx, '-std=c++17', '-O3', '-march=native', '-shared', '-fPIC', '-fopenmp',
               '-I' + sysconfig.get_path('include'), '-I' + pybind11.get_include(),
               '-I' + str(core), '-I' + str(sketch),
               str(here / 'native.cpp'), str(core / 'bindash_index.cpp'),
               str(core / 'bindash_components.cpp'),
               str(core / 'bindash_mst.cpp'), str(core / 'numa_locality.cpp'),
               str(sketch / 'BinDash.cpp'), '-lz', '-o', str(output)]
    print(' '.join(command), flush=True)
    subprocess.run(command, check=True)
    (build / 'build_command.json').write_text(json.dumps(command, indent=2) + '\n')


if __name__ == '__main__':
    main()
