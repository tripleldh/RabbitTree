"""Build the extracted RabbitTree extensions without a RabbitTClust checkout."""
import argparse
from pathlib import Path
import subprocess
import sys


BUILDERS = {
    'sketch': 'build_native.py',
    'markers': 'build_marker_seed.py',
    'refinement': 'build_marker_refine.py',
    'loci': 'build_locus_extension.py',
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--targets', nargs='+', choices=tuple(BUILDERS),
                        default=list(BUILDERS), help='Default: build all four extensions')
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    for target in dict.fromkeys(args.targets):
        print('Building RabbitTree ' + target, flush=True)
        subprocess.run([sys.executable, str(here / BUILDERS[target])], check=True)


if __name__ == '__main__':
    main()
