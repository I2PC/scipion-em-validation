"""
Show the Slurm memory profiles used by sendToSlurm (fixes/017-memoria-global-slurm.md):
fixed table (resourceManager.MEMORY_PROFILES) vs. what has been learned from vrs.job_memory,
and the memory that would be requested for some typical box sizes.

Usage (from the scipion-em-validation folder):
    scipion3 python tools/memoryProfiles.py [--sizes 256,400,600,800]
"""
import os
import sys
import argparse

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import resourceManager as r  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--sizes', default='256,400,600,800', help='box sizes (cubic) to show requested memory for')
    args = parser.parse_args()
    sizes = [int(s) for s in args.sizes.split(',') if s.strip()]

    learned = r.computeLearnedProfiles()
    classes = sorted(set(r.MEMORY_PROFILES) | set(learned))
    print("Per-job cap: %d MB | margin x%.2f | minimum %d MB | default %s B/voxel | learning %s"
          % (r.MAX_JOB_MEMORY_MB, r.MEMORY_SAFETY_MARGIN, r.BASE_MEMORY_MB, r.DEFAULT_BYTES_PER_VOXEL,
             'ON' if r.LEARN_MEMORY_PROFILES else 'OFF'))
    header = "%-30s %8s %9s %5s %5s %-20s" % ('class', 'table', 'learned', 'n_ok', 'n_oom', 'source')
    header += ''.join(' %9s' % ('%d^3' % s) for s in sizes)
    print(header)
    print('-' * len(header))
    for cls in classes:
        table = r.MEMORY_PROFILES.get(cls, {'bpv': r.DEFAULT_BYTES_PER_VOXEL})
        lp = learned.get(cls)
        bpv = lp['bpv'] if lp else table['bpv']
        line = "%-30s %8s %9s %5s %5s %-20s" % (
            cls + (' /thr' if table.get('perThread') else ''),
            table['bpv'] if cls in r.MEMORY_PROFILES else '(%s)' % r.DEFAULT_BYTES_PER_VOXEL,
            lp['bpv'] if lp else '-', lp['n_ok'] if lp else 0, lp['n_oom'] if lp else 0,
            lp['source'] if lp else '-')
        for s in sizes:
            mb = max(r.BASE_MEMORY_MB, int(s ** 3 * bpv * r.MEMORY_SAFETY_MARGIN / 1048576))
            line += ' %8.1fG' % (min(mb, r.MAX_JOB_MEMORY_MB) / 1024.0)
        print(line)


if __name__ == '__main__':
    main()
