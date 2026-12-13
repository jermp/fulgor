#!/usr/bin/env python3
"""Build a synthetic fixture and check actual CLI results against a k-mer oracle.

Usage: python3 tests/test_cache_cli.py /path/to/fulgor
Requires Python 3 and a built Fulgor binary; no downloaded data or Python packages.
"""
import argparse
from pathlib import Path
import re
import subprocess
import tempfile

from cache_fixture import make_fixture
from cache_oracle import decode, oracle


def run(binary, directory):
    fixture = make_fixture(directory)
    base = directory / 'tiny'

    def invoke(args, success=True):
        result = subprocess.run([str(binary), *map(str, args)], cwd=directory,
                                text=True, capture_output=True, timeout=120)
        if success:
            assert result.returncode == 0, (args, result.stdout[-2000:], result.stderr[-2000:])
        else:
            assert result.returncode == 1, (args, result.returncode, result.stderr)
        return result

    invoke(['load', '-i', base, '-m', 7, '-t', 1, '-d', directory])
    for flags in [['--diff'], ['--meta'], ['--meta', '--diff']]:
        invoke(['color', '-i', str(base) + '.fur', '-t', 1, '-d', directory, *flags])

    cases = 0
    for ext in ['fur', 'dfur', 'mfur', 'mdfur']:
        index = str(base) + '.' + ext
        names = invoke(['print-filenames', '-i', index]).stdout
        mapping = {int(line.split()[0]): int(line.split()[1].split('_')[1])
                   for line in names.splitlines() if line.split() and line.split()[0].isdigit()}
        assert len(mapping) == fixture['num_colors']
        for threshold in [None, .01, .5, .8, 1.]:
            expected = oracle(fixture, threshold)
            modes = [None]
            if ext == 'mdfur' and threshold is not None:
                modes += ['off', 'keys', 'on']
            for threads in [2, 8]:
                for fmt in ['ascii', 'binary', 'compressed']:
                    for mode in modes:
                        output = directory / 'result'
                        args = ['pseudoalign', '-i', index, '-q', directory / 'queries.fa',
                                '-o', output, '-t', threads, '--format', fmt]
                        if threshold is not None:
                            args += ['-r', threshold]
                        if mode is not None:
                            args += ['--experimental-result-cache', mode]
                        result = invoke(args)
                        actual = {q: sorted(mapping[x] for x in colors)
                                  for q, colors in decode(output, fmt).items()}
                        assert actual == expected, (ext, threshold, threads, fmt, mode)
                        stats = [dict((k, int(v)) for k, v in re.findall(r'(\w+)=(\d+)', line))
                                 for line in result.stderr.splitlines()
                                 if line.startswith('CACHE_STATS')]
                        if mode in ['on', 'keys']:
                            assert len(stats) == threads - 1
                            assert sum(s['prepared'] for s in stats) > 0
                            assert not any(s['allocation_failed'] or s['budget_disabled'] for s in stats)
                            if mode == 'on':
                                assert sum(s['hits'] for s in stats) > 0
                            else:
                                assert all(s['hits'] == s['stores'] == s['mapped_bytes'] == 0 for s in stats)
                        else:
                            assert not stats
                        cases += 1

    # Errors are diagnosed before index loading, output creation, or worker launch.
    for ext, mode, threshold, message in [
        ('mdfur', 'invalid', .8, 'must be off, keys or on'),
        ('mdfur', 'on', None, 'requires a meta-differential index and -r'),
        ('fur', 'on', .8, 'requires a meta-differential index and -r'),
        ('mfur', 'keys', .8, 'requires a meta-differential index and -r'),
        ('dfur', 'on', .8, 'requires a meta-differential index and -r'),
    ]:
        output = directory / 'must-not-exist'
        args = ['pseudoalign', '-i', 'missing.' + ext, '-q', 'missing.fa', '-o', output,
                '--experimental-result-cache', mode]
        if threshold is not None:
            args += ['-r', threshold]
        result = invoke(args, success=False)
        assert message in result.stderr and not output.exists(), result.stderr
    print(f'PASS {cases} oracle cases plus 5 CLI rejection cases')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='fulgor-cache-test-') as tmp:
        run(args.binary.resolve(), Path(tmp))
