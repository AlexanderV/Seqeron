#!/usr/bin/env python3
"""Network-free self-test of the package (no Docker, no BLAST): the recording stand-in of the generator, pointed at stub programs through SEQERON_BLAST_REAL, records the calls and passes output and status on."""
import json, os, stat, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', '..', '..', '..', 'scripts', 'alignment'))
import generate_mafft_wp117_oracle as G  # noqa: E402


def executable(path, text):
    open(path, 'w').write(text)
    os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC)


def main():
    with tempfile.TemporaryDirectory() as td:
        os.makedirs(td + '/real/bin')
        os.makedirs(td + '/real/lib')
        executable(td + '/real/bin/formatdb', '#!/bin/sh\necho "note of formatdb" >&2\n')
        executable(td + '/real/bin/blastall', '#!/bin/sh\necho "<BlastOutput>$*</BlastOutput>"\nexit 3\n')
        executable(td + '/fasta34', '#!/bin/sh\n')
        os.environ.update(SEQERON_BLAST_REAL=td + '/real', SEQERON_FASTA34=td + '/fasta34')
        path = G.blast_path(td + '/stand-in')
        assert path, 'the stand-in directory was not made'
        open(td + '/data', 'w').write('>+==========+0\nacgt\n')
        open(td + '/query', 'w').write('>+==========+0\nacgt\n')
        env = dict(os.environ, CF_LOG=td + '/log', PATH=path + ':' + os.environ['PATH'])
        first = subprocess.run(['formatdb', '-p', 'f', '-i', 'data', '-o', 'F'], cwd=td, env=env, capture_output=True, check=True)
        second = subprocess.run(['blastall', '-p', 'blastn', '-d', 'data', '-i', 'query', '-m', '7'], cwd=td, env=env, capture_output=True)
        assert first.stderr == b'note of formatdb\n' and second.returncode == 3 and second.stdout.startswith(b'<BlastOutput>')
        log = [json.loads(line) for line in open(td + '/log')]
        assert log[0] == ['fd', '>+==========+0\nacgt\n', True, 'note of formatdb\n'], log[0]
        assert log[1][:5] == ['bl', '>+==========+0\nacgt\n', '>+==========+0\nacgt\n', True, 3], log[1]
    print('self-test passed')


if __name__ == '__main__':
    main()
