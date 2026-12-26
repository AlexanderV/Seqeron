#!/usr/bin/env python3
"""Real-binary oracle of `cutadapt --length-tag` with regular-expression groups and replacement-template references (B10, WP r33b).

usage: python3 -I cutadapt_length_tag_real_oracle.py OUT.jsonl [SEED=2]   (needs apt cutadapt 4.4 and /usr/bin/python3.12)
Each row: tag, name, length, newName (null = cutadapt failed). LengthTagModifier is the same code in 4.4 and 5.2.
"""
import json, random, subprocess, sys, tempfile

# A tag must occur literally in the name, and also acts as pattern and replacement template.
TAGS = ['length=', 'len=', '(length)=', r'x\.', r'a.b=', r'(a)\1', r'(?P<k>len)=', r'(a)(b)\g<2>\g<1>:', r'(?P<n>q)\g<n>=', r'z\g<0>', r'(a)|\1', r'\t=',
        r'a\.\-', r'(a)b\1c', r'(a)()()()()()()()()()()\1\2', r'([)\]])x', r'(a)\101', r'(a)\012', r'a\0', r'(?:len)+', r'[l]en=', r'(a)\1\g<1>',
        r'(?P<p>a)(b)\2', r'(a)(?P<p>b)\1', r'n{1}=', r'(a)\g<name>', r'\d=', r'(a)\2', r'u(v)?w', r'(e)n\1']


def main():
    out = open(sys.argv[1], 'w')
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    pieces = ['length=', 'len=', '(length)=', 'x.', 'a.b=', 'aXb=', 'aa', 'ab', 'ba:', 'qq=', 'zz', 'z', 'a.-', 'abac', 'aaaa', 'lenlen', ')x', ']x', 'aA',
              'a\t', '5=', '\t=', 'uw', 'uvw', 'ene', '12', ' ', '7', '_', 'abb', 'n=']
    for tag in TAGS:
        for case in range(60):
            # the literal tag first or somewhere, plus text the pattern can match
            parts = [rng.choice(pieces) + rng.choice(['', '', ' ', '3 ', ':']) for _ in range(rng.randrange(1, 7))]
            if rng.random() < 0.9:
                parts.insert(rng.randrange(len(parts) + 1), tag + rng.choice(['', ' ', '9 ']))
            name = 'r ' + ''.join(parts)
            name = name.strip().replace('\t', ' ') or 'r'
            n = rng.choice([1, 7, 10, 12, 55, 100, 123, 377, 400])
            with tempfile.TemporaryDirectory() as w:
                open(f'{w}/in.fq', 'w').write(f'@{name}\n{"A" * n}\n+\n{"I" * n}\n')
                r = subprocess.run(['/usr/bin/python3.12', '/usr/bin/cutadapt', f'--length-tag={tag}', '-o', 'out.fq', 'in.fq'], cwd=w, capture_output=True, text=True)
                new = open(f'{w}/out.fq').read().split('\n+\n')[0].rsplit('\n', 1)[0][1:] if r.returncode == 0 else None
            out.write(json.dumps(dict(tag=tag, name=name, length=n, newName=new), separators=(',', ':')) + '\n')


main()
