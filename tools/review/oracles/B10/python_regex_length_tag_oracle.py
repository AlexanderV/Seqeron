#!/usr/bin/python3.12
"""Differential oracle for the Python-to-.NET regular-expression translation of `--length-tag` (F4053, round 16): CPython 3.12 `re` itself, called exactly as
cutadapt's LengthTagModifier calls it (the same code in 4.4 and 5.2): re.compile(r"\\b" + tag + r"[0-9]*\\b").sub(tag + str(len), name), applied only when the tag
occurs literally in the name; an exception or a non-ASCII result (dnaio refuses it) is recorded as null.

Tags are random token sequences over the whole pattern syntax; each name holds the tag literally plus random text. A tag that needs more than 2 s is dropped.

Usage: python3.12 -I python_regex_length_tag_oracle.py OUT.jsonl.gz SEED TAGS"""
import gzip, json, random, re, signal, sys, warnings

warnings.filterwarnings('ignore')

TOKENS = ['a', 'b', 'x', '0', '1', ' ', '=', ':', '-', '_', '.', '*', '+', '?', '|', '(', ')', '[', ']', '{', '}', '^', '$', ',', '#', '\\', '<', '>', '!', '&', '~',
          '(?:', '(?=', '(?!', '(?<=', '(?<!', '(?>', '(?P<n>', '(?P<m>', '(?P=n)', '(?(1)', '(?(n)', '(?i:', '(?x:', '(?a:', '(?s:', '(?m:', '(?-i:', '(?#c)', '(?i)', '(?<n>',
          '\\1', '\\2', '\\b', '\\B', '\\d', '\\D', '\\s', '\\S', '\\w', '\\W', '\\A', '\\Z', '\\z', '\\x41', '\\x4', '\\u0061', '\\U00000062', '\\101', '\\012', '\\0', '\\8', '\\11',
          '\\t', '\\n', '\\a', '\\k', '\\p', '\\.', '\\-', '\\g<0>', '\\g<1>', '\\g<n>', '{2}', '{,2}', '{1,}', '{0,1}', '{,}', '{2,1}', '{}', '*?', '+?', '*+', '++', '?+',
          '[^', '[a-c]', '[c-a]', '[\\s]', '[\\S]', '[^\\S ]', '[\\d-z]', '[a-]', '[]a]', '[[a]', 'a-z', '-[b]', '[\\b]', '[\\1]', 'len', 'len=', 'ab', 'aa']


def alarm(*_):
    raise TimeoutError


def one(tag, name, n):
    if tag not in name:
        return name
    try:
        new = re.compile(r"\b" + tag + r"[0-9]*\b").sub(tag + str(n), name)
    except TimeoutError:
        raise
    except Exception:
        return None
    return new if new.isascii() else None


def main():
    rng = random.Random(int(sys.argv[2]))
    signal.signal(signal.SIGALRM, alarm)
    with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as out:
        for _ in range(int(sys.argv[3])):
            tag = ''.join(rng.choice(TOKENS) for _ in range(rng.choice([1, 2, 2, 3, 3, 4, 5, 6, 8])))
            try:
                re.compile(r"\b" + tag + r"[0-9]*\b")
                keep = 6
            except Exception:
                keep = 1
            if '\\N' in tag:
                continue
            rows = []
            signal.setitimer(signal.ITIMER_REAL, 2)
            try:
                for _ in range(keep):
                    bits = [rng.choice(['a', 'b', 'x', 'aa', 'ab', 'len=', 'len', '0', '12', ' ', ':', '=', '-', '_', '.', 'A', 'B', '\x1c', '(', ')', '[', ']']) for _ in range(rng.randrange(0, 9))]
                    for _ in range(rng.choice([1, 1, 2])):
                        bits.insert(rng.randrange(len(bits) + 1), tag)
                    name = 'r' + rng.choice([' ', '']) + ''.join(bits)
                    n = rng.choice([1, 7, 10, 12, 55, 100])
                    rows.append(dict(tag=tag, name=name, length=n, newName=one(tag, name, n)))
            except TimeoutError:
                continue
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
            for row in rows:
                out.write((json.dumps(row, separators=(',', ':')) + '\n').encode())


if __name__ == '__main__':
    main()
