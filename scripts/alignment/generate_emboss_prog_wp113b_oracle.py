#!/usr/bin/env python3
"""B09 WP113b (R15-13b, F610) oracle of preg and dreg of EMBOSS 6.6.0 with the expressions of the classes that the thread list of the DFA matcher of the library treats in a way of its own (the sets preg.r13b and dreg.r13b): repeated atomic and
possessive groups (the library can report a match more than once). The inputs, the output options and the refusal rules are those of generate_emboss_prog_wp112r5_oracle.py; only the expression differs, made by dfa_class of
generate_emboss_pcre_dfa_oracle.py from letters of the sequence that is searched (the programs turn the expression into upper case, so it holds no escape).
The generator writes only into its own work directories (a temporary directory); it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_emboss_prog_wp113b_oracle.py PROGRAM OUT.jsonl.gz [n] [seed]      (PROGRAM = preg | dreg; needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_pcre_dfa_oracle as D  # noqa: E402
import generate_emboss_prog_wp112r_oracle as R  # noqa: E402
import generate_emboss_prog_wp112r5_oracle as W  # noqa: E402

ROWS_PER_PROGRAM = 360


def dfa_pattern(rnd, seq, protein):
    letters = sorted(set(rnd.sample(seq, min(len(seq), 3))))
    return D.dfa_class(rnd, letters, ['.', '[' + ''.join(letters[:2]) + ']', '[^' + letters[0] + ']', '[^' + letters[-1] + ']'])


W.clean = dfa_pattern

if __name__ == '__main__':
    program = sys.argv.pop(1)
    assert program in W.FAMILIES['regexp'], program
    R.safe_output(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else ROWS_PER_PROGRAM
    L.enable_unbounded()
    L.main(program, lambda rnd, i, d: W.regexp_base(rnd, program), n, default_seed=20261321 if program == 'preg' else 20261322)
    print('rows skipped:', R.STATS, file=sys.stderr)
