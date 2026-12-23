#!/usr/bin/env python3
"""Tests of the independent FASTA oracle and of the generator of FASTA variants of work package S2.11 (analysis/bench/gen/fasta_oracle.py and gen_fasta.py): the grammar of ADR-005 section 7.2.1 on literal inputs, with the errors that were computed by hand (the same table as
FastaReaderTests.PinnedErrors of the C# tests), and the generator against the oracle (every variant reads back as the text it was made from). Python 3 standard library only."""
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest

GEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bench", "gen")


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(GEN, name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


oracle = load("fasta_oracle")
generator = load("gen_fasta")


def parse(data, **kw):
    text, records, total = oracle.parse(data, **kw)
    return text, [(n, s) for n, s in records], total


def refused(data, **kw):
    try:
        oracle.parse(data, **kw)
    except oracle.Refused as e:
        return (e.kind, e.line, e.offset)
    return None


class Grammar(unittest.TestCase):
    def test_terminators_lf_crlf_and_mixed(self):
        text, records, _ = parse(b">a\r\nAC\nGT\r\nTT\n>b\nCC\r\n")
        self.assertEqual(text, b"ACGTTTCC")
        self.assertEqual(records, [(b"a", 0), (b"b", 6)])

    def test_the_last_line_may_lack_its_terminator(self):
        self.assertEqual(parse(b">a\nACGT")[0], b"ACGT")
        self.assertEqual([n for n, _ in parse(b">a\nAC\n>b")[1]], [b"a", b"b"])

    def test_a_lone_cr_is_an_error_everywhere(self):
        self.assertEqual(refused(b">a\nAC\rGT\n"), ("lone-cr", 2, 5))
        self.assertEqual(refused(b">a\nACGT\r"), ("lone-cr", 2, 7))
        self.assertEqual(refused(b">a\rb\nAC\n"), ("lone-cr", 1, 2))
        self.assertEqual(refused(b">a\n\rACGT\n"), ("lone-cr", 2, 3))
        self.assertEqual(refused(b">a\nACGT\r\r\n"), ("lone-cr", 2, 7))
        self.assertEqual(refused(b"\r"), ("lone-cr", 1, 0))

    def test_the_byte_order_mark_at_offset_0_only(self):
        self.assertEqual(parse(b"\xef\xbb\xbf>a\nACGT\n")[0], b"ACGT")
        self.assertEqual(refused(b"\xef\xbb\xbf>a\nAC GT\n"), ("control-byte", 2, 8))
        self.assertEqual(refused(b"\xef\xbb>a\nAC\n"), ("sequence-before-header", 1, 0))
        self.assertEqual(refused(b"\xef\xbb\xbf\xef\xbb\xbf>a\nAC\n"), ("sequence-before-header", 1, 3))
        self.assertEqual(parse(b">a\nAC\xef\xbb\xbfGT\n")[0], b"AC\xef\xbb\xbfGT", "three letters of 0x80 and above in a sequence line")
        self.assertEqual(refused(b">a\nAC\xef\xbb\xbfGT\n", reject=True), ("not-nucleotide", 2, 5))

    def test_blank_lines_headers_and_comments(self):
        text, records, _ = parse(b"\n>a b \n\nAC\r\n\r\n\nGT\n>\n>>x\n\n")
        self.assertEqual(text, b"ACGT")
        self.assertEqual(records, [(b"a b ", 0), (b"", 4), (b">x", 4)])
        self.assertEqual(refused(b">a\n  \nAC\n"), ("control-byte", 2, 3))
        self.assertEqual(refused(b">a\n;x\nAC\n"), ("comment", 2, 3))
        self.assertEqual(refused(b";x\n>a\n"), ("comment", 1, 0))

    def test_names_utf8_and_the_limit(self):
        self.assertEqual(refused(b">bad\xff\xfename\nAC\n"), ("name-not-utf8", 1, 4))
        self.assertEqual(refused(b">ab\xe2\x82\nAC\n"), ("name-not-utf8", 1, 3))
        self.assertEqual(refused(b">ab\xe2"), ("name-not-utf8", 1, 3))
        self.assertEqual(refused(b">a\xc0\x80b\nAC\n"), ("name-not-utf8", 1, 2))
        self.assertEqual(refused(b">a\xed\xa0\x80b\nAC\n"), ("name-not-utf8", 1, 2))
        self.assertEqual(refused(b">a\xf4\x90\x80\x80b\nAC\n"), ("name-not-utf8", 1, 2))
        self.assertIsNone(refused(b">" + b"n" * (1 << 20) + b"\nAC\n"))
        self.assertEqual(refused(b">" + b"n" * ((1 << 20) + 1) + b"\nAC\n"), ("name-too-long", 1, 0))
        self.assertEqual(refused(b">" + b"n" * ((1 << 20) + 1) + b"\rx\nAC\n"), ("lone-cr", 1, (1 << 20) + 2), "the CRs are judged before the length")
        self.assertEqual(refused(b">\xff" + b"n" * (1 << 20) + b"\nAC\n"), ("name-too-long", 1, 0), "and the length before the UTF-8")

    def test_sequence_before_the_first_header(self):
        self.assertEqual(refused(b"ACGT\n>a\nAC\n"), ("sequence-before-header", 1, 0))
        self.assertEqual(refused(b"\n\r\nACGT\n>a\n"), ("sequence-before-header", 3, 3))

    def test_the_letters_fold_and_the_policy(self):
        self.assertEqual(parse(b">a\nacgtnACGTN*-\xc3\xa9\n")[0], b"ACGTNACGTN*-\xc3\xa9")
        self.assertEqual(parse(b">a\nacgtn\n", fold=False)[0], b"acgtn")
        for byte in range(256):
            if byte in (10, 13):
                continue
            got = refused(b">a\nAC" + bytes([byte]) + b"GT\n")
            self.assertEqual(got is not None, byte < 0x21 or byte == 0x7F, "byte %d" % byte)
        self.assertEqual(refused(b">a\nACNGT\n", reject=True), ("not-nucleotide", 2, 5))
        self.assertEqual(refused(b">a\nacgt\n", reject=True, fold=False), ("not-nucleotide", 2, 3))
        self.assertIsNone(refused(b">a\nacgtACGT\n", reject=True))

    def test_records(self):
        text, records, total = parse(b">a\n>b\nAC\n>c\n>d\n>e\nGT\n>f\n")
        self.assertEqual((text, total), (b"ACGT", 4))
        self.assertEqual(records, [(b"a", 0), (b"b", 0), (b"c", 2), (b"d", 2), (b"e", 2), (b"f", 4)])
        text, records, _ = parse(b">a\nAC\nGT\n>b\xff\nA C\n;x\r", only_first=True)
        self.assertEqual((text, records), (b"ACGT", [(b"a", 0)]), "Records.First: the rest of the input is not looked at")
        self.assertEqual(parse(b"")[0], b"")
        self.assertEqual(parse(b">only\n")[1], [(b"only", 0)])


class Generator(unittest.TestCase):
    def test_every_variant_reads_back_as_the_text_it_was_made_from(self):
        import random
        rng = random.Random(7)
        text = bytes(rng.choice(b"ACGT") for _ in range(30000))
        for variant in generator.VARIANTS:
            fasta, cleaned = generator.make(text, variant, seed=generator.hash_name("t" + variant))
            got, records, total = oracle.parse(fasta)
            self.assertEqual(got, cleaned, variant)
            self.assertEqual(total, len(cleaned), variant)
            self.assertEqual(len(records), 4 if variant in ("blank", "nrec") else 3, variant)
            self.assertEqual(cleaned, text if variant != "nrec" else text[:10000] + b"N" * 1000 + text[10000:], variant)

    def test_the_variants_have_the_shapes_they_name(self):
        text = b"ACGT" * 5000
        widths = {"fa60": 60, "fa70": 70, "fa80": 80}
        for variant, width in widths.items():
            fasta, _ = generator.make(text, variant, seed=1)
            body = [l for l in fasta.split(b"\n") if l and not l.startswith(b">")]
            self.assertEqual(max(len(l) for l in body), width, variant)
        fasta, _ = generator.make(text, "crlf", seed=1)
        self.assertEqual(fasta.count(b"\r\n"), fasta.count(b"\n"))
        fasta, _ = generator.make(text, "lower", seed=1)
        self.assertTrue(any(c in fasta for c in b"acgt"))
        fasta, _ = generator.make(text, "blank", seed=1)
        self.assertIn(b"\n\n", fasta)
        self.assertIn(b">empty record", fasta)
        self.assertEqual(generator.make(text, "fa60", seed=1), generator.make(text, "fa60", seed=1), "deterministic")

    def test_the_command_line_of_the_oracle(self):
        with tempfile.TemporaryDirectory() as d:
            fa = os.path.join(d, "t.fa")
            with open(fa, "wb") as f:
                f.write(b">a\nACgt\n>b\nNN\n")
            ok = subprocess.run([sys.executable, "-I", os.path.join(GEN, "fasta_oracle.py"), fa, "--text", os.path.join(d, "t.txt"), "--table", os.path.join(d, "t.tsv")], capture_output=True, text=True)
            self.assertEqual((ok.returncode, ok.stdout.strip()), (0, "OK\t6\t2"))
            with open(os.path.join(d, "t.txt"), "rb") as f:
                self.assertEqual(f.read(), b"ACGTNN")
            with open(os.path.join(d, "t.tsv")) as f:
                self.assertEqual(f.read(), "0\t61\t0\t4\n1\t62\t4\t2\n")
            with open(fa, "wb") as f:
                f.write(b">a\nAC GT\n")
            bad = subprocess.run([sys.executable, "-I", os.path.join(GEN, "fasta_oracle.py"), fa, "--text", os.path.join(d, "u.txt"), "--table", os.path.join(d, "u.tsv")], capture_output=True, text=True)
            self.assertEqual((bad.returncode, bad.stdout.strip()), (2, "ERROR\tcontrol-byte\t2\t5"))
            self.assertFalse(os.path.exists(os.path.join(d, "u.txt")), "nothing is written for an input that is refused")


if __name__ == "__main__":
    unittest.main()


class Separator(unittest.TestCase):
    """Work package S3.6: --separator puts one letter between consecutive records and refuses a record that holds it (the grammar above is unchanged without it)."""

    def test_one_letter_between_records_none_before_or_after(self):
        text, records, total = oracle.parse(b">a\nACG\n>b\n>c\nTT\n", separator="#")
        self.assertEqual((text, total), (b"ACG##TT", 7))
        self.assertEqual([start for _, start in records], [0, 4, 5])

    def test_without_it_nothing_changes(self):
        data = b">a\nACG\n>b\n>c\nTT\n"
        self.assertEqual(oracle.parse(data), oracle.parse(data, separator=None))
        self.assertEqual(oracle.parse(data)[0], b"ACGTT")

    def test_a_record_that_holds_the_letter_is_refused_at_the_byte(self):
        with self.assertRaises(oracle.Refused) as caught:
            oracle.parse(b">a\nACG\n>b\nTTC\n", separator="C")
        self.assertEqual((caught.exception.kind, caught.exception.line, caught.exception.offset), ("separator-in-record", 2, 4))

    def test_the_fold_decides_what_a_record_holds(self):
        text, _, _ = oracle.parse(b">a\nacg\n>b\nt\n", separator="a")
        self.assertEqual(text, b"ACGaT")
        with self.assertRaises(oracle.Refused):
            oracle.parse(b">a\nacg\n>b\nt\n", separator="A")

    def test_the_first_error_from_the_left_wins(self):
        with self.assertRaises(oracle.Refused) as caught:
            oracle.parse(b">a\nAC GT\n", separator="G")
        self.assertEqual(caught.exception.kind, "control-byte")
        with self.assertRaises(oracle.Refused) as caught:
            oracle.parse(b">a\nACG T\n", separator="G")
        self.assertEqual(caught.exception.kind, "separator-in-record")

    def test_only_the_first_record_has_no_separator(self):
        text, records, _ = oracle.parse(b">a\nAC\n>b\nGT\n", only_first=True, separator="#")
        self.assertEqual((text, len(records)), (b"AC", 1))
