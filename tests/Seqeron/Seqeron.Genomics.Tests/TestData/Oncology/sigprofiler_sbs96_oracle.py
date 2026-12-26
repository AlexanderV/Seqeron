#!/usr/bin/env python3
"""Oracle of the SBS-96 catalog: runs the unmodified SigProfilerMatrixGenerator 1.6.0 on random variants.

    python3 -I sigprofiler_sbs96_oracle.py <site> <out.txt.gz> [first] [count]

<site> is the directory the SigProfilerMatrixGenerator wheel was unpacked into
(`pip download --no-deps SigProfilerMatrixGenerator==1.6.0`, then unzip), <out> the file to write.

What runs unmodified (nothing of the counting is reimplemented here):
  * convert_input_to_simple_files.convertVCF -- VCF to the simple per-chromosome text format, with the allele
    checks, the duplicate rule and the splitting of a two-base substitution into two lines.
  * MutationMatrixGenerator.catalogue_generator_single -- reads the trinucleotide context out of the reference
    and counts the 6144-channel matrix (the DBS part of the same function runs as well).
  * MutationMatrixGenerator.matrix_generator -- folds 6144 to 1536 to 96.
  * the block of SigProfilerMatrixGeneratorFunc that defines tsb_ref, bias_sort and the 6144 row labels is
    exec'd verbatim out of the installed source (it sits inside the function, so it cannot be imported).

Replaced: the installed reference genome. SigProfilerMatrixGenerator reads one byte per base from
`references/chromosomes/tsb/<genome>/<chrom>.txt` (tsb class x base, see tsb_ref); this script writes such files
for random short contigs, so no 3 GB download is needed. The genome manifest of GRCh37 is used for the
chromosome names; `SigProfilerMatrixGeneratorFunc` itself is not called because it verifies the md5 of every
installed chromosome file.

Output (text, gzipped), one block per case:
    CASE <n> [ADJ]      ADJ: the case has substitutions at adjacent positions, i.e. the doublet branch of
                        catalogue_generator_single also ran; only the catalog and ANALYZED are then comparable.
    REF <contig> <bases>            the bases the reference callback of the C# side returns (N included)
    VAR <contig> <pos> <ref> <alt>  input variant, in input order (the VCF line order)
    ANALYZED <n>                    total_analyzed of catalogue_generator_single (counted substitutions)
    SKIPPED <n>                     skipped_count of convertVCF + catalogue_generator_single (not for ADJ)
    WHY <reason> <n>                skips by the message the original logs (not for ADJ cases)
    CAT <label>:<count> ...         the non-zero channels of the SBS96 matrix
    PENTA <label>:<count> ...       the non-zero channels of the SBS1536 matrix
    SEQ <contig>:<pos>:<label> ...  the lines of vcf_files/SNV/<contig>_seqinfo.txt, without the strand: every counted
                                    substitution with its five-base context; missing where the original stops when it writes them
"""

import gzip
import io
import os
import random
import shutil
import sys
import tempfile
import textwrap

TSB_CLASS = [0, 4, 8, 12]  # N, T, U, B
BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}

REASONS = [
    ("is not supported by the selected reference genome", "unsupported-contig"),
    ("The ref base is not recognized", "unrecognised-reference"),
    ("The mutation base is not recognized", "unrecognised-alternate"),
    ("The ref base appears to match the mutated base", "reference-equals-alternate"),
    ("There appears to be a duplicate single base substitution", "duplicate"),
    ("The position is out of range", "out-of-range"),
    ("The reference base does not match the reference genome", "reference-mismatch"),
    ("There appears to be an error in this line", "ambiguous-context"),
]


def load_originals(site):
    sys.path.insert(0, site)
    from SigProfilerMatrixGenerator.scripts import MutationMatrixGenerator as mat_gen
    from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as func
    from SigProfilerMatrixGenerator.scripts import convert_input_to_simple_files as convert_in

    source = open(func.__file__).read().split("\n")
    block = textwrap.dedent("\n".join(source[214:1090]))  # tsb_ref .. the 6144/DINUC row labels
    names = {"perm": func.perm}
    exec(compile(block, func.__file__, "exec"), names)  # noqa: S102 - the original's own statements
    return mat_gen, func, convert_in, names


def encode_contig(bases, rng):
    """One byte per base, as the installed `tsb/<chrom>.txt` holds it (tsb class x base)."""
    out = bytearray()
    for base in bases:
        klass = rng.randrange(4)
        out.append(16 + klass if base == "N" else TSB_CLASS[klass] + BASE_INDEX[base])
    return bytes(out)


def make_case(rng, contigs, allow_adjacent):
    reference = {}
    for contig in contigs:
        length = rng.randrange(12, 46)
        reference[contig] = "".join(
            rng.choice("ACGT" if rng.random() > 0.08 else "N") for _ in range(length))

    variants = []
    for contig in contigs:
        bases = reference[contig]
        used = []
        for _ in range(rng.randrange(3, 9)):
            position = rng.randrange(1, len(bases) + 1)
            if not allow_adjacent and any(abs(position - p) == 1 for p in used):
                continue
            used.append(position)
            genome = bases[position - 1]
            reference_allele = genome if rng.random() < 0.7 else rng.choice("ACGTN")
            alternate = rng.choice("ACGT")
            kind = rng.random()
            if kind < 0.08:
                reference_allele = reference_allele.lower()
            elif kind < 0.16:
                alternate = alternate.lower()
            elif kind < 0.24:
                alternate = alternate + "," + rng.choice("ACGT")  # multi-allelic
            elif kind < 0.32:
                reference_allele = reference_allele + rng.choice("ACGT")  # deletion-like / DNP
                if allow_adjacent and rng.random() < 0.5:
                    alternate = alternate + rng.choice("ACGT")  # two-base substitution
            elif kind < 0.38:
                alternate = "-"
            elif kind < 0.44:
                reference_allele = "-"
            variants.append((contig, position, reference_allele, alternate))
    rng.shuffle(variants)
    for _ in range(rng.randrange(0, 3)):  # consecutive duplicates of a line
        if variants:
            index = rng.randrange(len(variants))
            variants.insert(index, variants[index])
    if variants and rng.random() < 0.3:  # a contig the reference does not have
        variants.insert(rng.randrange(len(variants)), ("ZZ", 7, "C", "T"))
    return reference, variants


def run_original(mat_gen, func, convert_in, names, reference, variants, work):
    """The SBS96 catalog, total_analyzed, skipped_count and the skips by reason."""
    return run_matrices(mat_gen, func, convert_in, names, reference, variants, work)[:4]


def run_matrices(mat_gen, func, convert_in, names, reference, variants, work, seq_info=False):
    """convertVCF + catalogue_generator_single + matrix_generator on one sample; also the SBS1536 catalog and the seqinfo lines."""
    sample = "S1"
    for directory in ("input", "temp", "tsb", "out"):
        shutil.rmtree(os.path.join(work, directory), ignore_errors=True)
        os.makedirs(os.path.join(work, directory))
    chrom_path = os.path.join(work, "tsb") + "/"
    rng = random.Random(1)
    for contig, bases in reference.items():
        with open(chrom_path + contig + ".txt", "wb") as handle:
            handle.write(encode_contig(bases, rng))

    vcf_path = os.path.join(work, "input") + "/"
    with open(vcf_path + sample + ".vcf", "w") as handle:
        for contig, position, reference_allele, alternate in variants:
            print("\t".join([contig, str(position), ".", reference_allele, alternate]), file=handle)

    log_file = os.path.join(work, "log.out")
    open(log_file, "w").close()
    output_path = os.path.join(work, "temp") + "/"
    snv, _indel, skipped, samples = convert_in.convertVCF(
        "P", vcf_path, "GRCh37", output_path, func.NCBI_CHROMOSOME_ALIASES, log_file)

    mutation_pd = {"6144": func.pd.DataFrame(0, index=names["mut_types"], columns=samples)}
    dinuc = func.pd.DataFrame(0, index=names["mutation_types_tsb_context"], columns=samples)
    analyzed = 0
    if snv:
        for name in sorted(os.listdir(output_path + "SNV/")):
            contig = name.split("_")[0]
            if not os.path.exists(chrom_path + contig + ".txt"):
                continue
            with open(output_path + "SNV/" + name) as handle:
                lines = [line.strip().split() for line in handle]
            if not lines:
                continue
            lines = sorted(lines, key=lambda x: (x[0], int(x[2])))
            mutation_pd, skipped_mut, total, _total_dinuc, dinuc = mat_gen.catalogue_generator_single(
                lines, contig, mutation_pd, dinuc, names["mutation_types_tsb_context"], vcf_path, vcf_path,
                [name], None, chrom_path, "P", os.path.join(work, "out") + "/", "6144", False, "GRCh37",
                func.NCBI_CHROMOSOME_ALIASES, True, False, None, False, False, names["tsb_ref"], "", False, seq_info,
                False, log_file)
            skipped += skipped_mut
            analyzed += total

    matrices = mat_gen.matrix_generator(
        "6144", os.path.join(work, "out") + "/", "P", samples, names["bias_sort"], mutation_pd, False,
        names["mut_types"], False, None, True, False, False)
    catalog, penta = ({label: int(matrices[context].at[label, sample]) for label in matrices[context].index} for context in ("96", "1536"))
    sequences = []
    folder = os.path.join(work, "out", "vcf_files", "SNV")
    for name in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
        for line in open(os.path.join(folder, name)):
            _sample, contig, position, label, _strand = line.rstrip("\n").split("\t")
            sequences.append("%s:%s:%s" % (contig, position, label[2:]))
    why = {}
    for line in open(log_file):
        for needle, reason in REASONS:
            if needle in line:
                why[reason] = why.get(reason, 0) + 1
    return catalog, analyzed, skipped, why, penta, sequences


def main():
    site, out_path = sys.argv[1], sys.argv[2]
    first = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    count = int(sys.argv[4]) if len(sys.argv) > 4 else 120
    mat_gen, func, convert_in, names = load_originals(site)
    work = tempfile.mkdtemp(prefix="sbs96oracle")
    try:
        with open(out_path, "wb") as handle, io.TextIOWrapper(
                gzip.GzipFile(filename="", mode="wb", compresslevel=9, fileobj=handle, mtime=0)) as out:
            for case in range(first, first + count):
                rng = random.Random(case)
                contigs = rng.sample(["1", "2", "7", "X", "MT"], rng.randrange(1, 3))
                adjacent = case % 3 == 0
                reference, variants = make_case(rng, contigs, adjacent)
                if not variants:
                    continue
                try:
                    try:
                        catalog, analyzed, skipped, why, penta, sequences = run_matrices(
                            mat_gen, func, convert_in, names, reference, variants, work, seq_info=True)
                    except IndexError:  # seqInfo reads the bases between neighbours, also beyond the end of the contig
                        catalog, analyzed, skipped, why, penta, _ = run_matrices(
                            mat_gen, func, convert_in, names, reference, variants, work)
                        sequences = None
                except UnboundLocalError:
                    # Defect of the original: when every substitution of the input is rejected by the allele
                    # checks, convertVCF closes `outFiles`, which it then never opened. Such a case cannot be
                    # run and is left out.
                    continue
                print("CASE", case, "ADJ" if adjacent else "", file=out)
                for contig, bases in reference.items():
                    print("REF", contig, bases, file=out)
                for variant in variants:
                    print("VAR", *variant, file=out)
                print("ANALYZED", analyzed, file=out)
                if not adjacent:
                    print("SKIPPED", skipped, file=out)
                    for _needle, reason in REASONS:
                        if reason in why:
                            print("WHY", reason, why[reason], file=out)
                print("CAT", " ".join(
                    f"{label}:{value}" for label, value in catalog.items() if value), file=out)
                print("PENTA", " ".join(f"{label}:{value}" for label, value in penta.items() if value), file=out)
                if sequences is not None:
                    print("SEQ", *sequences, file=out)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
