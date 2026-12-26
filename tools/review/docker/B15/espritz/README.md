# B15 / H1 residual: check the ESpritz input conventions against the original programs

`DisorderPredictor.Espritz.cs` reproduces the BRNN 3.01 forward pass of the ESpritz model files exactly (locked to the library
compiled from the public Porter5 source). What the model files do not say, and only the original `disbinD/N/X` can confirm:
the Atchley-factor scale (fed unscaled here), the handling of X/U/B/Z (zero vector here), and whether the program post-processes
the network output. End to end, alpha-synuclein and two of the three p53 regions of MobiDB-lite reproduce; the first p53 region
is 33-97 here against 47-95 in the program output (B15.md F118), so a difference in these conventions is likely.

On the Mac (repository root as the current directory; Docker Desktop emulates linux/amd64, the ELF programs are x86-64):

    docker build --platform linux/amd64 -t seqeron-espritz tools/review/docker/B15/espritz
    docker run --rm --platform linux/amd64 -v "$PWD":/repo seqeron-espritz

This clones MobiDB-lite, runs `disbinD/N/X` on the sequences of `espritz_real_oracle.tsv` exactly as `mobidb_lite/espritz.py` does,
writes `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Disorder/espritz/espritz_binary_oracle.tsv` and prints the largest
difference per flavour to the library values. Commit that file; if the differences are not about 1e-4 (the program prints
rounded scores), the next session adjusts `EncodeEspritz` until the numbers agree and points the real-file test at the
binary file.
