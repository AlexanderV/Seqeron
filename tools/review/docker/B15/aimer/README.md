# B15 / H2 (AIMER): black-box oracle run by the owner

The session could not import the shipped AIMER modules itself (the auto-mode classifier refused the first `import AIMER`), so
the black-box run is packaged. Nothing in the package is opened, only executed through its command line, on the published
example and on a synthetic grid.

On the Mac (repository root as the current directory):

    docker build --platform linux/amd64 -t seqeron-aimer tools/review/docker/B15/aimer
    docker run --rm --platform linux/amd64 -v "$PWD":/repo seqeron-aimer

It writes `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/aimer_binary/` (bin/extended/amr files of the example,
`get_bin` runs with bin lengths 150/300/600, `bin_extension` runs with gap 300/700/1500, and `aimer_get_amr_grid.tsv`:
600 synthetic (Score, Length, Max_cg, Ratio) rows with the printed `Prob`) and prints the logistic coefficients fitted to the
grid, the residual and the number of printed digits of `Prob`. If `Prob` is printed with only a few digits the fit is
approximate: the next session then decides with the owner whether coefficients to that precision are acceptable (B15 decided
earlier that a fit to the 33 rounded paper probabilities is not). Commit the directory; the next session sets
`AimerLogisticModel` defaults from the exact grid fit, the window/read-to-bin rule and the boundary-bin rule from the
`get_bin` / `bin_extension` runs, and replaces the F64 caller parameters.
