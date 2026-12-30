#!/usr/bin/env python3
"""Oracle for DisorderPredictor.PredictFoldIndex (audit R5-A6).
usage: gen_foldindex_oracle.py <fi2.pl> > foldindex_sherlocc_oracle.tsv
fi2.pl = lines 3-6 (hydro/charge tables) + 687-744 (the unmodified 'Foldindex algo' loop) of sherlocc.pl
(github.com/mtthchrtr/sherlocc, commit b3b4d15) wrapped to read <window> <sequence> from argv; run with perl 5.38 on gap-free rows."""
import subprocess, sys
SEQS = {
 "p53": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNT",
 "asyn": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA",
 "ubiquitin": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
 "gfp": "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK",
 "poly_E": "E"*60,
 "poly_I": "I"*60,
 "poly_K": "K"*60,
 "mixed": "ACDEFGHIKLMNPQRSTVWY"*5,
 "lower": "mkvldekraaggpswqmkvldekraaggpswq",
}
print("# name\twindow\tsequence\tper-position value (sherlocc.pl FoldIndex block, %.3f; 'na' outside the window range)")
for w in (51, 21, 20, 5, 1):
    for name, s in SEQS.items():
        out = subprocess.run(["perl", sys.argv[1], str(w), s.upper()], capture_output=True, text=True, check=True).stdout.split("\n")
        vals = [l.split("\t")[1] for l in out if l]
        print(f"{name}\t{w}\t{s}\t" + ",".join(vals))
