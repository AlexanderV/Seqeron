Differential sweeps of B10 p24 (spades.py --assembly-graph, --read-cov-threshold, --series-analysis) against the apt spades 3.15.5.
driver_Program.cs.txt: the console driver (copy to Program.cs of a net10.0 project referencing Seqeron.Genomics.Alignment and .Analysis); set P24_DRIVER to its dll.
Copy the scripts into an empty work directory (they import gen.py from there) and run
  python3 graph.py 0 25     # --metaplasmid / --metaviral --assembly-graph (record sets); classifies differences that also occur without the graph
  python3 hmm.py 0 40       # --custom-hmms --assembly-graph in five modes, every output file
  python3 rct.py 0 20       # --read-cov-threshold, every output file
  python3 series.py 0 36    # --series-analysis: the port writes .kmm/.bpr, spades-core reads them, the three files are compared

Open findings reproduced here (B10 F5305, F5306):
  graph.py: seeds 3, 5, 7, 10, 12 (MetaPlasmid) differ with and without the graph (pre-existing metaplasmid path extension divergence);
            seeds 11, 16 (MetaPlasmid) differ with the graph only, same symptom (an extra or a missing circular record).
  hmm.py:   seed 14 (Default mode, perturbed graph): one contig is extended past the edge where spades-core stops.
