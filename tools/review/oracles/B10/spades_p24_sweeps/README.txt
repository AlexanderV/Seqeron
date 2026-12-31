Differential sweeps of B10 p24 (spades.py --assembly-graph, --read-cov-threshold, --series-analysis) against the apt spades 3.15.5.
driver_Program.cs.txt: the console driver (copy to Program.cs of a net10.0 project referencing Seqeron.Genomics.Alignment and .Analysis); set P24_DRIVER to its dll.
Copy the scripts into an empty work directory (they import gen.py from there) and run
  python3 graph.py 0 25     # --metaplasmid / --metaviral --assembly-graph (record sets); classifies differences that also occur without the graph
  python3 hmm.py 0 40       # --custom-hmms --assembly-graph in five modes, every output file
  python3 rct.py 0 20       # --read-cov-threshold, every output file
  python3 series.py 0 36    # --series-analysis: the port writes .kmm/.bpr, spades-core reads them, the three files are compared

  python3 wide.py 0 150  # --metaplasmid / --metaviral (graph and plain) and --plasmid, many seeds
spades-core compiles DEBUG/TRACE logging out; to compare paths, copy /usr/share/spades/configs, set debug_output true in
debruijn/pe_params.info and run spades.py --debug --configs-dir <copy>: K<k>/path_extend holds the paths of the last resolution
(for the earlier rounds, rerun the spades-core command of run_spades.sh with FIFOs in place of those files).

B10 F5305 (metaplasmid circular records) and F5306 (one HMM contig extension), found by these sweeps, are fixed (F5500-F5502):
graph.py seeds 3, 5, 7, 10, 11, 12, 16 and hmm.py seed 14.
