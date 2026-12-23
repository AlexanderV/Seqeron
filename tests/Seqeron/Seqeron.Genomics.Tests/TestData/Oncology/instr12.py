# instrumented copy of filter_genomic_support.cpp: print every adjacency that enters the index (nothing else changes)
import sys
s=open(sys.argv[1]).read()
a="\t\t\t// add genomic breakpoint to index\n"
assert s.count(a)==1
s=s.replace(a,'\t\t\tcerr << "PARSED " << contig1 << " " << position1 << " " << (int) direction1 << " " << contig2 << " " << position2 << " " << (int) direction2 << (vcf_sv_type == "INV" ? " INV" : "") << endl; // WP12 instrumentation\n'+a)
open(sys.argv[2],'w').write(s)
