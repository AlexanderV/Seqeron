"""AGFusion 1.5.0 oracle (A1-14): executes agfusion.model.FusionTranscript.predict_effect on the isoform pairs of cases.tsv.
usage: agf13.py <dir> [plain]
Only the domain lookup (_annotate, needs AGFusion's SQLite database) is replaced.  pyensembl >= 2.4x returns coding_sequence_position_ranges
in ascending order while AGFusion's '-' branch walks them in transcript order (as pyensembl 2.3 returned them); without 'plain' the order is restored."""
import sys, os, logging, types, warnings, collections
warnings.simplefilter("ignore")
d = sys.argv[1]; plain = len(sys.argv) > 2 and sys.argv[2] == "plain"
import pyensembl
from pyensembl import Genome, Transcript
from agfusion import model
logging.disable(logging.CRITICAL)
cache = os.path.join(d, "pecache" + pyensembl.__version__); os.makedirs(cache, exist_ok=True); os.environ["PYENSEMBL_CACHE_DIR"] = cache
kw = dict(reference_name="syn", annotation_name="syn", gtf_path_or_url=os.path.abspath(f"{d}/agf.gtf"), transcript_fasta_paths_or_urls=[os.path.abspath(f"{d}/transcripts.fa")])
g = Genome(**kw); g.index()
if not plain:
    orig = Transcript.coding_sequence_position_ranges
    get = getattr(orig, "func", None) or getattr(orig, "fget", None)
    Transcript.coding_sequence_position_ranges = property(lambda t: sorted(get(t), reverse=t.strand == "-"))
model.FusionTranscript._annotate = lambda self: None
db = types.SimpleNamespace(logger=logging.getLogger("x"))
iso = collections.defaultdict(list)
for t in g.transcripts(): iso[t.gene_id].append(t)
err = collections.Counter()
for line in open(f"{d}/cases.tsv"):
    i, a, b, p5, p3, d5, d3, *_ = line.rstrip("\n").split("\t")
    if a not in iso or b not in iso: continue
    if (int(d5) == 1) != (iso[a][0].strand == "+") or (int(d3) == 0) != (iso[b][0].strand == "+"): continue
    p5, p3 = int(p5) + 1, int(p3) + 1
    ga = types.SimpleNamespace(junction=p5, gene=types.SimpleNamespace(name=a)); gb = types.SimpleNamespace(junction=p3, gene=types.SimpleNamespace(name=b))
    for t1 in iso[a]:
        for t2 in iso[b]:
            inside = t1.contains(t1.contig, p5, p5) and t2.contains(t2.contig, p3, p3)      # Fusion.__init__
            try: f = model.FusionTranscript(transcript1=t1, transcript2=t2, gene5prime=ga, gene3prime=gb, db=db, predict_effect=inside)
            except Exception as e: err[type(e).__name__ + ": " + str(e)[:80]] += 1; print("A", i, t1.id, t2.id, "ERROR", sep="\t"); continue
            if not inside: print("A", i, t1.id, t2.id, "outside", sep="\t"); print("C", i, t1.id, t2.id, "outside", sep="\t"); continue
            print("C", i, t1.id, t2.id, f.transcript_cdna_junction_5prime, f.transcript_cdna_junction_3prime, str(f.cdna.seq), sep="\t")
            r = [f.effect_5prime, f.effect_3prime, int(f.has_coding_potential)]
            if f.has_coding_potential: r += [f.transcript_cds_junction_5prime, f.transcript_cds_junction_3prime, f.effect, str(f.protein.seq), str(f.cds.seq)]
            print("A", i, t1.id, t2.id, *r, sep="\t")
print(pyensembl.__version__, dict(err), file=sys.stderr)
