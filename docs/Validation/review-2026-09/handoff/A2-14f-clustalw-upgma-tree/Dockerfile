# TEMPORARY hand-off image A2-14f-clustalw-upgma-tree: ClustalW 2.1 (Debian source package clustalw 2.1+lgpl-7, src/ of the unmodified upstream sources) built TWICE from source with g++:
#   clustalw_O0   : -O0 -g          (the build that runs the UPGMA code to the end)
#   clustalw_O2   : -O2             (what a distribution build looks like; probed on 20 sets to document the crash)
# WHY: the installed Debian binary /usr/bin/clustalw (2.1+lgpl-7) SEGMENTATION-FAULTS on every `-CLUSTERING=UPGMA` run (-ALIGN and -TREE), so it cannot be the oracle of the UPGMA `-TREE`
# of the port (Seqeron.Genomics.ClustalW: ClustalWTreeCommands.RootedTreeFromAlignment); the same source compiled at -O0 runs. No patch of any kind. Build and run with `--platform linux/amd64`.
# No account data, no secrets; downloads use the neutral User-Agent "Seqeron-review/1.0".
ARG BASE=debian:12.7-slim@sha256:d83056144b2dd301730d2739635c8cbdeaaae20d6887146434184f8c060f03ce
FROM --platform=linux/amd64 ${BASE}

RUN apt-get update \
 && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends ca-certificates g++ make python3 zip file procps \
 && rm -rf /var/lib/apt/lists/*

COPY fetch_src.py /opt/fetch_src.py
RUN mkdir -p /opt/cwsrc && cd /opt/cwsrc && python3 -I /opt/fetch_src.py

# The build never aborts the image: its log goes to /opt/cw/build_<name>.log, a failed build leaves /opt/cw/BUILD_FAILED_<name> (in_container.sh then returns the logs).
RUN mkdir -p /opt/cw; cd /opt/cwsrc/src; \
    INC="-I. -Igeneral -Ialignment -Itree -Itree/UPGMA -IsubstitutionMatrix -Ipairwise -ImultipleAlign -IfileInput -Iinterface -DHAVE_CONFIG_H -DOS_UNIX=1"; \
    for v in O0 O2; do \
      FL="-O2"; [ "$v" = O0 ] && FL="-O0 -g"; \
      ( g++ -std=gnu++98 $FL -w $INC -o /opt/cw/clustalw_$v $(find . -name '*.cpp') ) > /opt/cw/build_$v.log 2>&1 \
        || echo BUILD_FAILED > /opt/cw/BUILD_FAILED_$v; \
    done; \
    sha256sum /opt/cw/clustalw_* > /opt/cw/binaries.sha256 2>/dev/null; cp /opt/cwsrc/fetch_src.sha256 /opt/cw/; ls -l /opt/cw
WORKDIR /work
