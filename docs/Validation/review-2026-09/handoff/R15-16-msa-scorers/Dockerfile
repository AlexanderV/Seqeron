# TEMPORARY hand-off image R15-16-msa-scorers: the BAliBASE scoring programs bali_score 3.01 and 4.0 built from the publisher's source archives (the prebuilt binaries of the 4.0 archive are deleted first)
# and FastSP (Java), each pinned by SHA-256 (the files the audit machine read, 2026-12-26). A download or build failure stops the image build: nothing runs. No account data; User-Agent "Seqeron-review/1.0".
FROM debian:12-slim

RUN apt-get update \
 && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends ca-certificates curl gcc libc6-dev make libexpat1-dev default-jre-headless python3 \
 && rm -rf /var/lib/apt/lists/*

RUN mkdir -p /opt/src /opt/bin && cd /opt/src \
 && curl -fsSL -A "Seqeron-review/1.0" -o BAliBASE_R1-5.tar.gz https://bigest-icube.fr/balibase/BalibaseDownload/BAliBASE_R1-5.tar.gz \
 && curl -fsSL -A "Seqeron-review/1.0" -o BAliBASE_R10_bali_score.tar.gz https://bigest-icube.fr/balibase/BalibaseDownload/BAliBASE_R10_bali_score.tar.gz \
 && curl -fsSL -A "Seqeron-review/1.0" -o FastSP.jar https://raw.githubusercontent.com/smirarab/FastSP/master/FastSP.jar \
 && printf '%s  %s\n' \
      5378cf4e2e0741f788a0175d4fcb78c54387102b243e8de16c5e2cafed928190 BAliBASE_R1-5.tar.gz \
      0d0c77cb4990c8ff28158b5aabdc80c3dfc14dddecaf66921854342d353e9fbf BAliBASE_R10_bali_score.tar.gz \
      b76c8205e65c6023f11b614e48ee3a587bec29340d8aec70f8a90a060d12ae10 FastSP.jar > pins.sha256 \
 && sha256sum -c pins.sha256 \
 && cp FastSP.jar /opt/bin/FastSP.jar \
 && mkdir v3 v4 \
 && tar xzf BAliBASE_R1-5.tar.gz -C v3 bb3_release/bali_score_src \
 && tar xzf BAliBASE_R10_bali_score.tar.gz -C v4

# the makefiles point at an expat source tree inside the archive; the system library is used instead
RUN cd /opt/src/v3/bb3_release/bali_score_src \
 && rm -f *.o bali_score \
 && make -f makefile EXPAT_INC=/usr/include EXPAT_LIB=/usr/lib/x86_64-linux-gnu \
 && cp bali_score /opt/bin/bali_score301 \
 && cd /opt/src/v4/bali_score_src \
 && rm -f *.o bali_score bali_score_block bali_score_reliable \
 && make -f makefile EXPAT_INC=/usr/include EXPAT_LIB=/usr/lib/x86_64-linux-gnu \
 && cp bali_score /opt/bin/bali_score4 \
 && cp bali_score_reliable /opt/bin/bali_score4_reliable \
 && cp bali_score_block /opt/bin/bali_score4_block

# pre-flight: each program answers on the example of the 4.0 archive (or prints its usage) before the image is accepted
RUN cd /opt/src/v4/bali_score_src \
 && for p in bali_score4 bali_score4_reliable bali_score4_block; do /opt/bin/$p BBA0001.xml BBA0001.test.msf > /tmp/$p.out || { cat /tmp/$p.out; exit 1; }; done \
 && grep -q "CS score=" /tmp/bali_score4.out && grep -q "^BCS " /tmp/bali_score4_block.out \
 && /opt/bin/bali_score301 2>&1 | grep -q "Usage" \
 && printf '>a\nACGT\n>b\nACGT\n' > /tmp/p.fa && java -jar /opt/bin/FastSP.jar -r /tmp/p.fa -e /tmp/p.fa | grep -q "SP-Score"

WORKDIR /work
