# B15 H2 (AIMER): run the PUBLISHED AIMER 0.1.1 package as a black box (CLI on inputs we choose) and record input/output pairs.
# The package ships its get_bin / bin_extension / get_amr modules compiled for CPython 3.9; they are never opened or inspected,
# only run. Built for linux/amd64 (the shipped modules are most likely x86-64; Docker Desktop on Apple silicon emulates it).
FROM --platform=linux/amd64 python:3.9-slim
RUN apt-get update && apt-get install -y --no-install-recommends git samtools bedtools ca-certificates && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir "numpy==1.22.3" "pandas==1.4.2" pyfasta "pybedtools>=0.9.0" "pyranges>=0.0.115" "gtfparse==1.2.1"
COPY run.sh fit_amr.py /usr/local/bin/
RUN chmod +x /usr/local/bin/run.sh
WORKDIR /work
ENTRYPOINT ["/usr/local/bin/run.sh"]
