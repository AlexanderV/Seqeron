# B15 H1 residual: confirm the ESpritz input conventions against the ORIGINAL disbinD/N/X programs (run by the owner).
# The disbin* programs shipped by MobiDB-lite are x86-64 Linux executables, so build/run as linux/amd64
# (on Apple silicon Docker Desktop emulates it).
FROM --platform=linux/amd64 python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends git g++ ca-certificates libstdc++6 && rm -rf /var/lib/apt/lists/*
COPY run.sh /usr/local/bin/run.sh
RUN chmod +x /usr/local/bin/run.sh
WORKDIR /work
ENTRYPOINT ["/usr/local/bin/run.sh"]
