// never called: the oracles read uncompressed files
#pragma once
typedef struct BGZF_s { int x; } BGZF;
inline BGZF* bgzf_open(const char*, const char*) { return nullptr; }
inline int bgzf_read(BGZF*, void*, unsigned) { return -1; }
inline int bgzf_close(BGZF*) { return 0; }
