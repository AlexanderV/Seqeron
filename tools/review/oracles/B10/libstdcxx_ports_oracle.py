#!/usr/bin/env python3
"""Oracle for the shared libstdc++ ports (B10 F4000-F4049): std::sort, push_heap/pop_heap, the iteration order of
std::unordered_map and std::hash<std::string>. Compiles the C++ program below with the system g++ and prints the
numbers pinned in Libstdcxx_SharedPorts_Tests.cs. Usage: python3 libstdcxx_ports_oracle.py"""
import pathlib
import subprocess
import tempfile

CPP = r"""
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <string>
#include <unordered_map>
#include <vector>

static uint64_t state;
static uint64_t rnd() { state = state * 6364136223846793005ULL + 1442695040888963407ULL; return state >> 33; }
static uint64_t mix(uint64_t sum, uint64_t v) { return sum * 1000003ULL + v; }

int main()
{
    // std::sort of ids by a key with many ties
    for (int n : {2, 16, 17, 100, 1000, 100000})
        for (int m : {1, 3, 1000}) {
            state = 4000 + n + m;
            std::vector<int> key(n), id(n);
            for (int i = 0; i < n; i++) { key[i] = rnd() % m; id[i] = i; }
            std::sort(id.begin(), id.end(), [&](int a, int b) { return key[a] < key[b]; });
            uint64_t s = 0;
            for (int i : id) s = mix(s, i);
            printf("sort %d %d %llu\n", n, m, (unsigned long long)s);
        }
    // McIlroy's adversary ("A killer adversary for quicksort", 1999): drives the introsort into its heap-sort fallback
    for (int n : {17, 1000, 20000}) {
        std::vector<int> val(n, n), id(n);
        for (int i = 0; i < n; i++) id[i] = i;
        int solid = 0, candidate = 0;
        long long calls = 0;
        std::sort(id.begin(), id.end(), [&](int x, int y) {
            calls++;
            if (val[x] == n && val[y] == n) { if (x == candidate) val[x] = solid++; else val[y] = solid++; }
            if (val[x] == n) candidate = x; else if (val[y] == n) candidate = y;
            return val[x] < val[y];
        });
        uint64_t s = 0;
        for (int i : id) s = mix(s, i);
        printf("adversary %d %lld %llu\n", n, calls, (unsigned long long)s);
    }
    // std::push_heap / std::pop_heap, mixed, priorities with many ties
    for (int m : {1, 4, 1000}) {
        state = 4100 + m;
        std::vector<std::pair<int, int>> h;
        auto less = [](const std::pair<int, int>& a, const std::pair<int, int>& b) { return a.first < b.first; };
        uint64_t s = 0;
        int next = 0;
        for (int step = 0; step < 20000 || !h.empty(); step++) {
            if (step < 20000 && (h.empty() || rnd() % 5 < 3)) {
                h.push_back({(int)(rnd() % m), next++});
                std::push_heap(h.begin(), h.end(), less);
            } else {
                std::pop_heap(h.begin(), h.end(), less);
                s = mix(s, h.back().second);
                h.pop_back();
            }
        }
        printf("heap %d %llu\n", m, (unsigned long long)s);
    }
    // std::hash<std::string> and the iteration order of std::unordered_map<std::string, int>
    for (int n : {1, 13, 14, 60, 5000}) {
        std::unordered_map<std::string, int> map;
        uint64_t h = 0;
        for (int i = 0; i < n; i++) {
            std::string key = std::to_string(i * 7919) + std::string(i % 11, 'x') + (i % 3 ? "\xc3\xa9" : "");
            h = mix(h, std::hash<std::string>{}(key));
            map.emplace(key, i);
        }
        uint64_t s = 0;
        for (const auto& e : map) s = mix(s, e.second);
        printf("strings %d %llu %llu\n", n, (unsigned long long)h, (unsigned long long)s);
    }
    // integer keys, a map per round as in MetaBAT's label propagation
    for (int n : {5, 40, 3000}) {
        std::unordered_map<size_t, int> map;
        state = 4200 + n;
        int added = 0;
        while (added < n) added += map.emplace((size_t)(rnd() % (4 * n)), added).second;
        uint64_t s = 0;
        for (const auto& e : map) s = mix(s, e.second);
        printf("ints %d %llu\n", n, (unsigned long long)s);
    }
}
"""

with tempfile.TemporaryDirectory() as work:
    source = pathlib.Path(work, "oracle.cpp")
    source.write_text(CPP)
    binary = pathlib.Path(work, "oracle")
    subprocess.run(["g++", "-O2", "-std=c++17", "-o", str(binary), str(source)], check=True)
    print(subprocess.run(["g++", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0])
    print(subprocess.run([str(binary)], capture_output=True, text=True, check=True).stdout, end="")
