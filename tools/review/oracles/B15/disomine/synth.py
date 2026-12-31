"""Deterministic synthetic network weights shared by the oracle generators and the C# tests (the real topology, random values).
w(k) = ((splitmix64(seed + k) >> 40) % 20001 - 10000) / 100000   (five decimals, exactly representable text)."""
M = (1 << 64) - 1

def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M
    return z ^ (z >> 31)

def weight_ints(seed, n, scale=10000):
    return [((splitmix64(seed + k) >> 40) % (2 * scale + 1)) - scale for k in range(n)]

def fmt(i):
    s = "-" if i < 0 else ""
    a = abs(i)
    return f"{s}{a // 100000}.{a % 100000:05d}"

def write_weights(path, seed, n, scale=10000):
    with open(path, "w", newline="\n") as f:
        for i in weight_ints(seed, n, scale):
            f.write(fmt(i) + "\n")
