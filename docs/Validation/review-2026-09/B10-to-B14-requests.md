# B10 → B14 requests

Owner instruction (2026-12-26): programs of the reference suites that belong to another batch are passed to that batch for development.

The profile-HMM code (`Plan7ProfileHmm*`) is owned by B14, so the following HMMER programs, listed in `B10.md` under owner item F-2 (out-of-unit programs), go to B14:

| Program | What it does | State in the library (checked by name search in `src/`, 2026-12-26) |
|---|---|---|
| `hmmbuild` | builds a profile HMM from a multiple alignment | named in comments only; no port found by B10 |
| `hmmscan` | searches sequences against a profile database | no match |
| `nhmmer` | DNA/RNA query against nucleotide targets | no match |

Oracle: the apt `hmmer` 3.4 package installs all three. B14 should confirm the state before starting; B10 made no code change for these.
