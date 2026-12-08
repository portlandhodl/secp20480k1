# secp20480k1

A 20480-bit Koblitz-style (j = 0) elliptic curve, `y² = x³ + 34` over a prime
field, with prime order (cofactor 1). It comes with a deterministic,
reproducible parameter search, a reference implementation in Rust, and
benchmarks.

Full specification and benchmark write-up:
<https://claude.ai/artifact/59nqyYZJPn15ZH8x1js93W>

> **Not for production.** The arithmetic is variable-time (GMP via `rug`), so
> it leaks secrets through timing. `p` and `n` are probable primes (they pass
> GMP's Baillie–PSW and Miller–Rabin tests), not proven primes. Twist security is
> not established. Because ECDSA here uses SHA-512, signature security is capped
> at 256 bits. Like every elliptic curve, it offers no resistance to quantum
> attacks.

## Layout

| Path | Contents |
|---|---|
| `src/cm.rs` | CM order construction (4p = t² + 3v²), seed expansion, Cornacchia, Tonelli–Shanks |
| `src/params.rs` | Choosing b, deriving the generator, embedding degree, twist trial factoring, GLV constants |
| `src/curve.rs` | Field and point arithmetic (Jacobian, wNAF, GLV), SEC1 encoding, ECDH, ECDSA |
| `src/bin/search.rs` | Resumable, sieved, parallel search for (p, n) |
| `src/bin/finalize.rs` | Turns a search result into a parameter file plus a report |
| `src/bin/kat.rs` | Known-answer tests: regenerates secp256k1 and runs GLV self-checks |
| `src/bin/bench.rs` | Benchmarks, with `k256` as the reference |
| `params/` | `secp20480k1.txt` (final parameters) and a 2048-bit dry run |
| `search-20480/` | Search log, state, and result from the run that produced the parameters |
| `results/` | Benchmark CSV, text output, and machine description |

## Requirements

Rust (edition 2024) and a system GMP (`libgmp-dev`).

## Reproduce

```sh
cargo build --release

# Parameter search (≈2.3 h on 12 threads for 20480 bits)
./target/release/search 20480 secp20480k1 32 search-20480
./target/release/finalize search-20480/result.txt secp20480k1 params/secp20480k1.txt

# Known-answer tests
./target/release/kat params/secp20480k1.txt params/secp2048k1-dryrun.txt

# Benchmarks (CSV on stdout, readable table on stderr)
./target/release/bench params/secp20480k1.txt params/secp2048k1-dryrun.txt > results/bench.csv
```

`sha256sum params/secp20480k1.txt` should give
`c379af22e8fd325a15f5a44c652c66a93004cf757ac856eda182ce77c963892a`.

## Headline numbers

Measured single-threaded on an AMD Ryzen 5 7600X. Full results are in `results/`.

| Operation | secp20480k1 |
|---|---|
| ECDSA sign | ≈4.8 s |
| ECDSA verify | ≈6.5 s |
| ECDH / keygen | ≈4.8 s |

That is about 26,800× slower than secp256k1 running on the same code. GLV gives a 1.65× speed-up.
