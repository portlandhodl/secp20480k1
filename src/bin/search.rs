//! Deterministic search for a prime-order j=0 curve over a `bits`-bit prime field.
//!
//!   v  = derive_v(seed, bits/2 - 10)           (v ≡ 1 mod 8, top bit set)
//!   t  = t0, t0-2, t0-4, ...                    (t0 = largest odd t with p < 2^bits)
//!   p  = (t^2 + 3v^2)/4, require p ≡ 3 (mod 4), p prime
//!   N_k = ((t+δ_k)^2 + 3(v+ε_k)^2)/4 for the six CM orders; require some N_k prime
//! The answer is the FIRST t (largest) meeting all conditions; for it, the smallest k.
//!
//! Usage: search <bits> <seed> <sieve_log2> <state_dir>

use rayon::prelude::*;
use rug::Integer;
use secp20480k1::cm::{self, SHIFTS};
use std::io::Write;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

#[derive(Clone, Copy)]
struct P {
    q: u32,
    s: u32,  // sqrt(-3) mod q
    tm: u32, // t0 mod q
    vm: u32, // v mod q
}

fn powmod(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = (r as u128 * b as u128 % m as u128) as u64;
        }
        b = (b as u128 * b as u128 % m as u128) as u64;
        e >>= 1;
    }
    r
}

fn sqrt_small(a: u64, p: u64) -> u64 {
    // Tonelli–Shanks for u64 primes, a a QR.
    if p % 4 == 3 {
        return powmod(a, (p + 1) / 4, p);
    }
    let mut q = p - 1;
    let mut s = 0;
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2;
    while powmod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powmod(z, q, p);
    let mut t = powmod(a, q, p);
    let mut r = powmod(a, (q + 1) / 2, p);
    while t != 1 {
        let mut i = 0;
        let mut tt = t;
        while tt != 1 {
            tt = (tt as u128 * tt as u128 % p as u128) as u64;
            i += 1;
        }
        let b = powmod(c, 1 << (m - i - 1), p);
        r = (r as u128 * b as u128 % p as u128) as u64;
        c = (b as u128 * b as u128 % p as u128) as u64;
        t = (t as u128 * c as u128 % p as u128) as u64;
        m = i;
    }
    r
}

fn primes_upto(n: usize) -> Vec<u32> {
    // odd-only sieve
    let half = n / 2;
    let mut comp = vec![false; half + 1];
    let mut i = 1;
    while (2 * i + 1) * (2 * i + 1) <= n {
        if !comp[i] {
            let p = 2 * i + 1;
            let mut j = p * p / 2;
            while j <= half {
                comp[j] = true;
                j += p;
            }
        }
        i += 1;
    }
    (1..=half).filter(|&i| !comp[i] && 2 * i + 1 <= n).map(|i| (2 * i + 1) as u32).collect()
}

fn fermat(n: &Integer) -> bool {
    let e = Integer::from(n - 1u32);
    Integer::from(2).pow_mod(&e, n).map(|r| r == 1).unwrap_or(false)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let bits: u32 = args[1].parse().unwrap();
    let seed = args[2].clone();
    let sieve_log2: u32 = args[3].parse().unwrap();
    let dir = std::path::PathBuf::from(&args[4]);
    std::fs::create_dir_all(&dir).unwrap();
    let state_path = dir.join("state.txt");
    let log_path = dir.join("search.log");
    let mut log = std::fs::OpenOptions::new().create(true).append(true).open(&log_path).unwrap();
    macro_rules! logln { ($($a:tt)*) => {{ let s = format!($($a)*); println!("{s}"); writeln!(log, "{s}").unwrap(); log.flush().unwrap(); }} }

    let vbits = bits / 2 - 10;
    let v = cm::derive_v(&seed, vbits);
    let t0 = cm::derive_t0(&v, bits);
    logln!("bits={bits} seed={seed:?} vbits={vbits} sieve=2^{sieve_log2}");
    logln!("v  = 0x{:x}", v);
    logln!("t0 = 0x{:x}", t0);

    // resume point: first index not yet fully processed
    let mut start: u64 = std::fs::read_to_string(&state_path).ok().and_then(|s| s.trim().parse().ok()).unwrap_or(0);
    logln!("resume at i={start}");

    let t_sieve = Instant::now();
    let limit = 1usize << sieve_log2;
    let primes: Vec<P> = primes_upto(limit)
        .into_par_iter()
        .filter(|&q| q == 3 || q % 3 == 1)
        .map(|q| {
            let q64 = q as u64;
            let s = if q == 3 { 0 } else { sqrt_small(q64 - 3, q64) as u32 };
            P { q, s, tm: t0.mod_u(q), vm: v.mod_u(q) }
        })
        .collect();
    logln!("{} sieving primes prepared in {:?}", primes.len(), t_sieve.elapsed());

    const SEG: u64 = 1 << 22;
    const CHUNK: usize = 192;
    let tested = AtomicU64::new(0);
    let primes_found = AtomicU64::new(0);
    let t_start = Instant::now();
    let mut seg0 = start / SEG * SEG;
    loop {
        // ---- sieve segment [seg0, seg0+SEG) ----
        let ts = Instant::now();
        let marks: Vec<u8> = primes
            .par_chunks(1 << 16)
            .fold(
                || vec![0u8; SEG as usize],
                |mut m, chunk| {
                    for pr in chunk {
                        let q = pr.q as u64;
                        let inv2 = (q + 1) / 2;
                        let seg_mod = seg0 % q;
                        let mut mark = |root: u64, bit: u8| {
                            // t0 - 2i ≡ root (mod q)  =>  i ≡ (t0 - root)/2
                            let i_root = ((pr.tm as u64 + q - root) % q) * inv2 % q;
                            let mut off = (i_root + q - seg_mod) % q;
                            while off < SEG {
                                m[off as usize] |= bit;
                                off += q;
                            }
                        };
                        // p: t^2 + 3v^2 ≡ 0
                        let sv = pr.s as u64 * pr.vm as u64 % q;
                        mark(sv, 1);
                        mark((q - sv) % q, 1);
                        for (k, &(d, e)) in SHIFTS.iter().enumerate() {
                            let w = ((pr.vm as i64 + e).rem_euclid(q as i64)) as u64;
                            let sw = pr.s as u64 * w % q;
                            let nd = ((-d).rem_euclid(q as i64)) as u64;
                            let bit = 2u8 << k;
                            mark((nd + sw) % q, bit);
                            mark((nd + q - sw) % q, bit);
                        }
                    }
                    m
                },
            )
            .reduce(
                || vec![0u8; SEG as usize],
                |mut a, b| {
                    a.iter_mut().zip(b).for_each(|(x, y)| *x |= y);
                    a
                },
            );
        if std::env::var("VERIFY_SIEVE").is_ok() {
            let small: Vec<u32> = primes.iter().map(|p| p.q).take_while(|&q| q < 5000).collect();
            for j in 0..3000u64 {
                let t = Integer::from(&t0 - Integer::from(seg0 + j) * 2u32);
                let mut nums = vec![cm::norm(&t, &v)];
                for k in 0..6 { nums.push(cm::order(&t, &v, k)); }
                for (b, x) in nums.iter().enumerate() {
                    let real = small.iter().any(|&q| x.is_divisible_u(q) && Integer::from(q) != *x);
                    let marked = marks[j as usize] & (1u8 << b) != 0;
                    // every mark must be a real small factor; every real factor q<5000 must be marked
                    if marked && !real {
                        let anyq = primes.iter().any(|p| x.is_divisible_u(p.q));
                        assert!(anyq, "false mark j={j} b={b}");
                    }
                    assert!(!(real && !marked), "missed factor j={j} b={b}");
                }
            }
            logln!("VERIFY_SIEVE ok on 3000 positions");
            return;
        }
        // candidates: t ≡ 3,5 (mod 8) (=> p ≡ 3 mod 4 since v ≡ 1 mod 8), p unmarked, some N_k unmarked
        let t0m8 = t0.mod_u(8) as u64;
        let cands: Vec<u64> = (0..SEG)
            .filter(|&j| {
                let i = seg0 + j;
                if i < start {
                    return false;
                }
                let tm8 = (t0m8 + 8 - (2 * i) % 8) % 8;
                let m = marks[j as usize];
                (tm8 == 3 || tm8 == 5) && m & 1 == 0 && m & 0x7e != 0x7e
            })
            .map(|j| seg0 + j)
            .collect();
        logln!(
            "segment i=[{seg0},{}) sieved in {:?}: {} candidates ({:.5} of positions)",
            seg0 + SEG,
            ts.elapsed(),
            cands.len(),
            cands.len() as f64 / SEG as f64
        );

        for chunk in cands.chunks(CHUNK) {
            let hits: Vec<(u64, usize)> = chunk
                .par_iter()
                .filter_map(|&i| {
                    let j = (i - seg0) as usize;
                    let t = Integer::from(&t0 - Integer::from(i) * 2u32);
                    let p = cm::norm(&t, &v);
                    debug_assert_eq!(p.mod_u(4), 3);
                    tested.fetch_add(1, Ordering::Relaxed);
                    if !fermat(&p) {
                        return None;
                    }
                    primes_found.fetch_add(1, Ordering::Relaxed);
                    let mut hit = None;
                    for k in 0..6 {
                        if marks[j] & (2 << k) != 0 {
                            continue;
                        }
                        let n = cm::order(&t, &v, k);
                        if n.is_even() || n.mod_u(3) == 0 {
                            continue;
                        }
                        tested.fetch_add(1, Ordering::Relaxed);
                        if fermat(&n) {
                            hit = Some((i, k));
                            break;
                        }
                    }
                    Some(hit)
                })
                .collect::<Vec<_>>()
                .into_iter()
                .flatten()
                .collect();
            let last = *chunk.last().unwrap();
            if let Some(&(i, k)) = hits.iter().min() {
                logln!("FOUND i={i} k={k}");
                let t = Integer::from(&t0 - Integer::from(i) * 2u32);
                let mut f = std::fs::File::create(dir.join("result.txt")).unwrap();
                writeln!(f, "bits={bits}\nseed={seed}\ni={i}\nk={k}\nt=0x{t:x}\nv=0x{v:x}").unwrap();
                std::fs::write(&state_path, format!("{}\n", last + 1)).unwrap();
                logln!("elapsed {:?}", t_start.elapsed());
                return;
            }
            start = last + 1;
            std::fs::write(&state_path, format!("{start}\n")).unwrap();
            logln!(
                "progress i={start} tests={} primes_p={} elapsed={:.0}s",
                tested.load(Ordering::Relaxed),
                primes_found.load(Ordering::Relaxed),
                t_start.elapsed().as_secs_f64()
            );
        }
        seg0 += SEG;
        start = start.max(seg0);
    }
}
