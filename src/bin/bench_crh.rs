//! bench_crh <params-file>... [--budget SECS]
//! Single-threaded timings of the curve-based hash (CRH) and ECDSA-CRH, next to SHA-512 ECDSA.
//! Run with RAYON_NUM_THREADS=1 so the one-off generator derivation is single-threaded too.

use rug::Integer;
use secp20480k1::crh::Crh;
use secp20480k1::curve::{Curve, Glv};
use std::hint::black_box;
use std::time::{Duration, Instant};

fn time<F: FnMut()>(budget: Duration, min_iters: u32, mut f: F) -> (Duration, u32) {
    let mut samples = vec![];
    let start = Instant::now();
    while samples.len() < min_iters as usize || (start.elapsed() < budget && samples.len() < 100_000) {
        let t = Instant::now();
        f();
        samples.push(t.elapsed());
    }
    samples.sort();
    (samples[samples.len() / 2], samples.len() as u32)
}

fn fmt(d: Duration) -> String {
    let ns = d.as_nanos() as f64;
    if ns < 1e3 { format!("{ns:.0} ns") } else if ns < 1e6 { format!("{:.2} µs", ns / 1e3) } else if ns < 1e9 { format!("{:.2} ms", ns / 1e6) } else { format!("{:.2} s", ns / 1e9) }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut budget = Duration::from_secs(2);
    let mut files = vec![];
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == "--budget" { budget = Duration::from_secs_f64(it.next().unwrap().parse().unwrap()); } else { files.push(a.clone()); }
    }
    let mut curves = vec![{
        let mut c = Curve::secp256k1();
        let (beta, lambda) = secp20480k1::params::glv(&c);
        c.glv = Some(Glv::new(beta, lambda, &c.n));
        c
    }];
    curves.extend(files.iter().map(|f| Curve::from_params_file(f)));
    println!("curve,op,median_ns,iters");
    for c in &curves {
        let slow_min = if c.p.significant_bits() > 8000 { 3 } else { 10 };
        let t = Instant::now();
        let h = Crh::new(c);
        let setup = t.elapsed();
        let (d, q) = c.keygen();
        let msg = b"benchmark message";
        let (r, s) = h.sign(c, &d, msg);
        assert!(h.verify(c, &q, msg, &r, &s));
        let (r2, s2) = c.sign(&d, msg);
        let state = vec![0u8; h.state_len];
        let block: Vec<u8> = (0..h.block).map(|i| (i * 131 + 7) as u8).collect();
        let two_blocks = vec![0xabu8; h.block * 2];
        let mut rows: Vec<(String, (Duration, u32))> = vec![("CRH generator derivation (one-off)".into(), (setup, 1))];
        rows.push((format!("CRH compression ({} B block)", h.block), time(budget, slow_min, || { black_box(h.compress(c, &state, &block)); })));
        rows.push(("CRH hash, short message (1 block)".into(), time(budget, slow_min, || { black_box(h.hash(c, msg)); })));
        rows.push((format!("CRH hash, {} B (3 blocks)", two_blocks.len()), time(budget, slow_min.min(3), || { black_box(h.hash(c, &two_blocks)); })));
        rows.push(("ECDSA sign (SHA-512)".into(), time(budget, slow_min, || { black_box(c.sign(&d, msg)); })));
        rows.push(("ECDSA verify (SHA-512)".into(), time(budget, slow_min, || { assert!(c.verify(&q, msg, &r2, &s2)); })));
        rows.push(("ECDSA-CRH sign".into(), time(budget, slow_min, || { black_box(h.sign(c, &d, msg)); })));
        rows.push(("ECDSA-CRH verify".into(), time(budget, slow_min, || { assert!(h.verify(c, &q, msg, &r, &s)); })));
        let _ = Integer::new();
        for (op, (med, n)) in rows {
            println!("{},{},{},{}", c.name, op, med.as_nanos(), n);
            eprintln!("{:>18} {:<40} {:>10}  (n={n})", c.name, op, fmt(med));
        }
    }
}
