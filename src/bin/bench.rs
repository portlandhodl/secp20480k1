//! bench <params-file>... [--budget SECS]
//! Single-threaded timings of field ops, point ops and the schemes. Always includes
//! secp256k1 through the same generic code, plus the optimised `k256` crate as a reference.

use rug::Integer;
use rug::rand::RandState;
use secp20480k1::curve::{Curve, Jac};
use std::hint::black_box;
use std::time::{Duration, Instant};

fn time<F: FnMut()>(budget: Duration, min_iters: u32, mut f: F) -> (Duration, u32) {
    // median of individually-timed runs, until budget spent and min_iters reached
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
        if a == "--budget" {
            budget = Duration::from_secs_f64(it.next().unwrap().parse().unwrap());
        } else {
            files.push(a.clone());
        }
    }
    let mut curves = vec![{
        let mut c = Curve::secp256k1();
        let (beta, lambda) = secp20480k1::params::glv(&c);
        c.glv = Some(secp20480k1::curve::Glv::new(beta, lambda, &c.n));
        c
    }];
    curves.extend(files.iter().map(|f| Curve::from_params_file(f)));
    let mut rs = RandState::new();
    println!("curve,op,median_ns,iters");
    for c in &curves {
        let bits = c.p.significant_bits();
        // fewer minimum iterations for the huge curve's slow ops
        let slow_min = if bits > 8000 { 3 } else { 10 };
        let a = Integer::from(Integer::random_below_ref(&c.p, &mut rs));
        let b = Integer::from(Integer::random_below_ref(&c.p, &mut rs));
        let g = c.g();
        let gj = Curve::to_jac(&g);
        let p2 = c.dbl(&gj);
        let mut rows: Vec<(&str, (Duration, u32))> = vec![];
        rows.push(("field mul", time(budget, 100, || { black_box(c.fmul(black_box(&a), black_box(&b))); })));
        rows.push(("field sqr", time(budget, 100, || { black_box(c.fsqr(black_box(&a))); })));
        rows.push(("field inv", time(budget, 10, || { black_box(c.finv(black_box(&a))); })));
        rows.push(("field sqrt", time(budget, slow_min, || { black_box(c.fsqrt(black_box(&a))); })));
        rows.push(("point dbl (Jacobian)", time(budget, 100, || { black_box(c.dbl(black_box(&p2))); })));
        rows.push(("point add (mixed)", time(budget, 100, || { black_box(c.add_mixed(black_box(&p2), black_box(&g))); })));
        rows.push(("point add (Jacobian)", time(budget, 100, || { black_box(c.add(black_box(&p2), black_box(&gj))); })));
        let (d, q) = c.keygen();
        let (d2, q2) = c.keygen();
        let msg = b"benchmark message";
        let (r, s) = c.sign(&d, msg);
        assert!(c.verify(&q, msg, &r, &s), "{}: verify failed", c.name);
        assert_eq!(c.ecdh(&d, &q2), c.ecdh(&d2, &q), "{}: ECDH mismatch", c.name);
        let enc = c.encode_compressed(&q);
        assert_eq!(c.decode_compressed(&enc).as_ref(), Some(&q));
        rows.push(("decompress point", time(budget, slow_min, || { black_box(c.decode_compressed(black_box(&enc))); })));
        let plain = c.without_glv();
        if c.glv.is_some() {
            rows.push(("k*G, plain wNAF (no GLV)", time(budget, slow_min, || { black_box(plain.mul(black_box(&d), &g)); })));
            rows.push(("k*G, GLV + wNAF", time(budget, slow_min, || { black_box(c.mul(black_box(&d), &g)); })));
        }
        rows.push(("keygen (k*G)", time(budget, slow_min, || { black_box(c.keygen()); })));
        rows.push(("ECDH (validate + k*Q + SHA-512)", time(budget, slow_min, || { black_box(c.ecdh(&d, &q2)); })));
        rows.push(("ECDSA sign", time(budget, slow_min, || { black_box(c.sign(&d, msg)); })));
        rows.push(("ECDSA verify", time(budget, slow_min, || { assert!(c.verify(&q, msg, &r, &s)); })));
        for (op, (med, n)) in rows {
            println!("{},{},{},{}", c.name, op, med.as_nanos(), n);
            eprintln!("{:>14} {:<34} {:>12}  (n={n})", c.name, op, fmt(med));
        }
        let _: Jac = Curve::inf();
    }
    // optimised reference
    {
        use k256::ecdsa::{Signature, SigningKey, VerifyingKey, signature::Signer, signature::Verifier};
        let mut seed = [0u8; 32];
        getrandom::fill(&mut seed).unwrap();
        let sk = SigningKey::from_slice(&seed).unwrap();
        let vk = VerifyingKey::from(&sk);
        let msg = b"benchmark message";
        let sig: Signature = sk.sign(msg);
        let other = k256::SecretKey::from_slice(&seed).unwrap().public_key();
        let rows = [
            ("keygen (k*G)", time(budget, 100, || { let mut s=[0u8;32]; getrandom::fill(&mut s).unwrap(); black_box(VerifyingKey::from(&SigningKey::from_slice(&s).unwrap())); })),
            ("ECDH (validate + k*Q + SHA-512)", time(budget, 100, || { black_box(k256::ecdh::diffie_hellman(sk.as_nonzero_scalar(), other.as_affine())); })),
            ("ECDSA sign", time(budget, 100, || { let s: Signature = sk.sign(black_box(msg)); black_box(s); })),
            ("ECDSA verify", time(budget, 100, || { assert!(vk.verify(black_box(msg), &sig).is_ok()); })),
        ];
        for (op, (med, n)) in rows {
            println!("k256 (optimised),{op},{},{n}", med.as_nanos());
            eprintln!("{:>14} {:<34} {:>12}  (n={n})", "k256", op, fmt(med));
        }
    }
}
