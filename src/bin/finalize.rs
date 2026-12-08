//! finalize <result.txt> <name> <out_params.txt>
//! From the search result (t, v, k) derive and verify the full domain parameters.

use rug::Integer;
use rug::integer::IsPrime;
use secp20480k1::{cm, curve::Curve, params};
use sha2::{Digest, Sha256};
use std::io::Write;
use std::time::Instant;

fn fp(x: &Integer) -> String {
    hex::encode(&Sha256::digest(secp20480k1::curve::be_bytes(x))[..])
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let res = std::fs::read_to_string(&a[1]).unwrap();
    let name = &a[2];
    let get = |k: &str| res.lines().find_map(|l| l.strip_prefix(&format!("{k}="))).unwrap().to_string();
    let hx = |s: String| Integer::from_str_radix(s.trim_start_matches("0x"), 16).unwrap();
    let t = hx(get("t"));
    let v = hx(get("v"));
    let k: usize = get("k").parse().unwrap();
    let seed = get("seed");
    let mut report = String::new();
    macro_rules! rep { ($($x:tt)*) => {{ let s = format!($($x)*); println!("{s}"); report.push_str(&s); report.push('\n'); }} }

    let p = cm::norm(&t, &v);
    let n = cm::order(&t, &v, k);
    let tr = Integer::from(&p + 1u32) - &n; // Frobenius trace of the chosen curve
    rep!("p bits = {}, n bits = {}, trace bits = {}", p.significant_bits(), n.significant_bits(), tr.significant_bits());
    rep!("p mod 4 = {}, p mod 3 = {}", p.mod_u(4), p.mod_u(3));
    assert_eq!(p.mod_u(4), 3);
    assert_eq!(p.mod_u(3), 1);

    let ts = Instant::now();
    let reps = 50; // GMP: BPSW + (reps - 24) = 26 Miller–Rabin rounds with random bases
    let pp = p.is_probably_prime(reps);
    let np = n.is_probably_prime(reps);
    rep!("primality (BPSW + 26 random-base Miller-Rabin): p {:?}, n {:?} [{:?}]", pp, np, ts.elapsed());
    assert!(pp != IsPrime::No && np != IsPrime::No);
    assert!(Integer::from(&tr * &tr) <= Integer::from(&p * 4u32), "Hasse bound");

    let ts = Instant::now();
    let b = params::select_b(&p, &n, 64).expect("no b ≤ 64");
    rep!("b = {b} (smallest b ≥ 1 with #E = n) [{:?}]", ts.elapsed());

    let ts = Instant::now();
    let mut c = Curve::new(name, p.clone(), Integer::from(b), n.clone(), Integer::new(), Integer::new());
    let g = params::derive_generator(&c, &format!("{name} generator"));
    c.gx = g.x.clone();
    c.gy = g.y.clone();
    assert!(c.is_on_curve(&g));
    assert_eq!(c.mul(&n, &g).z, 0, "n*G != O");
    rep!("G derived and n*G = O verified [{:?}]", ts.elapsed());

    let ts = Instant::now();
    let kmax = 20000;
    let ed = params::embedding_degree(&p, &n, kmax);
    rep!("embedding degree > {kmax}: {} [{:?}]", ed.is_none(), ts.elapsed());
    assert!(ed.is_none());
    assert_ne!(n, p, "anomalous");
    rep!("anomalous (n = p): false; trace t != 1: {}", tr != 1);

    let twist = Integer::from(&p * 2u32) + 2u32 - &n;
    let (tf, tc) = params::trial_factor(&twist, 1 << 20);
    rep!("quadratic twist order: small factors (< 2^20) = {:?}, remaining cofactor {} bits", tf, tc.significant_bits());

    let ts = Instant::now();
    let (beta, lambda) = params::glv(&c);
    rep!("GLV: beta (order 3 in F_p), lambda (order 3 mod n) verified, lambda*G = (beta*Gx, Gy) [{:?}]", ts.elapsed());

    let mut f = std::fs::File::create(&a[3]).unwrap();
    writeln!(f, "name={name}\nseed={seed}\nsearch_index={}\ncm_order_index={k}", get("i")).unwrap();
    for (key, val) in [("p", &p), ("a", &Integer::new()), ("b", &Integer::from(b)), ("n", &n), ("h", &Integer::from(1)), ("gx", &c.gx), ("gy", &c.gy), ("t_cm", &t), ("v_cm", &v), ("trace", &tr), ("beta", &beta), ("lambda", &lambda)] {
        writeln!(f, "{key}=0x{val:x}").unwrap();
    }
    rep!("");
    for (key, val) in [("p", &p), ("n", &n), ("gx", &c.gx), ("gy", &c.gy), ("beta", &beta), ("lambda", &lambda)] {
        let h = format!("{val:x}");
        rep!("{key}: {} bits, 0x{}…{}, sha256(be bytes) = {}", val.significant_bits(), &h[..16], &h[h.len() - 16..], fp(val));
    }
    std::fs::write(format!("{}.report.txt", &a[3]), report).unwrap();
}
