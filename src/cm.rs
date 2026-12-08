//! CM parametrisation for j = 0 curves  y^2 = x^3 + b  over F_p, p ≡ 1 (mod 3).
//!
//! Write 4p = t^2 + 3v^2 (t ≡ v mod 2). The six curves y^2 = x^3 + b (b ranging over
//! F_p^* / (F_p^*)^6) have orders N = p + 1 - T with T ∈ {±t, ±(t+3v)/2, ±(t-3v)/2}.
//! Every one of these can be written as 4N = (t+δ)^2 + 3(v+ε)^2 with (δ,ε) from `SHIFTS`.

use rug::Integer;
use sha2::{Digest, Sha256};

/// (δ, ε) for the six group orders: 4N = (t+δ)^2 + 3(v+ε)^2.
/// Index 0 ⇔ T = +t (N = p+1-t), 1 ⇔ T = -t (quadratic twist), 2..5 the sextic twists.
pub const SHIFTS: [(i64, i64); 6] = [(-2, 0), (2, 0), (-1, -1), (1, 1), (-1, 1), (1, -1)];

pub fn norm(t: &Integer, v: &Integer) -> Integer {
    // (t^2 + 3 v^2) / 4
    let n = Integer::from(t * t) + Integer::from(v * v) * 3u32;
    debug_assert!(n.is_divisible_u(4));
    n >> 2
}

pub fn order(t: &Integer, v: &Integer, k: usize) -> Integer {
    let (d, e) = SHIFTS[k];
    norm(&Integer::from(t + d), &Integer::from(v + e))
}

/// Deterministic expansion of a seed string into `bits` bits: SHA-256(seed || be32(counter)) blocks.
pub fn expand(seed: &str, bits: u32) -> Integer {
    let mut bytes = Vec::new();
    let mut ctr: u32 = 0;
    while (bytes.len() as u32) * 8 < bits {
        let mut h = Sha256::new();
        h.update(seed.as_bytes());
        h.update(ctr.to_be_bytes());
        bytes.extend_from_slice(&h.finalize());
        ctr += 1;
    }
    let x = Integer::from_digits(&bytes, rug::integer::Order::Msf);
    x >> ((bytes.len() as u32) * 8 - bits)
}

/// v: `vbits`-bit integer from the seed, top bit set, v ≡ 1 (mod 8).
pub fn derive_v(seed: &str, vbits: u32) -> Integer {
    let mut v = expand(seed, vbits);
    v.set_bit(vbits - 1, true);
    v.set_bit(0, true);
    v.set_bit(1, false);
    v.set_bit(2, false);
    v
}

/// Largest odd t with (t^2 + 3 v^2)/4 < 2^bits.
pub fn derive_t0(v: &Integer, bits: u32) -> Integer {
    let bound = (Integer::from(1) << (bits + 2)) - 1u32 - Integer::from(v * v) * 3u32;
    let mut t = bound.sqrt();
    if t.is_even() {
        t -= 1;
    }
    t
}

/// Cornacchia for 4p = t^2 + 3 v^2 (p prime, p ≡ 1 mod 3). Returns (t, v) with t, v > 0.
pub fn cornacchia4(p: &Integer) -> (Integer, Integer) {
    // r = sqrt(-3) mod p with r ≡ p (mod 2) so that the reduction lands on 4p.
    let m3 = Integer::from(p - 3u32);
    let mut r = sqrt_mod(&m3, p).expect("-3 must be a QR mod p");
    if r.is_odd() != p.is_odd() {
        r = Integer::from(p - &r);
    }
    let mut a = Integer::from(p) * 2u32;
    let mut b = r;
    let lim = Integer::from(p * 4u32).sqrt();
    while b > lim {
        let rem = Integer::from(&a % &b);
        a = b;
        b = rem;
    }
    let rest = Integer::from(p * 4u32) - Integer::from(&b * &b);
    assert!(rest.is_divisible_u(3));
    let v2: Integer = rest / 3u32;
    let v = v2.clone().sqrt();
    assert_eq!(Integer::from(&v * &v), v2, "cornacchia failed");
    (b, v)
}

/// Tonelli–Shanks square root mod an odd prime.
pub fn sqrt_mod(a: &Integer, p: &Integer) -> Option<Integer> {
    let a = Integer::from(a.modulo_ref(p));
    if a == 0 {
        return Some(a);
    }
    if a.legendre(p) != 1 {
        return None;
    }
    let pm1 = Integer::from(p - 1u32);
    let s = pm1.find_one(0).unwrap();
    let q = Integer::from(&pm1 >> s);
    let mut z = Integer::from(2);
    while z.legendre(p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = z.pow_mod(&q, p).unwrap();
    let mut t = a.clone().pow_mod(&q, p).unwrap();
    let e = Integer::from(&q + 1u32) >> 1u32;
    let mut r = a.pow_mod(&e, p).unwrap();
    while t != 1 {
        let mut i = 0;
        let mut tt = t.clone();
        while tt != 1 {
            tt = tt.square() % p;
            i += 1;
        }
        let b = c.pow_mod(&(Integer::from(1) << (m - i - 1)), p).unwrap();
        r = r * &b % p;
        c = Integer::from(&b * &b) % p;
        t = t * &c % p;
        m = i;
    }
    Some(r)
}
