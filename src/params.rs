//! Turning (p, n) from the CM search into full domain parameters.

use crate::cm;
use crate::curve::{Affine, Curve};
use rayon::prelude::*;
use rug::Integer;

/// Smallest b ≥ 1 such that y^2 = x^3 + b over F_p has exactly n points.
/// Proof sketch: n is prime and lies in the Hasse interval, so if [n]P = O for some
/// P ≠ O then n | #E, and n is the only multiple of n in [p+1-2√p, p+1+2√p].
pub fn select_b(p: &Integer, n: &Integer, max_b: u32) -> Option<u32> {
    let found: Vec<u32> = (1..=max_b)
        .into_par_iter()
        .filter(|&b| {
            let c = Curve::new("tmp", p.clone(), Integer::from(b), n.clone(), Integer::new(), Integer::new());
            let pt = first_point(&c, &Integer::from(1));
            c.mul(n, &pt).z == 0
        })
        .collect();
    found.into_iter().min()
}

/// First point with x ≥ x0 (x incrementing), y the even square root.
pub fn first_point(c: &Curve, x0: &Integer) -> Affine {
    let mut x = Integer::from(x0 % &c.p);
    loop {
        if let Some(mut y) = c.fsqrt(&c.rhs(&x)) {
            if y.is_odd() {
                y = Integer::from(&c.p - &y);
            }
            return Affine { x, y };
        }
        x += 1;
        if x >= c.p {
            x = Integer::new();
        }
    }
}

/// Verifiably-derived generator: x0 = expand(tag, bits+128) mod p, then first point.
pub fn derive_generator(c: &Curve, tag: &str) -> Affine {
    let bits = c.p.significant_bits() + 128;
    let x0 = cm::expand(tag, bits) % &c.p;
    first_point(c, &x0)
}

/// Smallest k ≤ kmax with p^k ≡ 1 (mod n), if any.
pub fn embedding_degree(p: &Integer, n: &Integer, kmax: u32) -> Option<u32> {
    let pm = Integer::from(p % n);
    let mut acc = pm.clone();
    for k in 1..=kmax {
        if acc == 1 {
            return Some(k);
        }
        acc = acc * &pm % n;
    }
    None
}

/// Trial-divide by primes < bound; returns (small factors with multiplicity, remaining cofactor).
pub fn trial_factor(x: &Integer, bound: u32) -> (Vec<u32>, Integer) {
    let mut x = x.clone();
    let mut fs = vec![];
    let mut q = 2u32;
    while q < bound {
        while x.is_divisible_u(q) {
            x /= q;
            fs.push(q);
        }
        q += if q == 2 { 1 } else { 2 };
    }
    (fs, x)
}

/// GLV endomorphism: β of order 3 in F_p, λ of order 3 in Z_n, with λ·(x,y) = (βx, y).
pub fn glv(c: &Curve) -> (Integer, Integer) {
    let e = Integer::from(&c.p - 1u32) / 3u32;
    let mut g = Integer::from(2);
    let beta = loop {
        let b = Integer::from(g.pow_mod_ref(&e, &c.p).unwrap());
        if b != 1 {
            break b;
        }
        g += 1;
    };
    // λ: roots of λ^2 + λ + 1 ≡ 0 mod n:  λ = (-1 ± sqrt(-3)) / 2
    let s = cm::sqrt_mod(&Integer::from(&c.n - 3u32), &c.n).unwrap();
    let inv2 = Integer::from(&c.n + 1u32) >> 1u32;
    let l1 = (Integer::from(&s - 1u32) * &inv2).modulo(&c.n);
    let l2 = (Integer::from(&c.n - &s) - 1u32) * &inv2 % &c.n;
    let c = &c.without_glv();
    let g0 = c.g();
    let target = Affine { x: c.fmul(&beta, &g0.x), y: g0.y.clone() };
    for l in [l1, l2] {
        if c.to_affine(&c.mul(&l, &g0)).as_ref() == Some(&target) {
            return (beta, l);
        }
    }
    panic!("no matching λ for β");
}
