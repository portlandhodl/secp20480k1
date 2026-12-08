//! Generic short-Weierstrass arithmetic for  y^2 = x^3 + b  (a = 0) over a prime field,
//! backed by GMP via `rug`. Jacobian coordinates, wNAF scalar multiplication.
//!
//! This is a REFERENCE implementation for specification and benchmarking: it is
//! variable-time and must not be used to protect real secrets.

use rug::Integer;
use rug::integer::Order;
use sha2::{Digest, Sha512};

#[derive(Clone, Debug)]
pub struct Curve {
    pub name: String,
    pub p: Integer,
    pub b: Integer,
    pub n: Integer,
    pub gx: Integer,
    pub gy: Integer,
    pub plen: usize, // field element length in bytes
    pub glv: Option<Glv>,
}

/// GLV data: φ(x,y) = (βx, y) = [λ](x,y), and a reduced basis {(a1,b1),(a2,b2)} of
/// the lattice {(x,y) : x + yλ ≡ 0 mod n}.
#[derive(Clone, Debug)]
pub struct Glv {
    pub beta: Integer,
    pub lambda: Integer,
    pub a1: Integer,
    pub b1: Integer,
    pub a2: Integer,
    pub b2: Integer,
}

impl Glv {
    pub fn new(beta: Integer, lambda: Integer, n: &Integer) -> Self {
        // extended Euclid on (n, λ): r_i = s_i n + t_i λ; stop around sqrt(n)
        let sq = n.clone().sqrt();
        let (mut r0, mut r1) = (n.clone(), lambda.clone());
        let (mut t0, mut t1) = (Integer::new(), Integer::from(1));
        while r1 >= sq {
            let q = Integer::from(&r0 / &r1);
            let r2 = Integer::from(&r0 - Integer::from(&q * &r1));
            let t2 = Integer::from(&t0 - Integer::from(&q * &t1));
            r0 = std::mem::replace(&mut r1, r2);
            t0 = std::mem::replace(&mut t1, t2);
        }
        // now r0 >= sqrt(n) > r1 ; (r1, -t1) is v1; v2 = shorter of (r0,-t0) and (r2,-t2)
        let a1 = r1.clone();
        let b1 = Integer::from(-&t1);
        let q = Integer::from(&r0 / &r1);
        let r2 = Integer::from(&r0 - Integer::from(&q * &r1));
        let t2 = Integer::from(&t0 - Integer::from(&q * &t1));
        let l0 = Integer::from(&r0 * &r0) + Integer::from(&t0 * &t0);
        let l2 = Integer::from(&r2 * &r2) + Integer::from(&t2 * &t2);
        let (a2, b2) = if l0 <= l2 { (r0, Integer::from(-&t0)) } else { (r2, Integer::from(-&t2)) };
        Glv { beta, lambda, a1, b1, a2, b2 }
    }

    /// k ≡ k1 + k2·λ (mod n) with |k1|, |k2| ≈ sqrt(n).
    pub fn split(&self, k: &Integer, n: &Integer) -> (Integer, Integer) {
        let div_round = |x: Integer| -> Integer {
            let (q, _) = x.div_rem_round(n.clone());
            q
        };
        let c1 = div_round(Integer::from(&self.b2 * k));
        let c2 = div_round(Integer::from(-Integer::from(&self.b1 * k)));
        let k1 = Integer::from(k - Integer::from(&c1 * &self.a1)) - Integer::from(&c2 * &self.a2);
        let k2 = Integer::from(-Integer::from(&c1 * &self.b1)) - Integer::from(&c2 * &self.b2);
        (k1, k2)
    }
}

/// Jacobian point (X : Y : Z), x = X/Z^2, y = Y/Z^3. Z = 0 is the point at infinity.
#[derive(Clone, Debug, PartialEq)]
pub struct Jac {
    pub x: Integer,
    pub y: Integer,
    pub z: Integer,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Affine {
    pub x: Integer,
    pub y: Integer,
}

impl Curve {
    pub fn new(name: &str, p: Integer, b: Integer, n: Integer, gx: Integer, gy: Integer) -> Self {
        let plen = (p.significant_bits() as usize).div_ceil(8);
        Curve { name: name.into(), p, b, n, gx, gy, plen, glv: None }
    }

    pub fn secp256k1() -> Self {
        let h = |s: &str| Integer::from_str_radix(s, 16).unwrap();
        Curve::new(
            "secp256k1",
            h("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F"),
            Integer::from(7),
            h("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141"),
            h("79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798"),
            h("483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8"),
        )
    }

    /// Load `key=0xhex` lines (as written by the `finalize` binary).
    pub fn from_params_file(path: &str) -> Self {
        let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let get = |k: &str| -> Integer {
            let line = text.lines().find(|l| l.starts_with(&format!("{k}="))).unwrap_or_else(|| panic!("missing {k}"));
            let v = line.split_once('=').unwrap().1.trim();
            Integer::from_str_radix(v.trim_start_matches("0x"), 16).unwrap()
        };
        let name = text.lines().find_map(|l| l.strip_prefix("name=")).unwrap_or("curve").to_string();
        let mut c = Curve::new(&name, get("p"), get("b"), get("n"), get("gx"), get("gy"));
        if text.contains("\nbeta=") {
            c.glv = Some(Glv::new(get("beta"), get("lambda"), &c.n));
        }
        c
    }

    pub fn without_glv(&self) -> Self {
        Curve { glv: None, ..self.clone() }
    }

    // ---------- field ----------
    #[inline]
    pub fn fmul(&self, a: &Integer, b: &Integer) -> Integer {
        let mut r = Integer::from(a * b);
        r %= &self.p;
        r
    }
    #[inline]
    pub fn fsqr(&self, a: &Integer) -> Integer {
        let mut r = Integer::from(a.square_ref());
        r %= &self.p;
        r
    }
    #[inline]
    fn fred(&self, mut a: Integer) -> Integer {
        if a.is_negative() {
            a += &self.p;
            if a.is_negative() {
                a = a.modulo(&self.p);
            }
        } else if a >= self.p {
            a -= &self.p;
            if a >= self.p {
                a %= &self.p;
            }
        }
        a
    }
    pub fn finv(&self, a: &Integer) -> Integer {
        Integer::from(a.invert_ref(&self.p).expect("inverse of zero"))
    }
    /// sqrt for p ≡ 3 (mod 4): a^((p+1)/4). Returns None if a is a non-residue.
    pub fn fsqrt(&self, a: &Integer) -> Option<Integer> {
        let e = Integer::from(&self.p + 1u32) >> 2u32;
        let r = Integer::from(a.pow_mod_ref(&e, &self.p).unwrap());
        if self.fsqr(&r) == Integer::from(a.modulo_ref(&self.p)) { Some(r) } else { None }
    }

    pub fn rhs(&self, x: &Integer) -> Integer {
        self.fred(self.fmul(&self.fsqr(x), x) + &self.b)
    }

    pub fn is_on_curve(&self, p: &Affine) -> bool {
        p.x >= 0 && p.x < self.p && p.y >= 0 && p.y < self.p && self.fsqr(&p.y) == self.rhs(&p.x)
    }

    pub fn g(&self) -> Affine {
        Affine { x: self.gx.clone(), y: self.gy.clone() }
    }

    // ---------- group ----------
    pub fn inf() -> Jac {
        Jac { x: Integer::from(1), y: Integer::from(1), z: Integer::new() }
    }
    pub fn to_jac(a: &Affine) -> Jac {
        Jac { x: a.x.clone(), y: a.y.clone(), z: Integer::from(1) }
    }
    pub fn to_affine(&self, j: &Jac) -> Option<Affine> {
        if j.z == 0 {
            return None;
        }
        let zi = self.finv(&j.z);
        let zi2 = self.fsqr(&zi);
        let zi3 = self.fmul(&zi2, &zi);
        Some(Affine { x: self.fmul(&j.x, &zi2), y: self.fmul(&j.y, &zi3) })
    }

    /// dbl-2009-l (a = 0): 2M + 5S.
    pub fn dbl(&self, p: &Jac) -> Jac {
        if p.z == 0 || p.y == 0 {
            return Self::inf();
        }
        let a = self.fsqr(&p.x);
        let b = self.fsqr(&p.y);
        let c = self.fsqr(&b);
        let xb = self.fred(Integer::from(&p.x + &b));
        let d = self.fred((self.fsqr(&xb) - &a - &c) * 2u32 % &self.p);
        let e = self.fred(Integer::from(&a * 3u32));
        let f = self.fsqr(&e);
        let x3 = self.fred((f - Integer::from(&d * 2u32)) % &self.p);
        let y3 = self.fred((self.fmul(&e, &self.fred(Integer::from(&d - &x3))) - Integer::from(&c * 8u32)) % &self.p);
        let z3 = self.fred(self.fmul(&p.y, &p.z) * 2u32 % &self.p);
        Jac { x: x3, y: y3, z: z3 }
    }

    /// Mixed addition Jacobian + affine (madd-2007-bl): 7M + 4S.
    pub fn add_mixed(&self, p: &Jac, q: &Affine) -> Jac {
        if p.z == 0 {
            return Self::to_jac(q);
        }
        let z1z1 = self.fsqr(&p.z);
        let u2 = self.fmul(&q.x, &z1z1);
        let s2 = self.fmul(&self.fmul(&q.y, &p.z), &z1z1);
        let h = self.fred(u2 - &p.x);
        let rr = self.fred(s2 - &p.y);
        if h == 0 {
            return if rr == 0 { self.dbl(p) } else { Self::inf() };
        }
        let hh = self.fsqr(&h);
        let i = self.fred(Integer::from(&hh * 4u32) % &self.p);
        let j = self.fmul(&h, &i);
        let r = self.fred(Integer::from(&rr * 2u32));
        let v = self.fmul(&p.x, &i);
        let x3 = self.fred((self.fsqr(&r) - &j - Integer::from(&v * 2u32)) % &self.p);
        let y3 = self.fred((self.fmul(&r, &self.fred(v - &x3)) - self.fmul(&p.y, &j) * 2u32) % &self.p);
        let zh = self.fred(Integer::from(&p.z + &h));
        let z3 = self.fred((self.fsqr(&zh) - z1z1 - hh) % &self.p);
        Jac { x: x3, y: y3, z: z3 }
    }

    /// Full Jacobian addition (add-2007-bl): 11M + 5S.
    pub fn add(&self, p: &Jac, q: &Jac) -> Jac {
        if p.z == 0 {
            return q.clone();
        }
        if q.z == 0 {
            return p.clone();
        }
        let z1z1 = self.fsqr(&p.z);
        let z2z2 = self.fsqr(&q.z);
        let u1 = self.fmul(&p.x, &z2z2);
        let u2 = self.fmul(&q.x, &z1z1);
        let s1 = self.fmul(&self.fmul(&p.y, &q.z), &z2z2);
        let s2 = self.fmul(&self.fmul(&q.y, &p.z), &z1z1);
        let h = self.fred(u2 - &u1);
        let rr = self.fred(s2 - &s1);
        if h == 0 {
            return if rr == 0 { self.dbl(p) } else { Self::inf() };
        }
        let i = self.fsqr(&self.fred(Integer::from(&h * 2u32)));
        let j = self.fmul(&h, &i);
        let r = self.fred(Integer::from(&rr * 2u32));
        let v = self.fmul(&u1, &i);
        let x3 = self.fred((self.fsqr(&r) - &j - Integer::from(&v * 2u32)) % &self.p);
        let y3 = self.fred((self.fmul(&r, &self.fred(v - &x3)) - self.fmul(&s1, &j) * 2u32) % &self.p);
        let zz = self.fred(Integer::from(&p.z + &q.z));
        let z3 = self.fmul(&self.fred((self.fsqr(&zz) - z1z1 - z2z2) % &self.p), &h);
        Jac { x: x3, y: y3, z: z3 }
    }

    pub fn neg(&self, a: &Affine) -> Affine {
        Affine { x: a.x.clone(), y: self.fred(Integer::from(&self.p - &a.y)) }
    }

    /// Odd multiples P, 3P, ..., (2^(w-1)-1)P in affine form (Montgomery batch inversion).
    fn odd_multiples(&self, p: &Affine, w: u32) -> Vec<Affine> {
        let cnt = 1usize << (w - 2);
        let p2 = self.dbl(&Self::to_jac(p));
        let p2a = self.to_affine(&p2).unwrap();
        let mut jac = vec![Self::to_jac(p)];
        for i in 1..cnt {
            let nxt = self.add_mixed(&jac[i - 1], &p2a);
            jac.push(nxt);
        }
        // batch-invert the Z's
        let mut pref = Vec::with_capacity(cnt);
        let mut acc = Integer::from(1);
        for j in &jac {
            pref.push(acc.clone());
            acc = self.fmul(&acc, &j.z);
        }
        let mut inv = self.finv(&acc);
        let mut out = vec![Affine { x: Integer::new(), y: Integer::new() }; cnt];
        for i in (0..cnt).rev() {
            let zi = self.fmul(&inv, &pref[i]);
            inv = self.fmul(&inv, &jac[i].z);
            let zi2 = self.fsqr(&zi);
            out[i] = Affine { x: self.fmul(&jac[i].x, &zi2), y: self.fmul(&jac[i].y, &self.fmul(&zi2, &zi)) };
        }
        out
    }

    /// Variable-time scalar multiplication (GLV + wNAF when available, else wNAF).
    pub fn mul(&self, k: &Integer, p: &Affine) -> Jac {
        self.multi(&self.expand_glv(&[(k.clone(), p.clone())]))
    }

    /// k1*P1 + k2*P2 (Shamir/interleaved, GLV-split when available).
    pub fn mul2(&self, k1: &Integer, p1: &Affine, k2: &Integer, p2: &Affine) -> Jac {
        self.multi(&self.expand_glv(&[(k1.clone(), p1.clone()), (k2.clone(), p2.clone())]))
    }

    /// Σ k_i P_i for arbitrary non-negative scalars, GLV-split when available.
    pub fn msm(&self, terms: &[(Integer, Affine)]) -> Jac {
        self.multi(&self.expand_glv(terms))
    }

    fn expand_glv(&self, terms: &[(Integer, Affine)]) -> Vec<(Integer, Affine)> {
        let Some(g) = &self.glv else { return terms.to_vec() };
        let mut out = vec![];
        for (k, p) in terms {
            let (k1, k2) = g.split(&Integer::from(k % &self.n), &self.n);
            let phi = Affine { x: self.fmul(&g.beta, &p.x), y: p.y.clone() };
            for (kk, pp) in [(k1, p.clone()), (k2, phi)] {
                if kk.is_negative() {
                    out.push((Integer::from(-&kk), self.neg(&pp)));
                } else {
                    out.push((kk, pp));
                }
            }
        }
        out
    }

    /// Σ k_i P_i via interleaved width-5 wNAF; scalars must be ≥ 0.
    pub fn multi(&self, terms: &[(Integer, Affine)]) -> Jac {
        const W: u32 = 5;
        let nafs: Vec<Vec<i32>> = terms.iter().map(|(k, _)| wnaf(k, W)).collect();
        let tabs: Vec<Vec<Affine>> = terms.iter().map(|(k, p)| if *k != 0 { self.odd_multiples(p, W) } else { vec![] }).collect();
        let len = nafs.iter().map(|n| n.len()).max().unwrap_or(0);
        let mut r = Self::inf();
        for i in (0..len).rev() {
            r = self.dbl(&r);
            for (naf, tab) in nafs.iter().zip(&tabs) {
                if let Some(&d) = naf.get(i) {
                    if d > 0 {
                        r = self.add_mixed(&r, &tab[(d as usize) >> 1]);
                    } else if d < 0 {
                        r = self.add_mixed(&r, &self.neg(&tab[((-d) as usize) >> 1]));
                    }
                }
            }
        }
        r
    }

    // ---------- encodings (SEC 1 style) ----------
    pub fn fe_bytes(&self, x: &Integer) -> Vec<u8> {
        let d = be_bytes(x);
        let mut out = vec![0u8; self.plen - d.len()];
        out.extend(d);
        out
    }
    pub fn encode_compressed(&self, a: &Affine) -> Vec<u8> {
        let mut v = vec![if a.y.is_odd() { 3 } else { 2 }];
        v.extend(self.fe_bytes(&a.x));
        v
    }
    pub fn decode_compressed(&self, b: &[u8]) -> Option<Affine> {
        if b.len() != 1 + self.plen || (b[0] != 2 && b[0] != 3) {
            return None;
        }
        let x = Integer::from_digits(&b[1..], Order::Msf);
        if x >= self.p {
            return None;
        }
        let mut y = self.fsqrt(&self.rhs(&x))?;
        if y.is_odd() != (b[0] == 3) {
            y = self.fred(Integer::from(&self.p - &y));
        }
        Some(Affine { x, y })
    }

    // ---------- schemes ----------
    /// Uniform scalar in [1, n-1] from `bytes` of entropy (≥ nlen + 16 bytes): (int mod (n-1)) + 1.
    pub fn scalar_from_bytes(&self, bytes: &[u8]) -> Integer {
        let x = Integer::from_digits(bytes, Order::Msf);
        Integer::from(x % Integer::from(&self.n - 1u32)) + 1u32
    }
    pub fn nlen(&self) -> usize {
        (self.n.significant_bits() as usize).div_ceil(8)
    }

    pub fn keygen(&self) -> (Integer, Affine) {
        let mut buf = vec![0u8; self.nlen() + 16];
        getrandom::fill(&mut buf).unwrap();
        let d = self.scalar_from_bytes(&buf);
        let q = self.to_affine(&self.mul(&d, &self.g())).unwrap();
        (d, q)
    }

    /// ECDH: validate Q, compute x(d*Q), output SHA-512(x).
    pub fn ecdh(&self, d: &Integer, q: &Affine) -> Option<[u8; 64]> {
        if !self.is_on_curve(q) {
            return None; // cofactor 1 ⇒ on-curve, non-infinity points have order n
        }
        let s = self.to_affine(&self.mul(d, q))?;
        Some(Sha512::digest(self.fe_bytes(&s.x)).into())
    }

    fn hash_msg(&self, msg: &[u8]) -> Integer {
        // SHA-512 output (512 bits) is shorter than n, so no truncation is needed
        // for the large curves; for curves with n shorter than 512 bits take the leftmost bits.
        let h = Sha512::digest(msg);
        let e = Integer::from_digits(&h[..], Order::Msf);
        let nb = self.n.significant_bits();
        if nb < 512 { e >> (512 - nb) } else { e }
    }

    /// Deterministic nonce: expand SHA-512(tag || ctr || d || H(m)) to nlen+16 bytes, reduce to [1, n-1].
    fn nonce(&self, tag: &[u8], d: &Integer, e: &Integer, attempt: u32) -> Integer {
        let need = self.nlen() + 16;
        let db = be_bytes(d);
        let eb = be_bytes(e);
        let mut out = Vec::with_capacity(need + 64);
        let mut ctr: u32 = 0;
        while out.len() < need {
            let mut h = Sha512::new();
            h.update(tag);
            h.update(attempt.to_be_bytes());
            h.update(ctr.to_be_bytes());
            h.update((db.len() as u32).to_be_bytes());
            h.update(&db);
            h.update(&eb);
            out.extend_from_slice(&h.finalize());
            ctr += 1;
        }
        out.truncate(need);
        self.scalar_from_bytes(&out)
    }

    pub fn sign(&self, d: &Integer, msg: &[u8]) -> (Integer, Integer) {
        self.sign_e(d, &self.hash_msg(msg), b"secpk1-ecdsa-nonce")
    }

    pub fn verify(&self, q: &Affine, msg: &[u8], r: &Integer, s: &Integer) -> bool {
        self.verify_e(q, &self.hash_msg(msg), r, s)
    }

    /// ECDSA over an already-computed message representative e (any non-negative integer;
    /// it is used mod n). `nonce_tag` domain-separates the deterministic nonce.
    pub fn sign_e(&self, d: &Integer, e: &Integer, nonce_tag: &[u8]) -> (Integer, Integer) {
        let e_in = e;
        let e = Integer::from(e % &self.n);
        for attempt in 0.. {
            let k = self.nonce(nonce_tag, d, e_in, attempt);
            let rp = self.to_affine(&self.mul(&k, &self.g())).unwrap();
            let r = Integer::from(&rp.x % &self.n);
            if r == 0 {
                continue;
            }
            let kinv = Integer::from(k.invert_ref(&self.n).unwrap());
            let mut s = (Integer::from(&r * d) + &e) % &self.n * kinv % &self.n;
            if s == 0 {
                continue;
            }
            let half = Integer::from(&self.n >> 1u32);
            if s > half {
                s = Integer::from(&self.n - &s); // low-s normalisation
            }
            return (r, s);
        }
        unreachable!()
    }

    pub fn verify_e(&self, q: &Affine, e: &Integer, r: &Integer, s: &Integer) -> bool {
        if *r <= 0 || *r >= self.n || *s <= 0 || *s >= self.n || !self.is_on_curve(q) {
            return false;
        }
        let e = Integer::from(e % &self.n);
        let w = Integer::from(s.invert_ref(&self.n).unwrap());
        let u1 = e * &w % &self.n;
        let u2 = Integer::from(r * &w) % &self.n;
        match self.to_affine(&self.mul2(&u1, &self.g(), &u2, q)) {
            Some(x) => Integer::from(&x.x % &self.n) == *r,
            None => false,
        }
    }
}

/// Width-w NAF digits, least significant first.
pub fn wnaf(k: &Integer, w: u32) -> Vec<i32> {
    let mut k = k.clone();
    let mut out = Vec::with_capacity(k.significant_bits() as usize + 1);
    let modw = 1i32 << w;
    while k > 0 {
        if k.is_odd() {
            let mut d = k.mod_u(modw as u32) as i32;
            if d >= modw / 2 {
                d -= modw;
            }
            k -= d;
            out.push(d);
        } else {
            out.push(0);
        }
        k >>= 1;
    }
    out
}

/// Minimal big-endian byte encoding.
pub fn be_bytes(x: &Integer) -> Vec<u8> {
    let mut v = vec![0u8; x.significant_digits::<u8>()];
    x.write_digits(&mut v, Order::Msf);
    v
}
