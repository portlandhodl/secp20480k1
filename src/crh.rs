//! CRH: a collision-resistant hash built from the curve itself (Pedersen /
//! Chaum–van Heijst–Pfitzmann style), so that its collision resistance reduces to the
//! discrete-log problem on the same curve.
//!
//! Construction (all byte strings big-endian):
//! * K = 4 generators G_1..G_4, G_i = derive_generator("<curve name> CRH G<i>").
//! * Chunk length C = floor((bitlen(n) - 2) / 8) bytes, so every chunk value c < 2^(8C) < n/2.
//! * State length S = plen + 1 bytes (a compressed point; all-zero = IV / point at infinity).
//! * Block length B = K*C - S bytes.
//! * Padding: M || 0x80 || 0x00* || be64(8*len(M)), to a multiple of B.
//! * Compression: f(h, m) = Σ [c_i] G_i where c_1..c_K are the K chunks of (h || m).
//! * Output: the final point P (2561-byte compressed encoding); the ECDSA representative
//!   is e = x(P) mod n.
//!
//! Reference implementation: variable-time, slow, not for protecting secrets.

use crate::curve::{Affine, Curve};
use crate::params;
use rayon::prelude::*;
use rug::Integer;
use rug::integer::Order;

pub const K: usize = 4;
pub const NONCE_TAG: &[u8] = b"secpk1-ecdsa-crh-nonce";

pub struct Crh {
    pub gens: Vec<Affine>,
    pub chunk: usize,
    pub state_len: usize,
    pub block: usize,
}

impl Crh {
    pub fn tag(c: &Curve, i: usize) -> String {
        format!("{} CRH G{}", c.name, i + 1)
    }

    pub fn new(c: &Curve) -> Self {
        let gens: Vec<Affine> = (0..K).into_par_iter().map(|i| params::derive_generator(c, &Self::tag(c, i))).collect();
        let g = c.g();
        for (i, a) in gens.iter().enumerate() {
            assert!(c.is_on_curve(a), "G_{} not on curve", i + 1);
            assert!(a.x != g.x, "G_{} = ±G", i + 1);
            for b in &gens[..i] {
                assert!(a.x != b.x, "generators collide (±)");
            }
        }
        let chunk = (c.n.significant_bits() as usize - 2) / 8;
        let state_len = c.plen + 1;
        assert!(K * chunk > state_len + 9, "block too small");
        Crh { gens, chunk, state_len, block: K * chunk - state_len }
    }

    /// One compression: Σ [c_i] G_i over the K chunks of state || block. None = point at infinity.
    pub fn compress(&self, c: &Curve, state: &[u8], block: &[u8]) -> Option<Affine> {
        assert_eq!(state.len(), self.state_len);
        assert_eq!(block.len(), self.block);
        let mut buf = Vec::with_capacity(K * self.chunk);
        buf.extend_from_slice(state);
        buf.extend_from_slice(block);
        let terms: Vec<(Integer, Affine)> = buf
            .chunks(self.chunk)
            .zip(&self.gens)
            .map(|(ch, g)| (Integer::from_digits(ch, Order::Msf), g.clone()))
            .collect();
        c.to_affine(&c.msm(&terms))
    }

    pub fn encode_state(&self, c: &Curve, p: &Option<Affine>) -> Vec<u8> {
        match p {
            Some(a) => c.encode_compressed(a),
            None => vec![0u8; self.state_len],
        }
    }

    pub fn pad(&self, msg: &[u8]) -> Vec<u8> {
        let mut m = msg.to_vec();
        m.push(0x80);
        while (m.len() + 8) % self.block != 0 {
            m.push(0);
        }
        m.extend_from_slice(&((msg.len() as u64) * 8).to_be_bytes());
        m
    }

    /// Final point of the chain (None only if some compression hit O, i.e. a DL relation was found).
    pub fn digest_point(&self, c: &Curve, msg: &[u8]) -> Option<Affine> {
        let mut state = vec![0u8; self.state_len]; // IV
        let mut out = None;
        for blk in self.pad(msg).chunks(self.block) {
            out = self.compress(c, &state, blk);
            state = self.encode_state(c, &out);
        }
        out
    }

    /// The hash value: the compressed encoding of the final point (plen + 1 bytes).
    pub fn hash(&self, c: &Curve, msg: &[u8]) -> Vec<u8> {
        self.encode_state(c, &self.digest_point(c, msg))
    }

    /// ECDSA message representative: e = x(P) mod n (0 if P = O).
    pub fn representative(&self, c: &Curve, msg: &[u8]) -> Integer {
        match self.digest_point(c, msg) {
            Some(p) => Integer::from(&p.x % &c.n),
            None => Integer::new(),
        }
    }

    pub fn sign(&self, c: &Curve, d: &Integer, msg: &[u8]) -> (Integer, Integer) {
        c.sign_e(d, &self.representative(c, msg), NONCE_TAG)
    }

    pub fn verify(&self, c: &Curve, q: &Affine, msg: &[u8], r: &Integer, s: &Integer) -> bool {
        c.verify_e(q, &self.representative(c, msg), r, s)
    }
}
