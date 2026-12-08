//! Tests and test vectors for the curve-based hash (CRH) and ECDSA-CRH.
//! Usage: crh_kat [params-file ...]   (secp256k1 is always included)
use rug::Integer;
use secp20480k1::{crh::Crh, curve::{Curve, Glv}, params};
use sha2::{Digest, Sha256};

fn main() {
    let mut curves = vec![{
        let mut c = Curve::secp256k1();
        let (beta, lambda) = params::glv(&c);
        c.glv = Some(Glv::new(beta, lambda, &c.n));
        c
    }];
    curves.extend(std::env::args().skip(1).map(|f| Curve::from_params_file(&f)));
    let mut rs = rug::rand::RandState::new();
    for c in &curves {
        let t0 = std::time::Instant::now();
        let h = Crh::new(c);
        println!("== {} : C={} S={} B={} bytes; generators derived in {:.2?}", c.name, h.chunk, h.state_len, h.block, t0.elapsed());
        for (i, g) in h.gens.iter().enumerate() {
            println!("   G{} = (0x{}…, parity {})", i + 1, &format!("{:x}", g.x)[..16], g.y.is_odd() as u8);
        }
        // 1. every chunk value is < n/2
        assert!(Integer::from(1) << (8 * h.chunk as u32 + 1) <= c.n, "chunk bound");
        // 2. compression = Σ c_i G_i computed independently (plain wNAF, one term at a time)
        let plain = c.without_glv();
        let state = c.encode_compressed(&c.to_affine(&c.mul(&Integer::from(Integer::random_below_ref(&c.n, &mut rs)), &c.g())).unwrap());
        let block: Vec<u8> = (0..h.block).map(|i| (i * 131 + 7) as u8).collect();
        let mut buf = state.clone();
        buf.extend_from_slice(&block);
        let mut acc = Curve::inf();
        for (ch, g) in buf.chunks(h.chunk).zip(&h.gens) {
            let k = Integer::from_digits(ch, rug::integer::Order::Msf);
            assert!(k < Integer::from(&c.n >> 1u32));
            acc = plain.add(&acc, &plain.mul(&k, g));
        }
        assert_eq!(h.compress(c, &state, &block), plain.to_affine(&acc), "compress != Σ c_i G_i");
        // 3. padding boundaries: correct length, all digests distinct, deterministic
        let b = h.block;
        let lens = [0, 1, b - 9, b - 8, b - 1, b, b + 1];
        let mut seen = std::collections::HashSet::new();
        for &l in &lens {
            let m = vec![0u8; l];
            let p = h.pad(&m);
            assert_eq!(p.len() % b, 0);
            assert_eq!(p.len() / b, (l + 9).div_ceil(b));
            assert!(seen.insert(h.hash(c, &m)), "digest collision at len {l}");
        }
        assert_eq!(h.hash(c, b"abc"), h.hash(c, b"abc"));
        // 4. ECDSA-CRH round trip; SHA-512 ECDSA signatures are not accepted and vice versa
        let (d, q) = c.keygen();
        let (r, s) = h.sign(c, &d, b"hello");
        assert!(h.verify(c, &q, b"hello", &r, &s));
        assert!(!h.verify(c, &q, b"hellp", &r, &s));
        assert!(!c.verify(&q, b"hello", &r, &s));
        let (r2, s2) = c.sign(&d, b"hello");
        assert!(!h.verify(c, &q, b"hello", &r2, &s2));
        // 5. test vectors
        for m in [&b""[..], b"abc"] {
            let dg = h.hash(c, m);
            let hx = hex::encode(&dg);
            println!("   CRH({:?}) = {}…{} ({} bytes), SHA-256 = {}", String::from_utf8_lossy(m), &hx[..16], &hx[hx.len() - 16..], dg.len(), hex::encode(Sha256::digest(&dg)));
        }
        if c.name == "secp256k1" {
            // pinned regression vectors (SHA-256 of the 33-byte CRH output)
            assert_eq!(hex::encode(Sha256::digest(h.hash(c, b""))), "85277d0d810008d06f3b2afce45a222d0c3e84fd0627def0cb02a0ed9501ba98");
            assert_eq!(hex::encode(Sha256::digest(h.hash(c, b"abc"))), "df545c5b25bb2b35cb244bd16c043a6b85e4a2fdbb9a2bdd3422abfadc54b551");
        }
        println!("   ok ({:.2?})", t0.elapsed());
    }
    println!("CRH tests ok");
}
