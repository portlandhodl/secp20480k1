//! Known-answer test: the CM/b-selection pipeline must recover secp256k1 (b = 7) from p and n.
use rug::Integer;
use secp20480k1::{cm, curve::Curve, params};

fn main() {
    let c = Curve::secp256k1();
    let (t, v) = cm::cornacchia4(&c.p);
    assert_eq!(cm::norm(&t, &v), c.p);
    let k = (0..6).find(|&k| cm::order(&t, &v, k) == c.n).expect("secp256k1 n not among the six CM orders");
    println!("secp256k1: 4p = t^2 + 3v^2 with t={t:x}, v={v:x}; n is CM order index {k}");
    let b = params::select_b(&c.p, &c.n, 16).unwrap();
    println!("smallest b with #E = n: {b}");
    assert_eq!(b, 7);
    // scheme sanity on secp256k1
    let g = c.g();
    assert!(c.is_on_curve(&g));
    assert_eq!(c.mul(&c.n, &g).z, Integer::new());
    let (d, q) = c.keygen();
    let (r, s) = c.sign(&d, b"hello");
    assert!(c.verify(&q, b"hello", &r, &s));
    assert!(!c.verify(&q, b"hellp", &r, &s));
    let (d2, q2) = c.keygen();
    assert_eq!(c.ecdh(&d, &q2), c.ecdh(&d2, &q));
    assert_eq!(c.decode_compressed(&c.encode_compressed(&q)).unwrap(), q);
    // cross-check against k256: same pubkey for the same secret
    let sk = k256::SecretKey::from_slice(&c.fe_bytes(&d)).unwrap();
    use k256::elliptic_curve::sec1::ToSec1Point;
    let ours = c.encode_compressed(&q);
    assert_eq!(sk.public_key().to_sec1_point(true).as_bytes(), &ours[..]);
    // GLV: split correctness and equality with plain wNAF, on secp256k1 and any params files given
    let mut curves = vec![{
        let mut c2 = c.clone();
        let (beta, lambda) = params::glv(&c2);
        c2.glv = Some(secp20480k1::curve::Glv::new(beta, lambda, &c2.n));
        c2
    }];
    for f in std::env::args().skip(1) {
        curves.push(Curve::from_params_file(&f));
    }
    let mut rs = rug::rand::RandState::new();
    for cg in &curves {
        let g = cg.glv.as_ref().expect("GLV params");
        for _ in 0..20 {
            let kk = Integer::from(Integer::random_below_ref(&cg.n, &mut rs));
            let (k1, k2) = g.split(&kk, &cg.n);
            assert_eq!(Integer::from(&k1 + Integer::from(&k2 * &g.lambda)).modulo(&cg.n), kk);
            assert!(k1.significant_bits() <= cg.n.significant_bits() / 2 + 2 && k2.significant_bits() <= cg.n.significant_bits() / 2 + 2,
                "split too long: {} {}", k1.significant_bits(), k2.significant_bits());
        }
        let plain = cg.without_glv();
        for _ in 0..3 {
            let kk = Integer::from(Integer::random_below_ref(&cg.n, &mut rs));
            let k2 = Integer::from(Integer::random_below_ref(&cg.n, &mut rs));
            let q = plain.to_affine(&plain.mul(&k2, &cg.g())).unwrap();
            assert_eq!(cg.to_affine(&cg.mul(&kk, &cg.g())), plain.to_affine(&plain.mul(&kk, &cg.g())));
            assert_eq!(cg.to_affine(&cg.mul2(&kk, &cg.g(), &k2, &q)), plain.to_affine(&plain.mul2(&kk, &cg.g(), &k2, &q)));
        }
        let (d, q) = cg.keygen();
        let (r, s) = cg.sign(&d, b"glv");
        assert!(plain.verify(&q, b"glv", &r, &s) && cg.verify(&q, b"glv", &r, &s));
        println!("GLV ok on {} ({} bits)", cg.name, cg.p.significant_bits());
    }
    println!("KAT ok: CM order, b=7, keygen (matches k256), ECDSA, ECDH, compression");
}
