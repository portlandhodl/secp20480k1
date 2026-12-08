use rug::{Integer, rand::RandState};
use std::time::Instant;
fn main() {
    let mut rs = RandState::new();
    for bits in [256u32, 2048, 20480] {
        let m: Integer = (Integer::from(Integer::random_bits(bits, &mut rs)) | (Integer::from(1) << (bits-1))) | 1;
        let e = Integer::from(&m - 1);
        let t = Instant::now();
        let n = if bits > 4000 { 3 } else { 50 };
        for _ in 0..n { let _ = Integer::from(2).pow_mod(&e, &m).unwrap(); }
        println!("{bits}-bit fermat: {:?}", t.elapsed() / n);
        let a = Integer::from(Integer::random_below_ref(&m, &mut rs));
        let t = Instant::now();
        for _ in 0..1000 { let _ = Integer::from(&a * &a) % &m; }
        println!("{bits}-bit sqr+mod: {:?}", t.elapsed() / 1000);
    }
}
