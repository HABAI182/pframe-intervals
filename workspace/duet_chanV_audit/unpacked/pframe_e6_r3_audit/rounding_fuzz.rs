// fuzz of the pasted interval primitives against exact rational arithmetic via error-free transforms
use std::ops::*;
#[inline(always)] fn dn(x: f64) -> f64 { x - (x.abs() * 2.5e-16 + 1e-300) }
#[inline(always)] fn up(x: f64) -> f64 { x + (x.abs() * 2.5e-16 + 1e-300) }
#[derive(Clone, Copy, Debug)] struct I { lo: f64, hi: f64 }
const Z: I = I { lo: 0., hi: 0. };
impl I { fn p(x: f64) -> I { I { lo: x, hi: x } } fn z(self) -> bool { self.lo == 0. && self.hi == 0. } fn m(self) -> f64 { self.lo.abs().max(self.hi.abs()) } }
impl Add for I { type Output = I; fn add(self, o: I) -> I { if o.z() { return self } if self.z() { return o } I { lo: dn(self.lo + o.lo), hi: up(self.hi + o.hi) } } }
impl Mul for I { type Output = I; fn mul(self, o: I) -> I { if self.z() || o.z() { return Z } let (a, b, c, d) = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi); I { lo: dn(a.min(b).min(c.min(d))), hi: up(a.max(b).max(c.max(d))) } } }
fn dn0(x: f64) -> f64 { if x.abs() < 1e-290 { if x == 0. { 0. } else { -1e-289 } } else { x } }
struct R(u64); impl R { fn n(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 } fn f(&mut self, e0: i64, e1: i64) -> f64 { let m = self.n(); let mant = match m % 4 { 0 => 0, 1 => (1u64 << 52) - 1, 2 => (m >> 12) & 0xff, _ => m >> 12 }; let e = e0 + (self.n() % ((e1 - e0) as u64)) as i64; f64::from_bits(((self.n() & 1) << 63) | (((e + 1023) as u64) << 52) | mant) } }
fn main() {
    let mut r = R(88172645463325252); let mut bad = [0u64; 8]; let mut worst: f64 = 0.;
    let n = 60_000_000u64;
    for _ in 0..n {
        let a = r.f(-60, 60); let b = r.f(-60, 60);
        // exact product p+e (fma), exact sum s+t (TwoSum)
        let p = a * b; let e = a.mul_add(b, -p); if !(dn(p) - p < e || dn(p) - p == e) { bad[0] += 1 } if !(up(p) - p >= e) { bad[1] += 1 }
        worst = worst.max(e.abs() / (p - dn(p)));
        let s = a + b; let bb = s - a; let t = (a - (s - bb)) + (b - bb); if s != 0. { if dn(s) - s > t { bad[2] += 1 } if up(s) - s < t { bad[3] += 1 } worst = worst.max(t.abs() / (s - dn(s))); }
        // directed rounding of the environment, simulated: x = neighbour of the exact value on the wrong side, and dn itself rounded up
        let q = if e < 0. { p } else { f64::from_bits(if p > 0. { p.to_bits() + 1 } else { p.to_bits() - 1 }) }; // q >= exact : result with rounding toward +inf
        if e != 0. { let w = q.abs() * 2.5e-16 + 1e-300; let y = q - w; let ex = y + w - q; let _ = ex; let y_up = f64::from_bits(if y > 0. { y.to_bits() + 1 } else { y.to_bits() - 1 }); let yu = if (y - q) + w >= 0. { y } else { y_up }; if (yu - q) > (p - q) + e { bad[4] += 1 } }
    }
    println!("{n} pairs, violations: mul lo {} hi {}, add lo {} hi {}; largest |rounding error|/padding {:.4}", bad[0], bad[1], bad[2], bad[3], worst);
    println!("same primitive when the FPU rounds toward +inf: dn() exceeds the exact product in {} of {n} cases", bad[4]);
    // underflow: subnormal and tiny
    let tiny = I { lo: -5e-324, hi: 5e-324 }; let h = I { lo: dn0(tiny.lo * 0.5), hi: -dn0(-tiny.hi * 0.5) }; println!("half() on [-5e-324,5e-324] times 1/2 -> {:?}  is_zero {}", h, h.z());
    let x = 1.0000000000000002e-300f64; println!("dn can create tiny nonzero values: dn({x:e}) = {:e}", dn(x));
    // overflow and NaN
    let big = I::p(1e200) * I::p(1e200); println!("1e200*1e200 -> {:?}", big); println!("  then times [1,1] -> {:?}", big * I::p(1.));
    let nan = I { lo: f64::NAN, hi: 5. }; println!("[NaN,5]*[1,1] -> {:?}   m() = {}", nan * I::p(1.), nan.m());
    let s = big + I { lo: f64::NEG_INFINITY, hi: 0. }; println!("inf + (-inf) -> {:?}", s);
    let j = I { lo: f64::NEG_INFINITY, hi: 1. } * I { lo: 0., hi: 1. }; println!("[-inf,1]*[0,1] -> {:?}", j); let j = I { lo: 1., hi: f64::INFINITY } * I { lo: 0., hi: 1. }; println!("[1,inf]*[0,1] -> {:?} (true upper end inf)", j);
}
