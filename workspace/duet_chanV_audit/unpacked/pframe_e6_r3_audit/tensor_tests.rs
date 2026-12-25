use std::ops::*; use std::io::Read;
#[inline(always)] fn dn(x: f64) -> f64 { x - (x.abs() * 2.5e-16 + 1e-300) }
#[inline(always)] fn up(x: f64) -> f64 { x + (x.abs() * 2.5e-16 + 1e-300) }
#[derive(Clone, Copy, Debug)] struct I { lo: f64, hi: f64 }
const Z: I = I { lo: 0., hi: 0. };
impl I { fn p(x: f64) -> I { I { lo: x, hi: x } } fn m(self) -> f64 { self.lo.abs().max(self.hi.abs()) } fn z(self) -> bool { self.lo == 0. && self.hi == 0. } }
impl Add for I { type Output = I; fn add(self, o: I) -> I { if o.z() { return self } if self.z() { return o } I { lo: dn(self.lo + o.lo), hi: up(self.hi + o.hi) } } }
impl Mul for I { type Output = I; fn mul(self, o: I) -> I { if self.z() || o.z() { return Z } let (a, b, c, d) = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi); I { lo: dn(a.min(b).min(c.min(d))), hi: up(a.max(b).max(c.max(d))) } } }
// ---- pasted verbatim from bb/main.rs
#[derive(Clone)] struct T3 { n: [usize; 3], lo: Vec<f64>, hi: Vec<f64>, rem: f64 }
impl T3 {
    fn zero(n: [usize; 3]) -> T3 { let s = n[0] * n[1] * n[2]; T3 { n, lo: vec![0.; s], hi: vec![0.; s], rem: 0. } }
    #[inline(always)] fn ix(&self, i: usize, j: usize, l: usize) -> usize { (i * self.n[1] + j) * self.n[2] + l }
    fn get(&self, i: usize, j: usize, l: usize) -> I { if i < self.n[0] && j < self.n[1] && l < self.n[2] { let x = self.ix(i, j, l); I { lo: self.lo[x], hi: self.hi[x] } } else { Z } }
    fn add_at(&mut self, i: usize, j: usize, l: usize, v: I) { let x = self.ix(i, j, l); let r = I { lo: self.lo[x], hi: self.hi[x] } + v; self.lo[x] = r.lo; self.hi[x] = r.hi; }
    fn mul(&self, o: &T3) -> T3 { let mut r = T3::zero([self.n[0] + o.n[0] - 1, self.n[1] + o.n[1] - 1, self.n[2] + o.n[2] - 1]);
        for i in 0..self.n[0] { for j in 0..self.n[1] { for l in 0..self.n[2] { let a = self.get(i, j, l); if a.z() { continue } for x in 0..o.n[0] { for y in 0..o.n[1] { for z in 0..o.n[2] { let b = o.get(x, y, z); if !b.z() { r.add_at(i + x, j + y, l + z, a * b) } } } } } } } r }
    fn axpy(&mut self, c: I, o: &T3) { for i in 0..o.n[0] { for j in 0..o.n[1] { for l in 0..o.n[2] { let b = o.get(i, j, l); if !b.z() { self.add_at(i, j, l, c * b) } } } } }
    fn half(&self, ax: usize, s: f64) -> T3 {
        let mut r = self.clone(); let n = self.n; let st = match ax { 0 => n[1] * n[2], 1 => n[2], _ => 1 }; let outer: usize = n[..ax].iter().product(); let na = n[ax];
        for o in 0..outer { let base = o * st * na; let (lo, hi) = (&mut r.lo[base..base + st * na], &mut r.hi[base..base + st * na]);
            let mut f = 1.; for i in 1..na { f *= 0.5; for x in 0..st { lo[i * st + x] = dn0(lo[i * st + x] * f); hi[i * st + x] = up0(hi[i * st + x] * f); } }
            for i in 0..na { for k in (i..na - 1).rev() { let (la, lb) = lo.split_at_mut((k + 1) * st); let (ha, hb) = hi.split_at_mut((k + 1) * st); let (la, ha) = (&mut la[k * st..], &mut ha[k * st..]);
                if s > 0. { for x in 0..st { la[x] = dn(la[x] + lb[x]); ha[x] = up(ha[x] + hb[x]); } } else { for x in 0..st { let t = la[x] - hb[x]; ha[x] = up(ha[x] - lb[x]); la[x] = dn(t); } } } } }
        r.trunc(ax, 1e-15); r }
    fn trunc(&mut self, ax: usize, tol: f64) { loop { let n = self.n; if n[ax] <= 3 { return } let t = n[ax] - 1; let mut s = 0.; for i in 0..n[0] { for j in 0..n[1] { for l in 0..n[2] { if [i, j, l][ax] == t { s = up(s + self.get(i, j, l).m()) } } } }
        if !(s <= tol) { return } let mut m = n; m[ax] = t; let mut r = T3::zero(m); for i in 0..m[0] { for j in 0..m[1] { for l in 0..m[2] { let v = self.get(i, j, l); let x = r.ix(i, j, l); r.lo[x] = v.lo; r.hi[x] = v.hi; } } } r.rem = up(self.rem + s); *self = r; } }
}
#[inline(always)] fn dn0(x: f64) -> f64 { if x.abs() < 1e-290 { if x == 0. { 0. } else { -1e-289 } } else { x } }
#[inline(always)] fn up0(x: f64) -> f64 { if x.abs() < 1e-290 { if x == 0. { 0. } else { 1e-289 } } else { x } }
// ---- end of verbatim part
fn pr(t: &T3) { println!("{} {} {} {:e}", t.n[0], t.n[1], t.n[2], t.rem); for i in 0..t.lo.len() { println!("{:e} {:e}", t.lo[i], t.hi[i]) } }
fn main() {
    if std::env::args().count() > 1 { // stream mode: polynomials from stdin, sequence of halvings
        let mut s = String::new(); std::io::stdin().read_to_string(&mut s).unwrap(); let mut t = s.split_ascii_whitespace().map(|x| x.to_string()); let cnt: usize = t.next().unwrap().parse().unwrap();
        for _ in 0..cnt { let n: Vec<usize> = (0..3).map(|_| t.next().unwrap().parse().unwrap()).collect(); let mut p = T3::zero([n[0], n[1], n[2]]); for i in 0..p.lo.len() { p.lo[i] = t.next().unwrap().parse().unwrap(); p.hi[i] = p.lo[i]; }
            let h: usize = t.next().unwrap().parse().unwrap(); for _ in 0..h { let ax: usize = t.next().unwrap().parse().unwrap(); let sg: f64 = t.next().unwrap().parse().unwrap(); p = p.half(ax, sg) } pr(&p) } return }
    // A. value remainder says nothing about derivatives
    let mut q = T3::zero([11, 3, 3]); let set = |q: &mut T3, i, j, l, v: f64| { let x = q.ix(i, j, l); q.lo[x] = v; q.hi[x] = v }; set(&mut q, 2, 0, 0, 1e-16); set(&mut q, 10, 0, 0, -9e-16); set(&mut q, 0, 2, 0, 1.); set(&mut q, 0, 0, 2, 1.);
    let v1 = 1e-16f64 - 9e-16; q.trunc(0, 1e-15); println!("A: q = 1e-16 x^2 - 9e-16 x^10 + y^2 + z^2 has q(0)=0, grad q(0)=0, q(1,0,0) = {:e}.  after trunc: size {:?}, rem {:e}, x^2 coefficient {:e}: Hessian of the stored tensor is PD", v1, q.n, q.rem, q.get(2, 0, 0).lo);
    // B. mul forgets the remainder
    let mut a = T3::zero([3, 3, 3]); a.rem = 1e-3; set(&mut a, 0, 0, 0, 1.); let b = a.clone(); println!("B: (1 +- 1e-3)*(1 +- 1e-3): mul gives rem {:e}", a.mul(&b).rem); let mut c = T3::zero([3, 3, 3]); c.axpy(I::p(1.), &a); println!("   0 + 1*(1 +- 1e-3): axpy gives rem {:e}", c.rem);
    // C. axpy with a larger tensor writes to a wrong coefficient
    let mut s = T3::zero([3, 3, 3]); let mut o = T3::zero([3, 3, 4]); set(&mut o, 0, 0, 3, 7.); s.axpy(I::p(1.), &o); println!("C: axpy of 7 z^3 into a 3x3x3 tensor: coefficient of y is now {:?}", s.get(0, 1, 0));
}
