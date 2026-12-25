// Rigorous branch and bound for F_p(u,v,w)/(q r) >= 0 on a p-cell (Bernstein form in p, Taylor tensors in (u,v,w)).
// Every number is an interval [lo,hi] of f64 with explicit outward rounding after each operation (no reliance on the rounding mode).
// build: rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o bb.exe main.rs
// usage: bb [--control "kind value" | --probe file] <common.txt> <out.json> <threads> <maxlevel> <cell files...>
// proof mode (no option) refuses to run when the environment variable DAMAGE or PROBE exists; control mode never writes "verified":true (it writes "control_accepted")
// exit codes: 0 verified, 1 not verified, 3 refused, 10 control accepted, 11 control rejected
use std::sync::atomic::{AtomicUsize, AtomicU64, Ordering::SeqCst}; use std::sync::Mutex; use std::ops::*; use std::fmt::Write as _;
#[inline(always)] fn dn(x: f64) -> f64 { x - (x.abs() * 2.5e-16 + 1e-300) }   // <= exact value whenever x = round(exact)
#[inline(always)] fn up(x: f64) -> f64 { x + (x.abs() * 2.5e-16 + 1e-300) }
#[derive(Clone, Copy, Debug)] struct I { lo: f64, hi: f64 }
const Z: I = I { lo: 0., hi: 0. };
impl I {
    fn p(x: f64) -> I { I { lo: x, hi: x } } fn new(lo: f64, hi: f64) -> I { I { lo, hi } }
    #[inline(always)] fn m(self) -> f64 { self.lo.abs().max(self.hi.abs()) }
    fn mid(self) -> f64 { 0.5 * (self.lo + self.hi) } fn z(self) -> bool { self.lo == 0. && self.hi == 0. }
    fn sq(self) -> I { let a = self.m(); let b = if self.lo > 0. { self.lo } else if self.hi < 0. { -self.hi } else { 0. }; I { lo: dn(b * b).max(0.), hi: up(a * a) } }
    fn hull(self, o: I) -> I { I { lo: self.lo.min(o.lo), hi: self.hi.max(o.hi) } }
}
impl Add for I { type Output = I; #[inline(always)] fn add(self, o: I) -> I { if o.z() { return self } if self.z() { return o } I { lo: dn(self.lo + o.lo), hi: up(self.hi + o.hi) } } }
impl Sub for I { type Output = I; #[inline(always)] fn sub(self, o: I) -> I { self + (-o) } }
impl Neg for I { type Output = I; #[inline(always)] fn neg(self) -> I { I { lo: -self.hi, hi: -self.lo } } }
impl Mul for I { type Output = I; #[inline(always)] fn mul(self, o: I) -> I { if self.z() || o.z() { return Z } let (a, b, c, d) = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi); I { lo: dn(a.min(b).min(c.min(d))), hi: up(a.max(b).max(c.max(d))) } } }
impl Div for I { type Output = I; fn div(self, o: I) -> I { assert!(o.lo > 0. || o.hi < 0.); let (a, b, c, d) = (self.lo / o.lo, self.lo / o.hi, self.hi / o.lo, self.hi / o.hi); I { lo: dn(a.min(b).min(c.min(d))), hi: up(a.max(b).max(c.max(d))) } } }
impl AddAssign for I { fn add_assign(&mut self, o: I) { *self = *self + o } }

// dense 3-variable polynomial, coefficient (i,j,l) at i*n1*n2+j*n2+l, plus |remainder| <= rem
#[derive(Clone)] struct T3 { n: [usize; 3], lo: Vec<f64>, hi: Vec<f64>, rem: f64 }
impl T3 {
    fn zero(n: [usize; 3]) -> T3 { let s = n[0] * n[1] * n[2]; T3 { n, lo: vec![0.; s], hi: vec![0.; s], rem: 0. } }
    #[inline(always)] fn ix(&self, i: usize, j: usize, l: usize) -> usize { (i * self.n[1] + j) * self.n[2] + l }
    fn get(&self, i: usize, j: usize, l: usize) -> I { if i < self.n[0] && j < self.n[1] && l < self.n[2] { let x = self.ix(i, j, l); I { lo: self.lo[x], hi: self.hi[x] } } else { Z } }
    fn add_at(&mut self, i: usize, j: usize, l: usize, v: I) { let x = self.ix(i, j, l); let r = I { lo: self.lo[x], hi: self.hi[x] } + v; self.lo[x] = r.lo; self.hi[x] = r.hi; }
    fn mul(&self, o: &T3) -> T3 { assert!(self.rem == 0. && o.rem == 0., "T3::mul does not propagate remainders"); let mut r = T3::zero([self.n[0] + o.n[0] - 1, self.n[1] + o.n[1] - 1, self.n[2] + o.n[2] - 1]);
        for i in 0..self.n[0] { for j in 0..self.n[1] { for l in 0..self.n[2] { let a = self.get(i, j, l); if a.z() { continue } for x in 0..o.n[0] { for y in 0..o.n[1] { for z in 0..o.n[2] { let b = o.get(x, y, z); if !b.z() { r.add_at(i + x, j + y, l + z, a * b) } } } } } } } r }
    fn axpy(&mut self, c: I, o: &T3) { assert!(o.rem == 0., "T3::axpy does not propagate remainders"); assert!((0..3).all(|a| o.n[a] <= self.n[a]), "T3::axpy: shape"); for i in 0..o.n[0] { for j in 0..o.n[1] { for l in 0..o.n[2] { let b = o.get(i, j, l); if !b.z() { self.add_at(i, j, l, c * b) } } } } }
    // substitute x_ax = (x' + s)/2, s = +-1
    fn half(&self, ax: usize, s: f64) -> T3 {
        let mut r = self.clone(); let n = self.n; let st = match ax { 0 => n[1] * n[2], 1 => n[2], _ => 1 }; let outer: usize = n[..ax].iter().product(); let na = n[ax];
        for o in 0..outer { let base = o * st * na; let (lo, hi) = (&mut r.lo[base..base + st * na], &mut r.hi[base..base + st * na]);
            let mut f = 1.; for i in 1..na { f *= 0.5; for x in 0..st { lo[i * st + x] = dn0(lo[i * st + x], f); hi[i * st + x] = up0(hi[i * st + x], f); } }
            for i in 0..na { for k in (i..na - 1).rev() { let (la, lb) = lo.split_at_mut((k + 1) * st); let (ha, hb) = hi.split_at_mut((k + 1) * st); let (la, ha) = (&mut la[k * st..], &mut ha[k * st..]);
                if s > 0. { for x in 0..st { la[x] = dn(la[x] + lb[x]); ha[x] = up(ha[x] + hb[x]); } } else { for x in 0..st { let t = la[x] - hb[x]; ha[x] = up(ha[x] - lb[x]); la[x] = dn(t); } } } } }
        r.trunc(ax, 1e-15); r }
    // drop negligible top slices of one axis into the remainder.  rem bounds the dropped part of the VALUE only: no gradient or Hessian of the function may be read from a tensor with rem > 0
    // (local() and its helpers assert rem == 0; low()/qmin() use rem only as a value bound of a - r)
    fn trunc(&mut self, ax: usize, tol: f64) { loop { let n = self.n; if n[ax] <= 3 { return } let t = n[ax] - 1; let mut s = 0.; for i in 0..n[0] { for j in 0..n[1] { for l in 0..n[2] { if [i, j, l][ax] == t { s = up(s + self.get(i, j, l).m()) } } } }
        if !(s <= tol) { return } let mut m = n; m[ax] = t; let mut r = T3::zero(m); for i in 0..m[0] { for j in 0..m[1] { for l in 0..m[2] { let v = self.get(i, j, l); let x = r.ix(i, j, l); r.lo[x] = v.lo; r.hi[x] = v.hi; } } } r.rem = up(self.rem + s); *self = r; } }
    fn scaled(&self, s: f64) -> T3 { assert!(self.rem == 0. && s.is_finite()); let mut r = self.clone(); let mut p = vec![I::p(1.)]; for i in 1..self.n[0] + self.n[1] + self.n[2] { p.push(p[i - 1] * I::p(s)) } for i in 0..self.n[0] { for j in 0..self.n[1] { for l in 0..self.n[2] { let v = self.get(i, j, l) * p[i + j + l]; let x = r.ix(i, j, l); r.lo[x] = v.lo; r.hi[x] = v.hi; } } } r }
    // exact substitution x_ax = e + y, e an unknown number of the interval
    fn shift(&self, ax: usize, e: I) -> T3 { assert!(self.rem == 0.); let mut r = self.clone(); let n = self.n; let na = n[ax]; let (o1, o2) = match ax { 0 => (1, 2), 1 => (0, 2), _ => (0, 1) }; for p in 0..n[o1] { for q in 0..n[o2] { let at = |k: usize| -> [usize; 3] { let mut v = [0; 3]; v[ax] = k; v[o1] = p; v[o2] = q; v }; for i in 0..na { for k in (i..na - 1).rev() { let (a, b) = (at(k), at(k + 1)); let v = e * r.get(b[0], b[1], b[2]); r.add_at(a[0], a[1], a[2], v) } } } } r }
    // finite and far from overflow: later halvings add at most 2^75 of growth and all other factors are bounded by 1e6
    fn sane(self) -> T3 { assert!(self.rem.is_finite() && self.rem >= 0. && self.lo.iter().zip(&self.hi).all(|(a, b)| a <= b && a.abs() < 1e100 && b.abs() < 1e100), "tensor not finite"); self }
}
// multiplication by a power of two is exact unless it underflows; the number is tested BEFORE scaling, so a nonzero number never becomes an exact 0
#[inline(always)] fn dn0(x: f64, f: f64) -> f64 { let y = x * f; if y.abs() < 1e-290 { if x == 0. { 0. } else { -1e-289 } } else { y } }
#[inline(always)] fn up0(x: f64, f: f64) -> f64 { let y = x * f; if y.abs() < 1e-290 { if x == 0. { 0. } else { 1e-289 } } else { y } }

struct Common { k: usize, n: usize, dim: Vec<usize>, rk: Vec<Vec<I>>, cen: Vec<(f64, f64)>, b: Vec<Vec<Vec<Vec<I>>>>, con: Vec<Contact> }   // b[centre][k][i][power]
struct Contact { sig: f64, kind: String, c: [usize; 3], ex: [bool; 3] }
struct Tok<'a> { it: std::str::SplitAsciiWhitespace<'a> }
impl<'a> Tok<'a> { fn s(&mut self) -> &'a str { self.it.next().expect("eof") } fn u(&mut self) -> usize { self.s().parse().unwrap() } fn f(&mut self) -> f64 { let x: f64 = self.s().parse().unwrap(); assert!(x.is_finite(), "input not finite"); x } fn i(&mut self) -> I { let a = self.f(); let b = self.f(); assert!(a <= b); I { lo: a, hi: b } } }
fn common(p: &str) -> Common { let t = std::fs::read_to_string(p).unwrap(); let mut t = Tok { it: t.split_ascii_whitespace() }; let k = t.u(); let n = t.u(); let nc = t.u(); let mut dim = vec![]; let mut rk = vec![];
    for _ in 0..=k { dim.push(t.u()); let l = t.u(); rk.push((0..l).map(|_| t.i()).collect()); } let mut cen = vec![]; let mut b = vec![];
    for _ in 0..nc { cen.push((t.f(), t.f())); b.push((0..=k).map(|k| (0..dim[k]).map(|_| (0..=n).map(|_| t.i()).collect()).collect()).collect()); }
    let m = t.u(); let mut con = vec![]; for _ in 0..m { let sig = t.f(); let kind = t.s().to_string(); let c = [t.u(), t.u(), t.u()]; let ex = [t.u() == 1, t.u() == 1, t.u() == 1]; con.push(Contact { sig, kind, c, ex }); } Common { k, n, dim, rk, cen, b, con } }
struct Cell { d: usize, et: Vec<I>, a: Vec<Vec<Vec<Vec<I>>>>, ns: usize, sh: usize, g: Vec<Vec<[I; 8]>>, g0: Vec<f64>, pyr: Vec<Vec<Vec<[I; 4]>>> }   // a[j][k][r][c], g[j][shell*ns+i]
const PL: usize = 12;
impl Cell {
    fn read(p: &str, c: &Common) -> Cell { let t = std::fs::read_to_string(p).unwrap(); let mut t = Tok { it: t.split_ascii_whitespace() }; let d = t.u(); let et = (0..=d).map(|_| t.i()).collect(); let a = (0..=d).map(|_| (0..=c.k).map(|k| (0..c.dim[k]).map(|_| (0..c.dim[k]).map(|_| t.i()).collect()).collect()).collect()).collect();
        let sh = t.u(); let ns = t.u(); assert!(t.u() == 7); let mut g = vec![vec![]; d + 1]; for _ in 0..sh * ns { for j in 0..=d { let mut r = [Z; 8]; for x in r.iter_mut() { *x = t.i() } g[j].push(r) } } let g0 = (3..=sh).map(|_| t.f()).collect(); let mut s = Cell { d, et, a, ns, sh, g, g0, pyr: vec![] };
        s.pyr = (0..=d).map(|j| (0..=PL).map(|l| if l < 3 { vec![] } else { (0..1usize << l).map(|i| { let h = 0.5f64.powi(l as i32 + 1); s.gt((2 * i + 1) as f64 * h, h, h, j) }).collect() }).collect()).collect(); s }
    // [g, g', g''/2] at the point c and enclosure of g'''/6 on [c-a, c+b] inside [0,1]
    fn gt(&self, c: f64, a: f64, b: f64, j: usize) -> [I; 4] {
        let fine = |t: f64| -> usize { let mut s = 0; while t < 0.5f64.powi(s as i32 + 1) { s += 1 } if s >= self.sh { return usize::MAX } let w = 0.5f64.powi(s as i32 + 1); s * self.ns + (((t - w) / w * self.ns as f64) as usize).min(self.ns - 1) };
        let cen = |f: usize| -> (f64, f64) { let w = 0.5f64.powi((f / self.ns) as i32 + 1); let h = w / self.ns as f64; (w + (f % self.ns) as f64 * h + h / 2., h / 2.) };
        let mut o = [Z; 4]; if c > 0. && fine(c) == usize::MAX { // below the last shell: g(0)=g'(0)=g''(0)=0 and |g'''/6| <= b
            let b = self.g0[self.sh - 3]; let s = |v: f64| { let v = up(up(v * b) * 1.000001); I::new(-v, v) }; o = [s(c * c * c), s(3. * c * c), s(3. * c), Z] } else if c > 0. { let f = fine(c); let (fc, h) = cen(f); assert!((c - fc).abs() <= h); let x = I::p(c) - I::p(fc); let r = &self.g[j][f]; let bin = |n: usize, k: usize| -> f64 { (0..k).fold(1., |a: f64, i: usize| a * (n - i) as f64 / (i + 1) as f64) };
            for k in 0..3 { let mut s = Z; for m in (k..8).rev() { s = s * x + r[m] * I::p(bin(m, k)) } o[k] = s } }
        let lo = dn(c - a).max(0.); let hi = up(c + b).min(1.); let mut r3: Option<I> = None; let mut add = |v: I| { r3 = Some(match r3 { None => v, Some(w) => w.hull(v) }) }; let mut t = hi;
        // walk down over the fine cells covering [lo,hi]
        let mut f = fine(hi); if f == usize::MAX { f = 0; t = 0.; } while t > lo { let (fc, h) = cen(f); let l = fc - h; let x = I::new(-h, h); let r = &self.g[j][f]; add(r[3] + r[4] * I::p(4.) * x + r[5] * I::p(10.) * x.sq() + r[6] * I::p(20.) * (x.sq() * x) + r[7] * I::p(35.) * x.sq().sq()); t = l; if t <= lo { break }
            if l <= 0.5f64.powi(self.sh as i32) { break } f = if f % self.ns > 0 { f - 1 } else { f + 2 * self.ns - 1 }; }
        if lo < 0.5f64.powi(self.sh as i32) || lo == 0. { let mut s = self.sh; while s > 3 && 0.5f64.powi(s as i32) < t.min(hi).max(0.5f64.powi(self.sh as i32)) { s -= 1 } let b = self.g0[s - 3]; add(I::new(-b, b)); }
        o[3] = r3.unwrap(); o }
}
// R_k(a,b,sig*c) for the three cyclic arrangements at given centres; arrangement s: (a,b,c) = coordinates (0,1,2),(1,2,0),(2,0,1)
type RK = Vec<Vec<T3>>;
fn rk_local(cm: &Common, c: [usize; 3], sig: f64) -> RK { (0..3).map(|s| { let id = [[0, 1, 2], [1, 2, 0], [2, 0, 1]][s]; let lin = |v: usize| -> T3 { let (x, h) = cm.cen[c[id[v]]]; let mut n = [1, 1, 1]; n[v] = 2; let mut t = T3::zero(n); t.add_at(0, 0, 0, I::p(x)); t.lo[1] = h; t.hi[1] = h; t };
        let (a, b, w) = (lin(0), lin(1), lin(2)); let one = { let mut t = T3::zero([1, 1, 1]); t.add_at(0, 0, 0, I::p(1.)); t }; let mut aa = T3::zero([2, 2, 2]); aa.axpy(I::p(sig), &w); aa.axpy(I::p(-1.), &a.mul(&b));
        let q = |x: &T3| { let y = x.mul(x); let mut t = T3::zero(y.n); t.axpy(I::p(1.), &one); t.axpy(I::p(-1.), &y); t }; let bb = q(&a).mul(&q(&b)); let mut pa = vec![one.clone()]; let mut pb = vec![one]; for i in 0..cm.k { pa.push(pa[i].mul(&aa)); pb.push(pb[i].mul(&bb)) }
        (0..=cm.k).map(|k| { let mut t = T3::zero([2 * k + 1, 2 * k + 1, k + 1]); for (j, r) in cm.rk[k].iter().enumerate() { let m = pa[k - 2 * j].mul(&pb[j]); t.axpy(*r, &m) } t }).collect() }).collect() }
// -Et_j - sum_cyc K_j as a tensor in scaled local coordinates
fn tensor(cm: &Common, cl: &Cell, j: usize, c: [usize; 3], rk: &RK, tol: f64) -> T3 { let n = cm.n + 1; let big = n + 2; let mut t = T3::zero([big, big, big]);
    for s in 0..3 { let id = [[0, 1, 2], [1, 2, 0], [2, 0, 1]][s]; for k in 0..=cm.k { let (x, y) = (&cm.b[c[id[0]]][k], &cm.b[c[id[1]]][k]); let a = &cl.a[j][k]; let d = cm.dim[k]; let mut c2 = T3::zero([n, n, 1]);
        for r in 0..d { let mut v = vec![Z; n]; for q in 0..d { let e = a[r][q]; for (m, z) in v.iter_mut().enumerate() { *z += e * y[q][m] } } for i in 0..n { if x[r][i].z() { continue } for m in 0..n { if !v[m].z() { c2.add_at(i, m, 0, x[r][i] * v[m]) } } } }
        let rr = &rk[s][k]; for i in 0..n { for m in 0..n { let e = c2.get(i, m, 0); if e.z() { continue } for p in 0..rr.n[0] { for q in 0..rr.n[1] { for l in 0..rr.n[2] { let f = rr.get(p, q, l); if f.z() { continue } let v = -(e * f); let mut ii = [0; 3]; ii[id[0]] = i + p; ii[id[1]] = m + q; ii[id[2]] = l;
            if ii[0] < big && ii[1] < big && ii[2] < big { t.add_at(ii[0], ii[1], ii[2], v) } else { t.rem = up(t.rem + v.m()) } } } } } } } }
    t.add_at(0, 0, 0, -cl.et[j]); for a in 0..3 { t.trunc(a, tol) } t.sane() }

struct Low { a: I, g: [I; 3], h: [I; 6], r: f64 }     // value, gradient, Hessian (00,11,22,01,02,12), bound of all terms of order >= 3   (coordinates scaled to [-1,1])
fn low(t: &T3, g: [[I; 4]; 3], d: [f64; 3]) -> Low { let th = I::new(dn(1. / 3.), up(1. / 3.)); let e = |i: usize, k: usize| -> I { let mut v = g[i][k] * th; for _ in 0..k { v = v * I::p(d[i]) } v }; let two = I::p(2.);
    let a = t.get(0, 0, 0) + e(0, 0) + e(1, 0) + e(2, 0); let gr = [t.get(1, 0, 0) + e(0, 1), t.get(0, 1, 0) + e(1, 1), t.get(0, 0, 1) + e(2, 1)];
    let h = [two * (t.get(2, 0, 0) + e(0, 2)), two * (t.get(0, 2, 0) + e(1, 2)), two * (t.get(0, 0, 2) + e(2, 2)), t.get(1, 1, 0), t.get(1, 0, 1), t.get(0, 1, 1)];
    let mut r = t.rem; for i in 0..t.n[0] { for j in 0..t.n[1] { let b = t.ix(i, j, 0); let l0 = 3usize.saturating_sub(i + j); let mut s = 0.; for l in l0..t.n[2] { s += t.lo[b + l].abs().max(t.hi[b + l].abs()) } r += s; } } r = r * (1. + 1e-12); for i in 0..3 { r = up(r + e(i, 3).m()) } let l = Low { a, g: gr, h, r }; assert!(r.is_finite() && l.g.iter().chain(l.h.iter()).chain([&l.a]).all(|v| v.lo.is_finite() && v.hi.is_finite() && v.lo <= v.hi), "low: not finite"); l }
// every symmetric matrix in the enclosure is positive definite: Sylvester on (midpoint - rho D^2) with D = diag weights, rho*w_i^2 >= sum_j rad_ij w_j w_i ... (Gershgorin on the radius matrix)
fn pd3(h: &[I; 6]) -> bool { if pd3s(h) { return true } let m = h.map(|x| x.mid()); let mut rd = [0.; 6]; for k in 0..6 { rd[k] = up((h[k].hi - m[k]).max(m[k] - h[k].lo)) } let ix = |i: usize, j: usize| if i == j { i } else { i + j + 2 }; let e = |k: usize| up(rd[k] + 2e-16 * m[k].abs());
    // |x'Ex| <= sum_ij E_ij|x_i||x_j| <= sum_i (sum_j E_ij) x_i^2 ; weighted version with s_i: sum_i x_i^2 (sum_j E_ij s_j/s_i)
    for w in [[1.; 3], [0, 1, 2].map(|i: usize| 1. / m[i].abs().max(1e-300).sqrt())] { let mut g = m.map(I::p); for i in 0..3 { let mut s = 0.; for j in 0..3 { s = up(s + up(up(e(ix(i, j)) * w[j]) / w[i])) } g[i] = g[i] - I::p(s) } if pd3s(&g) { return true } } false }
fn pd3s(h: &[I; 6]) -> bool { let (a, b, c, d, e, f) = (h[0], h[1], h[2], h[3], h[4], h[5]); if !(a.lo > 0.) { return false } let m2 = a * b - d.sq(); if !(m2.lo > 0.) { return false } (a * (b * c - f.sq()) - d * (d * c - e * f) + e * (d * f - b * e)).lo > 0. }
// lower bound on [-1,1]^3 of a + g.x + x'Hx/2 - r
fn qmin(q: &Low) -> f64 { let mut s = q.a.lo - q.r; s = dn(s); for i in 0..3 { s = dn(s - q.g[i].m()); s = dn(s + (0.5 * q.h[i].lo).min(0.)); s = dn(s - q.h[3 + i].m()); } if s > 0. { return s }
    // convexify: H + dI, then a tangent plane at an approximate minimiser
    let hm: Vec<f64> = q.h.iter().map(|x| x.mid()).collect(); let sc = hm[0].abs().max(hm[1].abs()).max(hm[2].abs()); let rad = q.h.iter().map(|x| x.hi - x.lo).fold(0., f64::max); let lmin = eigmin(&hm); let mut d = (-lmin).max(0.) + 1e-9 * sc + 3. * rad + 1e-300; if lmin > 1e-9 * sc + 3. * rad { d = 0. }
    let mut hh = q.h; for i in 0..3 { hh[i] = hh[i] + I::p(d) } if !pd3(&hh) { return s } let g: Vec<f64> = q.g.iter().map(|x| x.mid()).collect(); let hf = |i: usize, j: usize| -> f64 { if i == j { hm[i] + d } else { hm[i + j + 2] } }; let mut x = [0.; 3];
    for _ in 0..40 { for i in 0..3 { let mut r = g[i]; for j in 0..3 { if j != i { r += hf(i, j) * x[j] } } x[i] = (-r / hf(i, i)).clamp(-1., 1.) } }
    let hi = |i: usize, j: usize| -> I { if i == j { hh[i] } else { hh[i + j + 2] } }; let xi = [I::p(x[0]), I::p(x[1]), I::p(x[2])]; let mut val = q.a - I::p(q.r) - I::p(1.5) * I::p(d); let mut pen = 0.;
    for i in 0..3 { let mut hx = Z; for j in 0..3 { hx += hi(i, j) * xi[j] } val += (q.g[i] + I::p(0.5) * hx) * xi[i]; let gr = q.g[i] + hx; let e1 = (gr * (I::p(1.) - xi[i])).lo.min((gr * (I::p(-1.) - xi[i])).lo); pen = dn(pen + e1.min(0.)); } dn(val.lo + pen).max(s) }
fn eigmin(h: &[f64]) -> f64 { let (a, b, c, d, e, f) = (h[0], h[1], h[2], h[3], h[4], h[5]); let p1 = d * d + e * e + f * f; let q = (a + b + c) / 3.; let p2 = (a - q).powi(2) + (b - q).powi(2) + (c - q).powi(2) + 2. * p1; let p = (p2 / 6.).sqrt(); if p < 1e-300 { return q } let (a, b, c, d, e, f) = ((a - q) / p, (b - q) / p, (c - q) / p, d / p, e / p, f / p);
    let r = ((a * (b * c - f * f) - d * (d * c - e * f) + e * (d * f - b * e)) / 2.).clamp(-1., 1.); let ph = r.acos() / 3.; q + 2. * p * (ph + 2. * std::f64::consts::PI / 3.).cos() }
struct Det { a: I, g: [I; 3], h: [I; 6], c: f64, cs: I }     // Gram determinant 1+2 sig uvw-u^2-v^2-w^2 in scaled local coordinates; c = |coefficient of xyz|
fn det(c: [I; 3], d: [f64; 3], sig: f64) -> Det { let s = I::p(2. * sig); let di = [I::p(d[0]), I::p(d[1]), I::p(d[2])]; let mut a = I::p(1.) + s * c[0] * c[1] * c[2]; for i in 0..3 { a = a - c[i].sq() } let o = [[1, 2], [0, 2], [0, 1]]; let mut g = [Z; 3]; for i in 0..3 { g[i] = (s * c[o[i][0]] * c[o[i][1]] - I::p(2.) * c[i]) * di[i] }
    let m = I::p(-2.); Det { a, g, h: [m * di[0].sq(), m * di[1].sq(), m * di[2].sq(), s * c[2] * di[0] * di[1], s * c[1] * di[0] * di[2], s * c[0] * di[1] * di[2]], c: (s * di[0] * di[1] * di[2]).m(), cs: s * di[0] * di[1] * di[2] } }
impl Det {
    fn max(&self) -> f64 { let mut s = up(self.a.hi + self.c); for i in 0..3 { s = up(s + self.g[i].m()); s = up(s + (0.5 * self.h[i].hi).max(0.)); s = up(s + self.h[3 + i].m()) } s } }
// M = (lam + l.x + q(x) - c det) det as an explicit interval polynomial; F - M is a valid minorant of F where det >= 0 as long as lam + l.x + q(x) - c det >= 0
fn mpoly(d: &Det, lam: I, l: [f64; 3], qq: [f64; 6], c: f64) -> T3 { let mut e = T3::zero([3, 3, 3]); let u = |i: usize, j: usize| -> [usize; 3] { let mut v = [0; 3]; v[i] += 1; if j < 3 { v[j] += 1 } v }; e.add_at(0, 0, 0, d.a);
    for i in 0..3 { let v = u(i, 9); e.add_at(v[0], v[1], v[2], d.g[i]); let v = u(i, i); e.add_at(v[0], v[1], v[2], I::p(0.5) * d.h[i]); for j in i + 1..3 { let v = u(i, j); e.add_at(v[0], v[1], v[2], d.h[i + j + 2]) } } e.add_at(1, 1, 1, d.cs);
    let mut f = T3::zero([3, 3, 3]); f.axpy(I::p(-c), &e); f.add_at(0, 0, 0, lam); for i in 0..3 { let v = u(i, 9); f.add_at(v[0], v[1], v[2], I::p(l[i])); let v = u(i, i); f.add_at(v[0], v[1], v[2], I::p(qq[i])); for j in i + 1..3 { let v = u(i, j); f.add_at(v[0], v[1], v[2], I::p(qq[i + j + 2])) } } f.mul(&e) }
fn mvalid(d: &Det, lam: I, l: [f64; 3], qq: [f64; 6], c: f64) -> bool { let s = qq.iter().fold(0., |a, b| up(a + b.abs())); let s = up(s + up(up(up(l[0].abs() + l[1].abs()) + l[2].abs()) + up(c * d.max().max(0.)))); lam.lo >= s }
fn minus(q: &Low, m: &T3) -> Low { let two = I::p(2.); let mut r = q.r; for i in 0..m.n[0] { for j in 0..m.n[1] { for l in 0..m.n[2] { if i + j + l >= 3 { r = up(r + m.get(i, j, l).m()) } } } }
    Low { a: q.a - m.get(0, 0, 0), g: [q.g[0] - m.get(1, 0, 0), q.g[1] - m.get(0, 1, 0), q.g[2] - m.get(0, 0, 1)], h: [q.h[0] - two * m.get(2, 0, 0), q.h[1] - two * m.get(0, 2, 0), q.h[2] - two * m.get(0, 0, 2), q.h[3] - m.get(1, 1, 0), q.h[4] - m.get(1, 0, 1), q.h[5] - m.get(0, 1, 1)], r } }
// heuristic multiplier data: l cancels the normal-tangential part of the Hessian of F - lam det, c lifts the normal curvature to kap
fn tune(q: &Low, d: &Det, lam: f64, kap: f64) -> ([f64; 3], f64) { let n = d.g.map(|v| v.mid()); let nn: f64 = n.iter().map(|v| v * v).sum(); let hm = |a: usize, b: usize| { let k = if a == b { a } else { a + b + 2 }; q.h[k].mid() - lam * d.h[k].mid() }; let mut hn = [0.; 3]; for a in 0..3 { for b in 0..3 { hn[a] += hm(a, b) * n[b] / nn } }
    let hnn: f64 = (0..3).map(|a| hn[a] * n[a]).sum::<f64>(); ([0, 1, 2].map(|a| hn[a] - hnn / nn * n[a]), ((kap - hnn) / (2. * nn)).max(0.)) }

// ---- local certificate: largest radius r (of a decreasing list) such that the Hessian of F-(lam-c det)det is positive definite on the box around the contact
const VTOL: f64 = 1e-11;
struct Loc { r: f64, lam: [f64; 2], quad: bool }
fn local(cm: &Common, cl: &Cell, j: usize, ct: &Contact, t: &T3, radii: &[f64]) -> Option<Loc> { assert!(t.rem == 0., "contact certificate from a truncated tensor"); let cc = ct.c.map(|i| cm.cen[i].0); let h0 = cm.cen[ct.c[0]].1; assert!(h0 == 0.0625 && ct.c.iter().all(|i| cm.cen[*i].1 == h0) && radii.iter().all(|r| *r <= h0)); let fine = |x: f64, r: f64| cl.gt(x, if x == 0. { 0. } else { r }, if x == 1. { 0. } else { r }, j);
    // lambda from the gradient at the exact contact (coordinates known to 1 ulp)
    // consistency gate (not a logical step of the proof): the forced equality F=0 must be visible in the imported numbers; catches shifted energies or damaged blocks
    { let q = low(t, cc.map(|x| fine(x, h0)), [h0; 3]); if !(q.a.lo <= VTOL && q.a.hi >= -VTOL && q.a.hi - q.a.lo <= VTOL) { return None } }
    let ti = [0, 1, 2].map(|i| if ct.ex[i] { I::p(cc[i]) } else { I::new(cc[i].next_down(), cc[i].next_up()) }); let mut lam = Z;
    for &r in radii { let s = up(r / h0); let tt = t.scaled(s); let rr = s * h0; assert!(rr >= r);   /* h0 = 2^-4: rr is exactly the half width of the scaled tensor, the same scale is used for G and det */ let d3 = [rr; 3]; let gg = cc.map(|x| fine(x, rr)); let q = low(&tt, gg, d3);
        // sign restrictions x in [0,1] (centre 0) or [-1,0] (centre 1)
        if ct.kind == "corner" { let mut ok = true; for i in 0..3 { let mut m = q.g[i].hi; for k in 0..3 { m = up(m + q.h[if k == i { k } else { i + k + 2 }].m()) } m = up(m + dhigh(&tt, &gg, rr, i)); ok &= m < 0. } if ok { return Some(Loc { r, lam: [0., 0.], quad: false }) } continue }
        let err = [0, 1, 2].map(|i| if ct.ex[i] { 0. } else { 1e-15 / rr }); let dom = cc.map(|x| if x == 0. { I::new(0., 1.) } else if x == 1. { I::new(-1., 0.) } else { I::new(-1., 1.) });
        let d = det(ti, d3, ct.sig); 
        if ct.kind == "interior" { let mut hs = q.h; for (k, (a, b)) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].into_iter().enumerate() { let e = d2high(&tt, &gg, rr, a, b); hs[k] = hs[k] + I::new(-e, e) } if pd3(&hs) { return Some(Loc { r, lam: [0., 0.], quad: false }) } if quad(&tt, &gg, rr, err, dom) { return Some(Loc { r, lam: [0., 0.], quad: true }) } continue }
        // boundary: gradient of F at the exact point, component 0 (nonzero det-derivative) defines lambda; the other components vanish by the forced equations
        let e = if ct.ex.iter().all(|x| *x) { Z } else { I::new(-1e-15, 1e-15) / I::p(rr) }; let mut gi = q.g[0]; for k in 0..3 { gi += q.h[if k == 0 { 0 } else { k + 2 }] * e } gi += I::p(dhigh(&tt, &gg, rr, 0)) * e; lam = gi / d.g[0]; if !(lam.lo > 0.) { return None }
        let hs0 = q.h.iter().map(|x| x.m()).fold(0., f64::max); for kap in [10., 1., 0.3, 0.1, 0.03, 0.01, 0.003, 0.001].map(|x| x * hs0) { let (l, c) = tune(&q, &d, lam.mid(), kap); if !mvalid(&d, lam, l, [0.; 6], c) { continue }
            for useq in [true, false] { let qq = if useq { divide(&tt, &gg, rr, &mpoly(&d, lam, l, [0.; 6], c), d.g.map(|v| v.mid())) } else { [0.; 6] };
            // x is measured from the float centre; the multiplier at the exact contact x=e (|e_i|<=1e-15/rr) is lam+l.e+q(e) and must equal the exact lambda, so the constant term is widened by |l.e|+|q(e)|
            let lam = if ct.ex.iter().all(|x| *x) { lam } else { let s = l.iter().chain(qq.iter()).fold(0., |a, b| up(a + b.abs())); let w = up(up(s * 1e-15) / rr) * 1.000001; lam + I::new(-w, w) };
            if !mvalid(&d, lam, l, qq, c) { continue } let m = mpoly(&d, lam, l, qq, c); let mut ph = T3::zero([tt.n[0].max(m.n[0]), tt.n[1].max(m.n[1]), tt.n[2].max(m.n[2])]); ph.axpy(I::p(1.), &tt); ph.axpy(I::p(-1.), &m);   // one tensor, so that cancellations between F and the multiplier are kept
            let mut hs = minus(&q, &m).h;
            for (k, (a, b)) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].into_iter().enumerate() { let e = d2high(&ph, &gg, rr, a, b); hs[k] = hs[k] + I::new(-e, e) }
            let qd = !pd3(&hs); if !qd || quad(&ph, &gg, rr, err, dom) { return Some(Loc { r, lam: [lam.lo, lam.hi], quad: qd }) } } } } None }
// second local certificate.  P(x) = ph(x) + sum_i g(c_i + d x_i)/3 has P = 0 and grad P = 0 at the exact contact x = e (|e_i| <= err).  With x = e + y and y = R z (R any invertible float matrix) the Taylor formula at the exact
// contact gives P = z' Q(z) z, where every monomial of degree >= 3 may be booked on any entry of Q that it contains: a term z_a^2 z_b on a weak direction a goes to the off-diagonal entry (a,b) as K z_a/2 instead of
// K z_b on the diagonal.  If every symmetric matrix in the enclosure of Q over the whole box is positive definite, P > 0 away from the contact.  (The Hessian test corresponds to booking everything on the diagonal.)
fn quad(ph: &T3, g: &[[I; 4]; 3], d: f64, err: [f64; 3], dom: [I; 3]) -> bool { assert!(ph.rem == 0. && ph.n.iter().all(|n| *n > 3) && err.iter().all(|e| *e >= 0. && *e < 1e-6)); let mut t = ph.clone(); for a in 0..3 { if err[a] > 0. { t = t.shift(a, I::new(-err[a], err[a])) } }
    let th = I::new(dn(1. / 3.), up(1. / 3.)); let half = I::p(0.5); let di = I::p(d); let ix = |a: usize, b: usize| if a == b { a } else { a + b + 2 }; let y = [0, 1, 2].map(|a| I::new(dn(dom[a].lo - err[a]), up(dom[a].hi + err[a])));
    let q2 = |a: usize| -> I { let o = I::new(-err[a], err[a]) * di; (g[a][2] + I::p(3.) * g[a][3] * o) * th * di * di }; let mut q = [t.get(2, 0, 0) + q2(0), t.get(0, 2, 0) + q2(1), t.get(0, 0, 2) + q2(2), half * t.get(1, 1, 0), half * t.get(1, 0, 1), half * t.get(0, 1, 1)];
    let mut hi = [0.; 3]; let mut cub: Vec<([usize; 3], I)> = vec![]; for i in 0..t.n[0] { for j in 0..t.n[1] { for l in 0..t.n[2] { let e = [i, j, l]; let k = i + j + l; if k < 3 { continue } let c = t.get(i, j, l);
        if k == 3 { let mut m = vec![]; for a in 0..3 { for _ in 0..e[a] { m.push(a) } } let c = if m[0] == m[2] { c + g[m[0]][3] * th * di * di * di } else { c }; cub.push(([m[0], m[1], m[2]], c)) }
        else { let a = (0..3).max_by_key(|a| e[*a]).unwrap(); assert!(e[a] >= 2); hi[a] = up(hi[a] + c.m()) } } } }      // |y^e| <= (1+err)^(k-2) y_a^2
    for a in 0..3 { let h = up(hi[a] * 1.001); q[a] = q[a] + I::new(-h, h) }
    let (ev, r) = jacobi(&q.map(|x| x.mid())); let r = r.map(|v| v.map(I::p)); // columns r[.][k], ascending eigenvalues
    let co = |a: usize, b: usize| -> I { let (a1, a2, b1, b2) = ((a + 1) % 3, (a + 2) % 3, (b + 1) % 3, (b + 2) % 3); r[a1][b1] * r[a2][b2] - r[a1][b2] * r[a2][b1] }; let det = r[0][0] * co(0, 0) + r[0][1] * co(0, 1) + r[0][2] * co(0, 2); if !(det.lo > 0.5 || det.hi < -0.5) { return false }
    let z = [0, 1, 2].map(|k| { let mut s = Z; for a in 0..3 { s += co(a, k) / det * y[a] } s }); let mut qz = [Z; 6]; for k in 0..3 { for l in k..3 { let mut s = Z; for a in 0..3 { for b in 0..3 { s += r[a][k] * q[ix(a, b)] * r[b][l] } } qz[ix(k, l)] = s } }
    let mut kz = std::collections::BTreeMap::<[usize; 3], I>::new(); for (m, c) in &cub { for a in 0..3 { for b in 0..3 { for e in 0..3 { let mut w = [a, b, e]; w.sort(); let v = *c * r[m[0]][a] * r[m[1]][b] * r[m[2]][e]; let o = kz.entry(w).or_insert(Z); *o = *o + v } } } }
    let _ = ev; for strong in [true, false] { let mut p = qz; for (w, c) in &kz { let (a, b, e) = (w[0], w[1], w[2]); if a == e { p[a] = p[a] + *c * z[a] } else if a < b && b < e { p[ix(1, 2)] = p[ix(1, 2)] + half * *c * z[0] } else { let (sq, si) = if a == b { (a, e) } else { (b, a) }; if sq < si && (strong || sq == 0) { p[ix(sq, si)] = p[ix(sq, si)] + half * *c * z[sq] } else { p[sq] = p[sq] + *c * z[si] } } } if pd3(&p) { return true } } false }
// eigenvalues (ascending) and eigenvectors (columns) of a symmetric 3x3 matrix, floating point (only a proposal for the coordinates)
fn jacobi(h: &[f64; 6]) -> ([f64; 3], [[f64; 3]; 3]) { let mut a = [[h[0], h[3], h[4]], [h[3], h[1], h[5]], [h[4], h[5], h[2]]]; let mut v = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]; for _ in 0..30 { for (p, q) in [(0, 1), (0, 2), (1, 2)] { if a[p][q] == 0. { continue } let th = (a[q][q] - a[p][p]) / (2. * a[p][q]); let t = if th >= 0. { 1. } else { -1. } / (th.abs() + (th * th + 1.).sqrt()); let c = 1. / (t * t + 1.).sqrt(); let s = t * c;
        for k in 0..3 { let (x, y) = (a[k][p], a[k][q]); a[k][p] = c * x - s * y; a[k][q] = s * x + c * y } for k in 0..3 { let (x, y) = (a[p][k], a[q][k]); a[p][k] = c * x - s * y; a[q][k] = s * x + c * y } for k in 0..3 { let (x, y) = (v[k][p], v[k][q]); v[k][p] = c * x - s * y; v[k][q] = s * x + c * y } } }
    let mut o = [0, 1, 2]; o.sort_by(|x: &usize, y: &usize| a[*x][*x].total_cmp(&a[*y][*y])); (o.map(|k| a[k][k]), v.map(|r| o.map(|k| r[k]))) }
// heuristic: quadratic q with (cubic part of F-M) = (n.x) q(x) + terms free of the dominant variable
fn divide(t: &T3, g: &[[I; 4]; 3], d: f64, m: &T3, n: [f64; 3]) -> [f64; 6] { let mut c = std::collections::HashMap::new(); for i in 0..4 { for j in 0..4 - i { let l = 3 - i - j; let mut v = t.get(i, j, l).mid() - m.get(i, j, l).mid(); for (a, e) in [i, j, l].iter().enumerate() { if *e == 3 { v += g[a][3].mid() * d * d * d / 3. } } c.insert([i, j, l], v); } }
    let i0 = (0..3).max_by(|a, b| n[*a].abs().partial_cmp(&n[*b].abs()).unwrap()).unwrap(); let mut q = [0.; 6]; for p in (1..4).rev() { let ks: Vec<[usize; 3]> = c.keys().cloned().filter(|k| k[i0] == p).collect(); for k in ks { let mut e = k; e[i0] -= 1; let f = c[&k] / n[i0]; let nz: Vec<usize> = (0..3).flat_map(|a| std::iter::repeat(a).take(e[a])).collect(); q[if nz[0] == nz[1] { nz[0] } else { nz[0] + nz[1] + 2 }] += f; for a in 0..3 { let mut z = e; z[a] += 1; *c.get_mut(&z).unwrap() -= f * n[a] } } } q }
fn dhigh(t: &T3, g: &[[I; 4]; 3], d: f64, ax: usize) -> f64 { let mut s = 0.; for i in 0..t.n[0] { for j in 0..t.n[1] { for l in 0..t.n[2] { if i + j + l >= 3 { s = up(s + up([i, j, l][ax] as f64 * t.get(i, j, l).m())) } } } } assert!(t.rem == 0.); up(s + up(up(g[ax][3].m() * d) * d) * d * 1.0000001) }
fn d2high(t: &T3, g: &[[I; 4]; 3], d: f64, a: usize, b: usize) -> f64 { assert!(t.n.iter().all(|n| *n > 3)); let mut s = 0.; for i in 0..t.n[0] { for j in 0..t.n[1] { for l in 0..t.n[2] { if i + j + l >= 3 { let e = [i, j, l]; let f = if a == b { (e[a] * e[a].saturating_sub(1)) as f64 } else { (e[a] * e[b]) as f64 }; let mut v = t.get(i, j, l); if a == b && e[a] == 3 && i + j + l == 3 { v = v + g[a][3] * I::p(d) * I::p(d) * I::p(d) * I::new(dn(1. / 3.), up(1. / 3.)) } s = up(s + up(f * v.m())) } } } } assert!(t.rem == 0.); s }
struct Node { t: T3, l: usize, i: [usize; 3] }
struct Ctx<'a> { cl: &'a Cell, j: usize, sig: f64, boxes: &'a [([f64; 3], [f64; 3])], maxl: usize, leaf: [u64; 5], nodes: u64, deep: usize, minlb: f64, fail: Vec<([f64; 3], f64, f64)> }
fn rec(x: &mut Ctx, nd: Node) { x.nodes += 1; let i = nd.i; if i[1] > i[0] || i[2] > i[1] { x.leaf[0] += 1; return } x.deep = x.deep.max(nd.l); let h = 0.5f64.powi(nd.l as i32 + 1); let c = i.map(|k| (2 * k + 1) as f64 * h); let d = det(c.map(I::p), [h; 3], x.sig);
    if d.max() < 0. { x.leaf[1] += 1; return } if x.boxes.iter().any(|(lo, hi)| (0..3).all(|k| c[k] - h >= lo[k] && c[k] + h <= hi[k])) { x.leaf[2] += 1; return }
    let g = [0, 1, 2].map(|k| if nd.l <= PL { x.cl.pyr[x.j][nd.l][i[k]] } else { x.cl.gt(c[k], h, h, x.j) }); let q = low(&nd.t, g, [h; 3]); let mut b = qmin(&q); if b > 0. { x.leaf[3] += 1; x.minlb = x.minlb.min(b); return }
    let gm = q.g.map(|v| v.mid()); let dm = d.g.map(|v| v.mid()); let nn: f64 = dm.iter().map(|v| v * v).sum(); let gn: f64 = (0..3).map(|k| gm[k] * dm[k]).sum(); if nn > 0. && gn > 0. { let lam = gn / nn; let hs = q.h.iter().map(|x| x.m()).fold(0., f64::max);
        for f in [1., 0.6] { let la = lam * f; for kap in [0.1 * hs, 0.] { let (mut l, mut cc) = tune(&q, &d, la, kap); let need = l.iter().map(|v| v.abs()).sum::<f64>() + cc * d.max().max(0.); if need > 0.99 * la { let z = 0.99 * la / need; l = l.map(|v| v * z); cc *= z } if !mvalid(&d, I::p(la), l, [0.; 6], cc) { continue } b = b.max(qmin(&minus(&q, &mpoly(&d, I::p(la), l, [0.; 6], cc)))); if b > 0. { x.leaf[4] += 1; x.minlb = x.minlb.min(b); return } } } }
    if nd.l >= x.maxl { if x.fail.len() < 20 { x.fail.push((c, h, b)) } else { x.fail.push(([0.; 3], 0., 0.)) } return } if x.fail.len() > 200 { return }
    for a in 0..2 { let ta = nd.t.half(0, if a == 1 { 1. } else { -1. }); for b in 0..2 { if 2 * i[1] + b > 2 * i[0] + a { x.leaf[0] += 1; continue } let tb = ta.half(1, if b == 1 { 1. } else { -1. }); for e in 0..2 { if 2 * i[2] + e > 2 * i[1] + b { x.leaf[0] += 1; continue } rec(x, Node { t: tb.half(2, if e == 1 { 1. } else { -1. }), l: nd.l + 1, i: [2 * i[0] + a, 2 * i[1] + b, 2 * i[2] + e] }) } } } }

fn par<R: Send, F: Fn(usize) -> R + Sync>(n: usize, th: usize, f: F) -> Vec<R> { let next = AtomicUsize::new(0); let out = Mutex::new((0..n).map(|_| None).collect::<Vec<Option<R>>>()); std::thread::scope(|s| { for _ in 0..th.min(n) { std::thread::Builder::new().stack_size(64 << 20).spawn_scoped(s, || loop { let i = next.fetch_add(1, SeqCst); if i >= n { break } let r = f(i); out.lock().unwrap()[i] = Some(r); }).unwrap(); } }); out.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect() }
fn main() { let mut ar: Vec<String> = std::env::args().collect(); let mut damage: Option<String> = None; let mut probe: Option<String> = None;
    if std::env::var_os("DAMAGE").is_some() || std::env::var_os("PROBE").is_some() { eprintln!("refused: DAMAGE/PROBE is set in the environment; use --control or --probe"); std::process::exit(3) }
    if ar.len() > 2 && ar[1].starts_with("--") { match ar[1].as_str() { "--control" => damage = Some(ar[2].clone()), "--probe" => probe = Some(ar[2].clone()), _ => { eprintln!("refused: unknown option {}", ar[1]); std::process::exit(3) } } ar.drain(1..3); } let control = damage.is_some();
    let t0 = std::time::Instant::now(); let mut cm = common(&ar[1]); let th: usize = ar[3].parse().unwrap(); let maxl: usize = ar[4].parse().unwrap(); let files = &ar[5..]; assert!(!files.is_empty()); let mut cells = par(files.len(), th, |i| Cell::read(&files[i], &cm));
    if let Some(s) = damage { let v: Vec<&str> = s.split(' ').collect(); let x: f64 = v[1].parse().unwrap(); for c in cells.iter_mut() { match v[0] { "et" => for e in c.et.iter_mut() { *e = *e + I::p(x) }, "block" => for j in 0..=c.d { c.a[j][3][0][0] = c.a[j][3][0][0] + I::p(x) }, "slope" => for j in 0..=c.d { c.et[j] = c.et[j] + I::p(x * (2. * j as f64 / c.d as f64 - 1.)) }, "drop" | "none" => {}, _ => panic!() } } if v[0] == "drop" { let k = x as usize; eprintln!("dropping contact {} {:?}", k, cm.con[k].c.map(|i| cm.cen[i].0)); cm.con.remove(k); } }
    let d = cells[0].d; assert!(cells.iter().all(|c| c.d == d)); let sg = [1., -1.]; let nodes = AtomicU64::new(0);
    // R_k tables on root cubes and at contacts (independent of p)
    let roots: Vec<[usize; 3]> = (0..8).flat_map(|a| (0..=a).flat_map(move |b| (0..=b).map(move |c| [a, b, c]))).collect(); let rroot = par(roots.len() * 2, th, |i| rk_local(&cm, roots[i / 2], sg[i % 2])); let rcon = par(cm.con.len(), th, |i| rk_local(&cm, cm.con[i].c, cm.con[i].sig));
    if let Some(f) = probe { let t = std::fs::read_to_string(&f).unwrap(); let mut t = Tok { it: t.split_ascii_whitespace() }; let n = t.u(); let q: Vec<(usize, usize, [f64; 3])> = (0..n).map(|_| (t.u(), t.u(), [t.f(), t.f(), t.f()])).collect();
        let r = par(n * (d + 1), th, |x| { let (ci, s, u) = q[x / (d + 1)]; let j = x % (d + 1); let k = u.map(|v| ((v * 8.) as usize).min(7)); let rk = rk_local(&cm, k, sg[s]); let mut nd = tensor(&cm, &cells[ci], j, k, &rk, 1e-15); let mut c = k.map(|a| (2 * a + 1) as f64 / 16.); let mut h = 0.0625; for l in 0..12 { h *= 0.5; for a in 0..3 { let s = if u[a] >= c[a] { 1. } else { -1. }; nd = nd.half(a, s); c[a] += s * h } let _ = l; }
            let g = [0, 1, 2].map(|a| cells[ci].gt(c[a], h, h, j)); let q = low(&nd, g, [h; 3]); let x = [0, 1, 2].map(|a| (I::p(u[a]) - I::p(c[a])) / I::p(h)); let mut v = q.a + I::new(-q.r, q.r); for a in 0..3 { v += q.g[a] * x[a] + I::p(0.5) * q.h[a] * x[a] * x[a] } for (a, b) in [(0, 1), (0, 2), (1, 2)] { v += q.h[a + b + 2] * x[a] * x[b] } (v.lo, v.hi) });
        let mut o = String::new(); for x in r { writeln!(o, "{:e} {:e}", x.0, x.1).unwrap() } std::fs::write(&ar[2], o).unwrap(); return }
    let radii: Vec<f64> = (0..80).map(|i| 0.0625 * 0.85f64.powi(i)).collect(); let nj = d + 1;
    // a contact with a zero entry belongs to both sign sectors: the sector -1 copy uses R_k(a,b,-c)
    let mut lc: Vec<(usize, f64)> = vec![]; for (i, c) in cm.con.iter().enumerate() { lc.push((i, c.sig)); if cm.cen[c.c[2]].0 == 0. { lc.push((i, -c.sig)) } } let rcon2 = par(lc.len(), th, |i| if lc[i].1 == cm.con[lc[i].0].sig { None } else { Some(rk_local(&cm, cm.con[lc[i].0].c, lc[i].1)) }); let nl = lc.len();
    let loc = par(cells.len() * nj * nl, th, |x| { let (ci, j, i) = (x / nj / nl, x / nl % nj, x % nl); let (k, s) = lc[i]; let c = &cm.con[k]; let t = tensor(&cm, &cells[ci], j, c.c, rcon2[i].as_ref().unwrap_or(&rcon[k]), 0.); assert!(t.rem == 0.);   /* only exact zero slices are dropped here */ let ct = Contact { sig: s, kind: c.kind.clone(), c: c.c, ex: c.ex }; local(&cm, &cells[ci], j, &ct, &t, &radii) });
    eprintln!("local certificates done {:.1}s", t0.elapsed().as_secs_f64()); let mut js = String::from("{\n\"cells\":[\n"); let mut allok = true; let mut lbox: Vec<Vec<([f64; 3], [f64; 3])>> = vec![]; let mut lines: Vec<String> = vec![];
    for ci in 0..cells.len() { let mut l2 = vec![vec![], vec![]]; let mut s = String::new(); for i in 0..nl { let v: Vec<&Option<Loc>> = (0..nj).map(|j| &loc[(ci * nj + j) * nl + i]).collect(); let (k, sig) = lc[i]; let cc = cm.con[k].c.map(|a| cm.cen[a].0); let ok = v.iter().all(|x| x.is_some()); let r = if ok { v.iter().map(|x| x.as_ref().unwrap().r).fold(1., f64::min) } else { 0. };
            if !ok { allok = false; eprintln!("cell {} contact {:?} sector {}: local certificate FAILED", ci, cc, sig) } else { // closed box used by the tree = certified box shrunk by CERR (> distance of the float centre from the exact contact + rounding); a cube is discarded only if the CLOSED cube lies in it.  Nonzero coordinates stay positive, so F is polynomial in |x| there; at x = 0 the box is one-sided [0,r]
                const CERR: f64 = 4.5e-16; assert!(cc.iter().all(|x| *x == 0. || x - r > 0.) && r > 1e-9); let lo = cc.map(|x| if x == 0. { 0. } else { up(up(x - r) + CERR) }); let hi = cc.map(|x| if x == 1. { 1. } else { dn(dn(x + r) - CERR) }); let si = if sig > 0. { 0 } else { 1 };
                for p in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] { let b = (p.map(|k| lo[k]), p.map(|k| hi[k])); if !l2[si].contains(&b) { l2[si].push(b) } } }
            let lam: Vec<f64> = v.iter().filter_map(|x| x.as_ref().map(|y| y.lam[0])).collect(); write!(s, "{}{{\"triple\":[{},{},{}],\"sector\":{},\"kind\":\"{}\",\"radius\":{:e},\"quadratic_form_certificates\":{},\"min_lambda\":{:e}}}", if i > 0 { "," } else { "" }, cc[0], cc[1], cc[2], sig, cm.con[k].kind, r, v.iter().filter(|x| x.as_ref().map_or(false, |y| y.quad)).count(), lam.iter().cloned().fold(f64::MAX, f64::min)).unwrap(); }
        lbox.extend(l2); lines.push(s) }
    let nr = roots.len(); let res = if allok { par(cells.len() * 2 * nj * nr, th, |x| { let (ci, s, j, r) = (x / nr / nj / 2, x / nr / nj % 2, x / nr % nj, x % nr); let mut c = Ctx { cl: &cells[ci], j, sig: sg[s], boxes: &lbox[2 * ci + s], maxl, leaf: [0; 5], nodes: 0, deep: 0, minlb: f64::MAX, fail: vec![] }; let h = 0.0625; let ce = roots[r].map(|k| (2 * k + 1) as f64 * h);
        if det(ce.map(I::p), [h; 3], sg[s]).max() < 0. { c.leaf[1] += 1; c.nodes = 1 } else { let t = tensor(&cm, &cells[ci], j, roots[r], &rroot[2 * r + s], 1e-15); rec(&mut c, Node { t, l: 3, i: roots[r] }) } nodes.fetch_add(c.nodes, SeqCst); (c.nodes, c.deep, c.leaf, c.minlb, c.fail) }) } else { vec![] }; let locok = allok;
    for ci in 0..cells.len() { let mut tot = 0; let mut deep = 0; let mut leaf = [0u64; 5]; let mut mn = f64::MAX; let mut nf = 0; let mut ex = String::new(); if locok { for x in ci * 2 * nj * nr..(ci + 1) * 2 * nj * nr { let r = &res[x]; tot += r.0; deep = deep.max(r.1); for k in 0..5 { leaf[k] += r.2[k] } mn = mn.min(r.3); nf += r.4.len(); if r.4.len() > 0 && ex.len() < 400 { write!(ex, " s{} j{} {:?}", sg[x / nr / nj % 2], x / nr % nj, r.4[0]).unwrap() } } }
        let ok = locok && nf == 0; if nf > 0 { eprintln!("cell {}: {} unresolved boxes, e.g.{}", ci, nf, ex) } let rm = lines[ci].split("\"radius\":").skip(1).map(|s| s.split(',').next().unwrap().parse::<f64>().unwrap()).fold(1., f64::min);
        eprintln!("{} ok={} boxes={} depth={} leaves(sym,det<0,local,taylor,taylor+multiplier)={:?} min leaf bound {:.2e} min local radius {:.2e}", files[ci], ok, tot, deep, leaf, mn, rm);
        write!(js, "{}{{\"file\":\"{}\",\"verified\":{},\"boxes\":{},\"max_level\":{},\"leaves\":{:?},\"min_leaf_bound\":{:e},\"unresolved\":{},\"local\":[{}]}}", if ci > 0 { ",\n" } else { "" }, files[ci].replace('\\', "/"), ok && !control, tot, deep, leaf, mn, nf, lines[ci]).unwrap(); allok &= nf == 0; }
    write!(js, "],\n\"mode\":\"{}\",\"verified\":{},\"control_accepted\":{},\"total_boxes\":{},\"seconds\":{:.1}}}\n", if control { "control" } else { "proof" }, allok && !control, if control { allok.to_string() } else { "null".into() }, nodes.load(SeqCst), t0.elapsed().as_secs_f64()).unwrap(); std::fs::write(&ar[2], js).unwrap(); println!("{}={} boxes={} time={:.1}s", if control { "control_accepted" } else { "verified" }, allok, nodes.load(SeqCst), t0.elapsed().as_secs_f64()); std::process::exit(match (control, allok) { (false, true) => 0, (false, false) => 1, (true, true) => 10, (true, false) => 11 }) }

// rustc --edition 2021 -C opt-level=2 --test -o bb_test.exe main.rs && ./bb_test.exe
#[cfg(test)] mod tests { use super::*;
    fn cst(n: [usize; 3], v: f64) -> T3 { let mut t = T3::zero(n); t.add_at(0, 0, 0, I::p(v)); t }
    #[test] fn underflow_is_not_zero() { let x = f64::from_bits(1); assert!(dn0(x, 0.5) < 0. && up0(x, 0.5) > 0. && dn0(-x, 0.5) < 0. && up0(-x, 0.5) > 0. && dn0(0., 0.5) == 0. && up0(0., 0.5) == 0. && dn0(3., 0.5) == 1.5);
        let mut t = T3::zero([4, 4, 4]); t.add_at(0, 0, 0, I::p(1.)); let k = t.ix(1, 0, 0); t.lo[k] = -x; t.hi[k] = x; let h = t.half(0, 1.); assert!(h.lo[h.ix(1, 0, 0)] < 0. && h.hi[h.ix(1, 0, 0)] > 0.); }
    #[test] #[should_panic(expected = "does not propagate")] fn mul_refuses_remainder() { let mut a = cst([1, 1, 1], 1.); a.rem = 1e-3; let b = cst([1, 1, 1], 1.); a.mul(&b); }
    #[test] #[should_panic(expected = "does not propagate")] fn axpy_refuses_remainder() { let mut a = cst([1, 1, 1], 1.); let mut b = cst([1, 1, 1], 1.); b.rem = 1e-3; a.axpy(I::p(1.), &b); }
    #[test] #[should_panic(expected = "shape")] fn axpy_refuses_larger() { let mut a = cst([2, 2, 2], 1.); let b = cst([3, 2, 2], 1.); a.axpy(I::p(1.), &b); }
    #[test] #[should_panic(expected = "not finite")] fn input_finite() { let mut t = Tok { it: "inf".split_ascii_whitespace() }; t.f(); }
    #[test] #[should_panic(expected = "not finite")] fn tensor_finite() { let mut t = T3::zero([2, 2, 2]); t.lo[1] = f64::NAN; t.sane(); }
    // Channel V counterexample: 1e-16 x^2 - 9e-16 x^10 + y^2 + z^2 loses its negative part in trunc; the truncated tensor carries rem > 0 and the contact routines refuse it
    fn trap() -> T3 { let mut t = T3::zero([11, 4, 4]); t.add_at(2, 0, 0, I::p(1e-16)); t.add_at(10, 0, 0, I::p(-9e-16)); t.add_at(0, 2, 0, I::p(1.)); t.add_at(0, 0, 2, I::p(1.)); t.trunc(0, 1e-15); assert!(t.n[0] < 11 && t.rem >= 9e-16); t }
    #[test] fn truncated_value_bound_is_kept() { let q = low(&trap(), [[Z; 4]; 3], [1.; 3]); assert!(q.a.lo - q.r <= -8e-16 && qmin(&q) < 0.); }
    #[test] #[should_panic(expected = "truncated tensor")] fn contact_refuses_truncated() { let cm = Common { k: 0, n: 0, dim: vec![], rk: vec![], cen: vec![(0., 0.0625)], b: vec![], con: vec![] }; let cl = Cell { d: 0, et: vec![], a: vec![], ns: 1, sh: 3, g: vec![], g0: vec![], pyr: vec![] }; let ct = Contact { sig: 1., kind: "interior".into(), c: [0; 3], ex: [true; 3] }; local(&cm, &cl, 0, &ct, &trap(), &[0.01]); }
    #[test] #[should_panic(expected = "rem == 0")] fn hessian_tail_refuses_truncated() { let mut t = T3::zero([4, 4, 4]); t.rem = 1e-16; d2high(&t, &[[Z; 4]; 3], 1., 0, 0); }
    // P = y0^2 + eps y1^2 + k y0 y1^2: positive for |y| <= 1 iff ... the Hessian test needs |k| < eps, the quadratic form certificate only k^2/4 < eps
    fn weak(eps: f64, k: f64, c3: f64) -> T3 { let mut t = T3::zero([4, 4, 4]); t.add_at(2, 0, 0, I::p(1.)); t.add_at(0, 2, 0, I::p(eps)); t.add_at(0, 0, 2, I::p(1.)); t.add_at(1, 2, 0, I::p(k)); t.add_at(0, 3, 0, I::p(c3)); t }
    #[test] fn quad_accepts_and_rejects() { let g = [[Z; 4]; 3]; let b = [I::new(-1., 1.); 3]; assert!(quad(&weak(1e-3, 0.05, 0.), &g, 1., [0.; 3], b)); assert!(quad(&weak(1e-3, 0.05, 0.), &g, 1., [1e-9; 3], b)); assert!(!quad(&weak(1e-3, 0.07, 0.), &g, 1., [0.; 3], b));   // 0.07^2/4 > 1e-3 and P(-0.035,1,0) < 0
        assert!(!quad(&weak(1e-3, 0., 1.1e-3), &g, 1., [0.; 3], b)); assert!(quad(&weak(1e-3, 0., 0.9e-3), &g, 1., [0.; 3], b)); assert!(quad(&weak(1e-3, 0., 1.1e-3), &g, 1., [0.; 3], [b[0], I::new(0., 1.), b[2]])); assert!(!quad(&weak(-1e-9, 0., 0.), &g, 1., [0.; 3], b)); }
    // random polynomials: whenever quad() accepts, the polynomial is positive on a random sample of the box
    #[test] fn quad_never_accepts_negative() { let mut s = 88172645463325252u64; let mut rn = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 52) as f64 - 1. }; let (mut acc, mut neg) = (0, 0); for _ in 0..4000 { let mut t = T3::zero([5, 5, 5]); for i in 0..5 { for j in 0..5 { for l in 0..5 { let k = i + j + l; if k >= 2 && k <= 4 { let sc = [1., 0.3, 0.03][k - 2]; t.add_at(i, j, l, I::p(sc * rn())) } } } } for (a, w) in [([2, 0, 0], 1.5), ([0, 2, 0], 0.7), ([0, 0, 2], 1.)] { t.add_at(a[0], a[1], a[2], I::p(w)) }
            let ok = quad(&t, &[[Z; 4]; 3], 1., [0.; 3], [I::new(-1., 1.); 3]); let mut mn = f64::MAX; for _ in 0..300 { let y = [rn(), rn(), rn()]; let mut v = 0.; for i in 0..5 { for j in 0..5 { for l in 0..5 { v += t.get(i, j, l).lo * y[0].powi(i as i32) * y[1].powi(j as i32) * y[2].powi(l as i32) } } } mn = mn.min(v / (y[0] * y[0] + y[1] * y[1] + y[2] * y[2])) } if ok { acc += 1; assert!(mn > 0.) } if mn < 0. { neg += 1 } } assert!(acc > 100 && neg > 100, "{} {}", acc, neg); }
    // shift: value of the shifted tensor at y equals the value at e + y
    #[test] fn shift_is_exact() { let mut t = T3::zero([4, 3, 5]); for i in 0..4 { for j in 0..3 { for l in 0..5 { t.add_at(i, j, l, I::p((i * 7 + j * 3 + l) as f64 % 5. - 2.)) } } } for ax in 0..3 { let e = 0.25; let s = t.shift(ax, I::p(e)); let y = [0.5, -0.75, 0.25]; let mut x = y; x[ax] += e; let ev = |t: &T3, x: [f64; 3], hi: bool| { let mut v = 0.; for i in 0..4 { for j in 0..3 { for l in 0..5 { let c = t.get(i, j, l); v += if hi { c.hi } else { c.lo } * x[0].powi(i as i32) * x[1].powi(j as i32) * x[2].powi(l as i32) } } } v }; assert!((ev(&s, y, true) - ev(&t, x, true)).abs() < 1e-12 && (ev(&s, y, false) - ev(&t, x, false)).abs() < 1e-12) } }
}
