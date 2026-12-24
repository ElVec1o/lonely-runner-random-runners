// testsa.rs -- numerical checks of Section 8, 2026-12-24. Request 1/2/3 blocks below.
// ML via ml_standard.rs copy (module mls) and ml_fast (same candidate set t=k/L, L=v_i+v_j, k in 1..=L/2 by the
// symmetry t -> 1-t, incumbent early break); ml_lt = threshold scan with early exit. Cross-checked by `xcheck`.
// Usage: testsa xcheck | a NS | b | c | req2 | req3a | req3b      (env THREADS, default 3)
#![allow(clippy::needless_range_loop)]
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
#[path = "ml_standard.rs"]
#[allow(dead_code)]
mod mls;

const OUT: &str = "results_testsa/";

fn gcd(a: u64, b: u64) -> u64 { let (mut a, mut b) = (a, b); while b != 0 { let t = a % b; a = b; b = t; } a }
fn gcd128(a: i128, b: i128) -> i128 { let (mut a, mut b) = (a.abs(), b.abs()); while b != 0 { let t = a % b; a = b; b = t; } a }

struct Sm(u64);
impl Sm {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 { self.next() % n }
}
fn mix(a: u64, b: u64, c: u64) -> u64 { let mut s = Sm(a ^ b.wrapping_mul(0x1234567) ^ c.wrapping_mul(0x9876543210)); s.next(); s.next() }
fn subset(r: &mut Sm, n: usize, big: u64) -> Vec<u64> {
    let mut v: Vec<u64> = Vec::with_capacity(n);
    while v.len() < n { let x = 1 + r.below(big); if !v.contains(&x) { v.push(x); } }
    v.sort(); v
}

fn threads() -> usize { std::env::var("THREADS").ok().and_then(|s| s.parse().ok()).unwrap_or(3) }
fn par<R: Send, F: Fn(usize) -> R + Sync>(n: usize, f: F) -> Vec<R> {
    let ctr = AtomicUsize::new(0);
    let res: Mutex<Vec<(usize, R)>> = Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..threads() {
            s.spawn(|| loop {
                let i = ctr.fetch_add(1, Ordering::SeqCst);
                if i >= n { break; }
                let r = f(i);
                res.lock().unwrap().push((i, r));
            });
        }
    });
    let mut v = res.into_inner().unwrap();
    v.sort_by_key(|x| x.0);
    v.into_iter().map(|x| x.1).collect()
}

fn lset(v: &[u64]) -> Vec<u64> {
    let mut ls: Vec<u64> = Vec::with_capacity(10);
    for i in 0..v.len() { for j in i..v.len() { ls.push(v[i] + v[j]); } }
    ls.sort(); ls.dedup(); ls
}
/// exact ML, reduced (num, den)
fn ml_fast(v: &[u64]) -> (u64, u64) {
    let (mut bn, mut bd) = (0u64, 1u64);
    for l in lset(v) {
        for k in 1..=l / 2 {
            let mut m = l; let mut dead = false;
            for &x in v {
                let r = (x * k) % l; let d = if r < l - r { r } else { l - r };
                if d < m { m = d; if m * bd <= bn * l { dead = true; break; } }
            }
            if !dead && m * bd > bn * l { bn = m; bd = l; }
        }
    }
    let g = gcd(bn, bd).max(1); (bn / g, bd / g)
}
/// ML(v) < p/q  (strict), threshold scan with early exit, integers only
fn ml_lt(v: &[u64], p: u64, q: u64) -> bool {
    for l in lset(v) {
        for k in 1..=l / 2 {
            let mut ok = true;
            for &x in v {
                let r = (x * k) % l; let d = if r < l - r { r } else { l - r };
                if d * q < p * l { ok = false; break; }
            }
            if ok { return false; }
        }
    }
    true
}
fn lt(a: (u64, u64), p: u64, q: u64) -> bool { a.0 * q < p * a.1 }
fn fl(a: (u64, u64)) -> f64 { a.0 as f64 / a.1 as f64 }
fn vs(v: &[u64]) -> String { v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",") }

fn xcheck() {
    let mut bad = 0; let mut tot = 0;
    let ths: [(u64, u64); 9] = [(1, 4), (26, 100), (3, 10), (1, 3), (7, 20), (41, 100), (49, 100), (8, 25), (1, 2)];
    for (si, &(n, big)) in [(2usize, 30u64), (3, 40), (3, 200), (4, 40), (4, 120), (2, 500)].iter().enumerate() {
        let mut r = Sm(mix(777, si as u64, 1));
        for _ in 0..10000 / 6 + 1 {
            let v = subset(&mut r, n, big);
            let ((a, b), _) = mls::ml(&v);
            let (a, b) = (a as u64, b as u64);
            let f = ml_fast(&v);
            tot += 1;
            if f != (a, b) { bad += 1; println!("MISMATCH fast {:?} std {}/{} fast {:?}", v, a, b, f); }
            for &(p, q) in &ths {
                let t = ml_lt(&v, p, q); let e = a * q < p * b;
                if t != e { bad += 1; println!("MISMATCH lt {:?} {}/{} th {}/{}", v, a, b, p, q); }
            }
        }
    }
    println!("xcheck: {} random sets (n=2,3,4; N up to 500), ml_fast and ml_lt(9 thresholds) vs ml_standard: {} mismatches", tot, bad);
}

// ---------------- request 1 ----------------
const DA: [(u64, u64, &str); 6] = [(26, 100, "0.26"), (3, 10, "0.30"), (1, 3, "1/3"), (7, 20, "0.35"), (41, 100, "0.41"), (49, 100, "0.49")];
fn job_a(ns: &[usize], samples_n4: usize) {
    let fname = format!("{}req1_A_n{}.tsv", OUT, ns.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(""));
    let mut f = std::fs::File::create(&fname).unwrap();
    writeln!(f, "n\tN\tdelta\tsamples\thits\tN*hits/samples\tN^2*hits/samples").unwrap();
    for &n in ns {
        for &big in &[250u64, 500, 1000, 2000, 4000] {
            let samples = if n == 4 { samples_n4 } else { 1_000_000 };
            let chunk = 10_000usize; let nch = samples / chunk;
            let t0 = std::time::Instant::now();
            let res = par(nch, |c| {
                let mut r = Sm(mix(20261224, (n as u64) << 32 | big, c as u64));
                let mut h = [0u64; 6];
                for _ in 0..chunk {
                    let v = subset(&mut r, n, big);
                    let m = ml_fast(&v);
                    for (i, d) in DA.iter().enumerate() { if lt(m, d.0, d.1) { h[i] += 1; } }
                }
                h
            });
            let mut h = [0u64; 6];
            for r in &res { for i in 0..6 { h[i] += r[i]; } }
            let s = (nch * chunk) as f64;
            for (i, d) in DA.iter().enumerate() {
                writeln!(f, "{}\t{}\t{}\t{}\t{}\t{:.5}\t{:.4}", n, big, d.2, nch * chunk, h[i], big as f64 * h[i] as f64 / s, (big * big) as f64 * h[i] as f64 / s).unwrap();
            }
            f.flush().unwrap();
            println!("A n={} N={} done {:.1}s", n, big, t0.elapsed().as_secs_f64());
        }
    }
}

fn binom3(n: u64) -> f64 { (n * (n - 1) * (n - 2)) as f64 / 6.0 }
fn job_b() {
    let ds: [(u64, u64, &str); 7] = [(1, 4, "1/4"), (26, 100, "0.26"), (28, 100, "0.28"), (3, 10, "0.30"), (1, 3, "1/3"), (7, 20, "0.35"), (41, 100, "0.41")];
    let mut f = std::fs::File::create(format!("{}req1_B.tsv", OUT)).unwrap();
    writeln!(f, "N\tdelta\tcount\tC(N,3)\tN*count/C\tN^2*count/C").unwrap();
    for &big in &[100u64, 200, 300] {
        let res = par((big - 2) as usize, |idx| {
            let u3 = big - idx as u64;
            let mut cnt = [0u64; 7]; let mut prim: Vec<(u64, u64, u64, (u64, u64))> = vec![];
            for u1 in 1..u3 { for u2 in u1 + 1..u3 {
                let v = [u1, u2, u3];
                if !ml_lt(&v, 41, 100) { continue; }
                let m = ml_fast(&v);
                for (i, d) in ds.iter().enumerate() { if lt(m, d.0, d.1) { cnt[i] += 1; } }
                if lt(m, 3, 10) && gcd(gcd(u1, u2), u3) == 1 { prim.push((u1, u2, u3, m)); }
            } }
            (cnt, prim)
        });
        let mut cnt = [0u64; 7]; let mut prim = vec![];
        for (c, p) in res { for i in 0..7 { cnt[i] += c[i]; } prim.extend(p); }
        let c3 = binom3(big);
        for (i, d) in ds.iter().enumerate() {
            writeln!(f, "{}\t{}\t{}\t{:.0}\t{:.5}\t{:.4}", big, d.2, cnt[i], c3, big as f64 * cnt[i] as f64 / c3, (big * big) as f64 * cnt[i] as f64 / c3).unwrap();
        }
        println!("B N={} counts {:?}", big, cnt);
        if big == 300 {
            prim.sort_by(|a, b| (a.3 .0 * b.3 .1).cmp(&(b.3 .0 * a.3 .1)).then(a.2.cmp(&b.2)).then(a.1.cmp(&b.1)));
            let mut g = std::fs::File::create(format!("{}req1_B_primitive_lt030_N300.tsv", OUT)).unwrap();
            writeln!(g, "u1\tu2\tu3\tML\tML_float").unwrap();
            for p in &prim { writeln!(g, "{}\t{}\t{}\t{}/{}\t{:.6}", p.0, p.1, p.2, p.3 .0, p.3 .1, fl(p.3)).unwrap(); }
            println!("B primitive ML<0.30 at N=300: {} sets", prim.len());
        }
    }
}

// --- relations for 4-sets (job C)
#[derive(Clone, Copy)]
struct Q(i128, i128);
fn qn(n: i128, d: i128) -> Q { let g = gcd128(n, d).max(1); let s = if d < 0 { -1 } else { 1 }; Q(s * n / g, s * d / g) }
fn qsub(a: Q, b: Q) -> Q { qn(a.0 * b.1 - b.0 * a.1, a.1 * b.1) }
fn qmul(a: Q, b: Q) -> Q { qn(a.0 * b.0, a.1 * b.1) }
fn qdiv(a: Q, b: Q) -> Q { qn(a.0 * b.1, a.1 * b.0) }
fn rref2(rows: &[[i64; 4]; 2]) -> [[Q; 4]; 2] {
    let mut m = [[Q(0, 1); 4]; 2];
    for i in 0..2 { for j in 0..4 { m[i][j] = Q(rows[i][j] as i128, 1); } }
    let p1 = (0..4).find(|&j| m[0][j].0 != 0 || m[1][j].0 != 0).unwrap();
    if m[0][p1].0 == 0 { m.swap(0, 1); }
    let d = m[0][p1]; for j in 0..4 { m[0][j] = qdiv(m[0][j], d); }
    let f = m[1][p1]; for j in 0..4 { m[1][j] = qsub(m[1][j], qmul(f, m[0][j])); }
    let p2 = (0..4).find(|&j| m[1][j].0 != 0).expect("dependent rows");
    let d = m[1][p2]; for j in 0..4 { m[1][j] = qdiv(m[1][j], d); }
    let f = m[0][p2]; for j in 0..4 { m[0][j] = qsub(m[0][j], qmul(f, m[1][j])); }
    m
}
fn qs(q: Q) -> String { if q.1 == 1 { format!("{}", q.0) } else { format!("{}/{}", q.0, q.1) } }
fn key_of(m: &[[Q; 4]; 2]) -> String {
    format!("[{}]|[{}]", m[0].iter().map(|&q| qs(q)).collect::<Vec<_>>().join(" "), m[1].iter().map(|&q| qs(q)).collect::<Vec<_>>().join(" "))
}
fn lcm128(a: i128, b: i128) -> i128 { a / gcd128(a, b) * b }
/// saturated lattice Z^4 cap span, as two echelon basis vectors
fn saturated(m: &[[Q; 4]; 2]) -> String {
    let p1 = (0..4).find(|&j| m[0][j].0 == 1 && m[1][j].0 == 0).unwrap();
    let p2 = (0..4).find(|&j| m[1][j].0 == 1 && m[0][j].0 == 0 && j != p1).unwrap();
    let mut d = 1i128; for i in 0..2 { for j in 0..4 { d = lcm128(d, m[i][j].1); } }
    let np: Vec<usize> = (0..4).filter(|&j| j != p1 && j != p2).collect();
    let ok = |a: i128, b: i128| np.iter().all(|&c| { let x = a * m[0][c].0 * (d / m[0][c].1) + b * m[1][c].0 * (d / m[1][c].1); x % d == 0 });
    let c = (1..=d).find(|&b| ok(0, b)).unwrap();
    let mut aa = 0; let mut bb = 0;
    'o: for a in 1..=d { for b in 0..c { if ok(a, b) { aa = a; bb = b; break 'o; } } }
    let v1: Vec<i128> = (0..4).map(|j| (aa * m[0][j].0 * (d / m[0][j].1) + bb * m[1][j].0 * (d / m[1][j].1)) / d).collect();
    let v2: Vec<i128> = (0..4).map(|j| c * m[1][j].0 * (d / m[1][j].1) / d).collect();
    format!("{:?} {:?}", v1, v2)
}
fn relations4(v: &[u64], maxn: i64) -> Vec<[i64; 4]> {
    let w: Vec<i64> = v.iter().map(|&x| x as i64).collect();
    let mut out = vec![];
    for k1 in -maxn..=maxn { let r1 = maxn - k1.abs();
        for k2 in -r1..=r1 { let r2 = r1 - k2.abs();
            for k3 in -r2..=r2 {
                let s = k1 * w[0] + k2 * w[1] + k3 * w[2];
                if s % w[3] != 0 { continue; }
                let k4 = -s / w[3];
                let nm = k1.abs() + k2.abs() + k3.abs() + k4.abs();
                if nm > maxn || nm == 0 { continue; }
                let k = [k1, k2, k3, k4];
                let first = k.iter().find(|&&x| x != 0).unwrap();
                if *first < 0 { continue; }
                out.push(k);
            } } }
    out.sort_by_key(|k| (k.iter().map(|x| x.abs()).sum::<i64>(), *k));
    out
}
fn perms4() -> Vec<[usize; 4]> {
    let mut o = vec![];
    for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 {
        if a != b && a != c && a != d && b != c && b != d && c != d { o.push([a, b, c, d]); } } } } }
    o
}
fn rank2(a: &[i64; 4], b: &[i64; 4]) -> bool { (0..4).any(|i| (i + 1..4).any(|j| a[i] * b[j] - a[j] * b[i] != 0)) }

fn job_c() {
    let mut f = std::fs::File::create(format!("{}req1_C_mc.tsv", OUT)).unwrap();
    writeln!(f, "N\tsamples\thits\tfraction\tN^2*fraction").unwrap();
    for &big in &[100u64, 200, 400] {
        let nch = 100; let chunk = 10_000;
        let res = par(nch, |c| { let mut r = Sm(mix(20261224, 4000 + big, c as u64)); let mut h = 0u64;
            for _ in 0..chunk { let v = subset(&mut r, 4, big); if ml_lt(&v, 1, 4) { h += 1; } } h });
        let h: u64 = res.iter().sum(); let s = (nch * chunk) as f64;
        writeln!(f, "{}\t{}\t{}\t{:.3e}\t{:.4}", big, nch * chunk, h, h as f64 / s, (big * big) as f64 * h as f64 / s).unwrap();
        println!("C MC N={} hits {} N^2*P={:.4}", big, h, (big * big) as f64 * h as f64 / s);
    }
    // exhaustive N=200
    let big = 200u64;
    let res = par((big - 3) as usize, |idx| {
        let u4 = big - idx as u64; let mut out: Vec<[u64; 4]> = vec![];
        for u1 in 1..u4 { for u2 in u1 + 1..u4 { for u3 in u2 + 1..u4 {
            let v = [u1, u2, u3, u4]; if ml_lt(&v, 1, 4) { out.push(v); } } } }
        out
    });
    let mut bad: Vec<[u64; 4]> = res.into_iter().flatten().collect();
    bad.sort();
    let c4 = (big * (big - 1) * (big - 2) * (big - 3)) as f64 / 24.0;
    println!("C exhaustive N=200: {} bad 4-sets of {:.0}; N^2*frac = {:.4}", bad.len(), c4, 40000.0 * bad.len() as f64 / c4);
    let perms = perms4();
    let mut g = std::fs::File::create(format!("{}req1_C_bad4_N200.tsv", OUT)).unwrap();
    writeln!(g, "set\tML\tgcd\tnorm1\trel1\trel2\tsorted_subspace_RREF\tpattern(x3=x1+x2&x4=2x1+x2 | x4=x1+2x2)").unwrap();
    use std::collections::HashMap;
    let mut grp: HashMap<String, (usize, String, Vec<String>)> = HashMap::new();
    let mut orb: HashMap<String, (usize, Vec<String>)> = HashMap::new();
    let mut orbcache: HashMap<String, String> = HashMap::new();
    let (mut npat, mut nonerel, mut maxml) = (0usize, 0usize, (0u64, 1u64));
    let mut key1347 = String::new();
    for v in &bad {
        let m = ml_fast(v);
        if m.0 * maxml.1 > maxml.0 * m.1 { maxml = m; }
        let gg = gcd(gcd(v[0], v[1]), gcd(v[2], v[3]));
        let rl = relations4(v, 12);
        let r1 = rl.first().cloned();
        let r2 = r1.and_then(|a| rl.iter().find(|b| rank2(&a, b)).cloned());
        let pat = (v[2] == v[0] + v[1]) && (v[3] == 2 * v[0] + v[1] || v[3] == v[0] + 2 * v[1]);
        if pat { npat += 1; }
        if let (Some(a), Some(b)) = (r1, r2) {
            let rr = rref2(&[a, b]); let k = key_of(&rr);
            let na = a.iter().map(|x| x.abs()).sum::<i64>();
            writeln!(g, "{}\t{}/{}\t{}\t{}\t{:?}\t{:?}\t{}\t{}", vs(v), m.0, m.1, gg, na, a, b, k, pat).unwrap();
            let e = grp.entry(k.clone()).or_insert_with(|| (0, saturated(&rr), vec![]));
            e.0 += 1; if e.2.len() < 4 { e.2.push(vs(v)); }
            if vs(v) == "1,3,4,7" { key1347 = k.clone(); }
            let ok = orbcache.entry(k.clone()).or_insert_with(|| {
                let mut best = String::new();
                for p in &perms {
                    let pr = |r: &[i64; 4]| [r[p[0]], r[p[1]], r[p[2]], r[p[3]]];
                    let kk = key_of(&rref2(&[pr(&a), pr(&b)]));
                    if best.is_empty() || kk < best { best = kk; }
                }
                best }).clone();
            let e = orb.entry(ok).or_insert((0, vec![])); e.0 += 1; if e.1.len() < 4 { e.1.push(vs(v)); }
        } else {
            nonerel += 1;
            writeln!(g, "{}\t{}/{}\t{}\t-\t{:?}\t{:?}\tNONE_WITHIN_12\t{}", vs(v), m.0, m.1, gg, r1, r2, pat).unwrap();
        }
    }
    let mut gv: Vec<_> = grp.into_iter().collect();
    gv.sort_by(|a, b| b.1 .0.cmp(&a.1 .0).then(a.0.cmp(&b.0)));
    let mut h = std::fs::File::create(format!("{}req1_C_groups_N200.txt", OUT)).unwrap();
    writeln!(h, "bad sets {}; max ML among them {}/{}; in pattern x3=x1+x2 & (x4=2x1+x2 | x4=x1+2x2) (sorted coords): {}; no 2 indep. relations with l1<=12: {}; distinct sorted-coordinate subspaces: {}", bad.len(), maxml.0, maxml.1, npat, nonerel, gv.len()).unwrap();
    writeln!(h, "TOP 20 sorted-coordinate subspaces (key = RREF over Q of the two shortest relations; saturated lattice basis in echelon form)").unwrap();
    for (i, (k, (c, sat, ex))) in gv.iter().take(20).enumerate() { writeln!(h, "{}\t{}\t{}\tsat:{}\tex:{}", i + 1, c, k, sat, ex.join(" ; ")).unwrap(); }
    let rank1347 = gv.iter().position(|x| x.0 == key1347).map(|x| x + 1);
    writeln!(h, "{{1,3,4,7}} subspace key {} rank {:?} count {:?}", key1347, rank1347, gv.iter().find(|x| x.0 == key1347).map(|x| x.1 .0)).unwrap();
    let mut ov: Vec<_> = orb.into_iter().collect();
    ov.sort_by(|a, b| b.1 .0.cmp(&a.1 .0).then(a.0.cmp(&b.0)));
    writeln!(h, "TOP 20 coordinate-permutation (S4) orbits of subspaces: {} orbits", ov.len()).unwrap();
    for (i, (k, (c, ex))) in ov.iter().take(20).enumerate() { writeln!(h, "{}\t{}\t{}\tex:{}", i + 1, c, k, ex.join(" ; ")).unwrap(); }
    println!("C groups: {} sorted subspaces; {} S4 orbits; pattern sets {}; nonerel {}; {{1,3,4,7}} rank {:?}", gv.len(), ov.len(), npat, nonerel, rank1347);
}

fn c2() {
    // supplementary: exhaustive count of 4-subsets of [N] with ML < 1/4, N^2*count/C(N,4)
    let mut f = std::fs::File::create(format!("{}req1_C_exhaustive_counts.tsv", OUT)).unwrap();
    writeln!(f, "N\tcount\tC(N,4)\tN^2*count/C").unwrap();
    for &big in &[50u64, 100, 150, 200, 300, 400] {
        let res = par((big - 3) as usize, |idx| {
            let u4 = big - idx as u64; let mut c = 0u64;
            for u1 in 1..u4 { for u2 in u1 + 1..u4 { for u3 in u2 + 1..u4 { if ml_lt(&[u1, u2, u3, u4], 1, 4) { c += 1; } } } }
            c });
        let c: u64 = res.iter().sum();
        let c4 = (big * (big - 1) * (big - 2) * (big - 3)) as f64 / 24.0;
        writeln!(f, "{}\t{}\t{:.0}\t{:.4}", big, c, c4, (big * big) as f64 * c as f64 / c4).unwrap(); f.flush().unwrap();
        println!("C2 N={} count={} N^2*frac={:.4}", big, c, (big * big) as f64 * c as f64 / c4);
    }
}
fn chk49() {
    // independent re-check: decisions of ml_fast vs ml_standard on fresh samples at N=4000, all 6 deltas of job A
    for &n in &[3usize, 4] {
        let mut r = Sm(mix(555, n as u64, 9)); let (mut bad, mut hit49) = (0, 0);
        let m = 20000;
        for _ in 0..m {
            let v = subset(&mut r, n, 4000);
            let ((a, b), _) = mls::ml(&v); let (a, b) = (a as u64, b as u64);
            if ml_fast(&v) != { let g = gcd(a, b); (a / g, b / g) } { bad += 1; }
            if a * 100 < 49 * b { hit49 += 1; }
        }
        println!("chk49 n={} N=4000: {} samples, ml_fast vs ml_standard mismatches {}, standard-ML hits(<0.49) {} => N*P={:.1}", n, m, bad, hit49, 4000.0 * hit49 as f64 / m as f64);
    }
}

// ---------------- request 2 ----------------
fn rel_search(v: &[i64], b: i64) -> (i64, i64) {
    // returns (min l1 norm of any relation, min l1 norm of relation with odd norm (odd sum)) within norm<=b; 0 = none
    let n = v.len(); let (mut ra, mut ro) = (0i64, 0i64);
    let mut upd = |nm: i64| { if nm == 0 || nm > b { return; } if ra == 0 || nm < ra { ra = nm; } if nm & 1 == 1 && (ro == 0 || nm < ro) { ro = nm; } };
    if n == 3 {
        for k1 in -b..=b { let r1 = b - k1.abs();
            for k2 in -r1..=r1 {
                let s = k1 * v[0] + k2 * v[1]; if s % v[2] != 0 { continue; }
                upd(k1.abs() + k2.abs() + (s / v[2]).abs());
            } }
    } else {
        for k1 in -b..=b { let r1 = b - k1.abs();
            for k2 in -r1..=r1 { let r2 = r1 - k2.abs();
                let s0 = k1 * v[0] + k2 * v[1];
                for k3 in -r2..=r2 {
                    let s = s0 + k3 * v[2]; if s % v[3] != 0 { continue; }
                    upd(k1.abs() + k2.abs() + k3.abs() + (s / v[3]).abs());
                } } }
    }
    (ra, ro)
}
/// doubling driver: returns (r1, rodd) with 0 = not found within lmax
fn rel_norms(v: &[i64], lmax: i64, need_odd: bool) -> (i64, i64) {
    let mut b = 6i64;
    loop {
        let bb = b.min(lmax);
        let (r, o) = rel_search(v, bb);
        if (r != 0 && (!need_odd || o != 0)) || bb == lmax { return (r, o); }
        b *= 2;
    }
}
fn quantile(s: &[f64], q: f64) -> f64 { s[((s.len() - 1) as f64 * q).round() as usize] }

struct Row { g: f64, s: f64, g0: bool, e3: bool, e1: bool, e2: bool, mk: bool, c1: bool, c2: bool, gr1: f64, grodd: f64, inv: f64, v: Vec<u64> }

fn req2() {
    let rs = [1.0f64, 1.5, 2.0, 3.0, 5.0, 8.0, 13.0, 20.0];
    let nsamp: usize = std::env::var("SAMPLES").ok().and_then(|s| s.parse().ok()).unwrap_or(10_000);
    let sfx = if nsamp == 10_000 { String::new() } else { format!("_{}", nsamp) };
    let mut f = std::fs::File::create(format!("{}req2_scaling{}.tsv", OUT, sfx)).unwrap();
    let mut viol = std::fs::File::create(format!("{}req2_violations{}.tsv", OUT, sfx)).unwrap();
    writeln!(viol, "n\tN\ttype\tvector").unwrap();
    writeln!(f, "n\tN\tsamples\tfrac_G0\tE3_mismatch\tE1_viol\tE2_viol\tMink_viol\tcensored_E1\tcensored_E2\tmeanG\tmeanS\tmedS\tq90S\tq99S\tmean_N^(1/(n-1))/r1\tmax_2G*r1\tmin_2G*rodd\tmeanG*N\t{}\tslope_logP_logR[2,13]", rs.iter().map(|r| format!("P(S>{})", r)).collect::<Vec<_>>().join("\t")).unwrap();
    for &(n, big) in &[(3usize, 100u64), (3, 1000), (3, 10000), (4, 100), (4, 1000), (4, 10000), (4, 30000)] {
        let cap: i64 = if n == 3 { 3000 } else { 150 };
        let ns = nsamp; let chunk = 500usize; let nch = ns / chunk;
        let t0 = std::time::Instant::now();
        let res = par(nch, |c| {
            let mut r = Sm(mix(20261224 + (nsamp != 10_000) as u64, 90000 + (n as u64) * 100000 + big, c as u64));
            let mut rows = vec![];
            for _ in 0..chunk {
                let v = subset(&mut r, n, big);
                let (a, b) = ml_fast(&v);
                // 2G = (b-2a)/b ; gn = b-2a, gd = b
                let gn = (b - 2 * a) as i64; let gd = b as i64;
                let gg = v.iter().fold(0, |x, &y| gcd(x, y));
                let allodd = v.iter().all(|&x| (x / gg) % 2 == 1);
                let g0 = gn == 0;
                let e3 = g0 != allodd;
                let w: Vec<i64> = v.iter().map(|&x| x as i64).collect();
                let nn = (n * n) as i64;
                let (mut e1, mut e2, mut c1, mut c2) = (false, false, false, false);
                let (r1, ro);
                let mut grodd = -1.0;
                if g0 {
                    let (x, _) = rel_norms(&w, cap, false); r1 = x; ro = 0;
                } else {
                    let bound = nn * gd / gn; // floor(n^2/(2G))
                    let lmax = bound.min(cap).max(1);
                    let (x, y) = rel_norms(&w, lmax, true); r1 = x; ro = y;
                    if ro != 0 && ro * gn < gd { e1 = true; }
                    let need1 = (gd - 1) / gn; // largest r with r*gn < gd
                    if ro == 0 && need1 > lmax { c1 = true; }
                    if r1 == 0 { if lmax == bound { e2 = true; } else { c2 = true; } }
                    else if r1 * gn > nn * gd { e2 = true; }
                    if ro != 0 { grodd = (ro * gn) as f64 / gd as f64; }
                }
                let mkb = 2.0 * n as f64 * (big as f64).powf(1.0 / (n as f64 - 1.0));
                let mk = r1 != 0 && (r1 as f64) > mkb;
                let g = 0.5 - a as f64 / b as f64;
                let s = (big as f64).powf(1.0 / (n as f64 - 1.0)) * g;
                rows.push(Row { g, s, g0, e3, e1, e2, mk, c1, c2, gr1: if r1 != 0 { (r1 * gn) as f64 / gd as f64 } else { -1.0 }, grodd,
                    inv: if r1 != 0 { (big as f64).powf(1.0 / (n as f64 - 1.0)) / r1 as f64 } else { f64::NAN }, v });
            }
            rows
        });
        let rows: Vec<Row> = res.into_iter().flatten().collect();
        let cnt = rows.len() as f64;
        let g0 = rows.iter().filter(|r| r.g0).count();
        let e3 = rows.iter().filter(|r| r.e3).count();
        let e1 = rows.iter().filter(|r| r.e1).count();
        let e2 = rows.iter().filter(|r| r.e2).count();
        let mk = rows.iter().filter(|r| r.mk).count();
        let c1 = rows.iter().filter(|r| r.c1).count();
        let c2 = rows.iter().filter(|r| r.c2).count();
        for r in &rows { if r.e1 { writeln!(viol, "{}\t{}\tE1\t{}", n, big, vs(&r.v)).unwrap(); } if r.e2 { writeln!(viol, "{}\t{}\tE2\t{}", n, big, vs(&r.v)).unwrap(); }
            if r.e3 { writeln!(viol, "{}\t{}\tE3\t{}", n, big, vs(&r.v)).unwrap(); } if r.mk { writeln!(viol, "{}\t{}\tMinkowski\t{}", n, big, vs(&r.v)).unwrap(); } }
        let mut ss: Vec<f64> = rows.iter().map(|r| r.s).collect(); ss.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let meang = rows.iter().map(|r| r.g).sum::<f64>() / cnt;
        let means = ss.iter().sum::<f64>() / cnt;
        let invs: Vec<f64> = rows.iter().map(|r| r.inv).filter(|x| !x.is_nan()).collect();
        let meaninv = invs.iter().sum::<f64>() / invs.len() as f64;
        let maxgr1 = rows.iter().map(|r| r.gr1).fold(-1.0, f64::max);
        let mingro = rows.iter().map(|r| r.grodd).filter(|&x| x >= 0.0).fold(f64::INFINITY, f64::min);
        let tails: Vec<f64> = rs.iter().map(|&rr| ss.iter().filter(|&&x| x > rr).count() as f64 / cnt).collect();
        let pts: Vec<(f64, f64)> = rs.iter().zip(&tails).filter(|(&rr, &t)| rr >= 2.0 && rr <= 13.0 && t > 0.0).map(|(&rr, &t)| (rr.ln(), t.ln())).collect();
        let m = pts.len() as f64; let sx: f64 = pts.iter().map(|p| p.0).sum(); let sy: f64 = pts.iter().map(|p| p.1).sum();
        let sxx: f64 = pts.iter().map(|p| p.0 * p.0).sum(); let sxy: f64 = pts.iter().map(|p| p.0 * p.1).sum();
        let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
        writeln!(f, "{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6e}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{:.3}", n, big, rows.len(), g0 as f64 / cnt, e3, e1, e2, mk, c1, c2,
            meang, means, quantile(&ss, 0.5), quantile(&ss, 0.9), quantile(&ss, 0.99), meaninv, maxgr1, mingro, meang * big as f64,
            tails.iter().map(|t| format!("{:.4}", t)).collect::<Vec<_>>().join("\t"), slope).unwrap();
        f.flush().unwrap(); viol.flush().unwrap();
        println!("req2 n={} N={} done {:.1}s: g0={:.4} E1={} E2={} E3={} Mink={} cens1={} cens2={} meanG={:.5e} meanS={:.4} max2Gr1={:.3} min2Grodd={:.3} slope={:.3} tails={:?}", n, big, t0.elapsed().as_secs_f64(), g0 as f64 / cnt, e1, e2, e3, mk, c1, c2, meang, means, maxgr1, mingro, slope, tails);
    }
}

// ---------------- request 3 ----------------
fn req3a() {
    let mut f = std::fs::File::create(format!("{}req3_A_classes.tsv", OUT)).unwrap();
    writeln!(f, "j\tm\ta_mod_m\tb_mod_m\tpairs\teq_1/j\tlt_1/j\tgt_1/j").unwrap();
    let mut am = std::fs::File::create(format!("{}req3_A_argmax.tsv", OUT)).unwrap();
    writeln!(am, "j\ta\tb\tset\tML").unwrap();
    for j in 3u64..=6 {
        let mut pairs: Vec<(u64, u64, (u64, u64))> = vec![];
        for a in 1..=80u64 { for b in 1..=80u64 { if gcd(a, b) != 1 { continue; }
            let mut v: Vec<u64> = vec![a]; for i in 0..=(j - 2) { v.push(b + i * a); }
            v.sort(); v.dedup();
            let (m, _) = mls::ml(&v); pairs.push((a, b, (m.0 as u64, m.1 as u64))); } }
        let mx = pairs.iter().map(|p| p.2).fold((0u64, 1u64), |x, y| if y.0 * x.1 > x.0 * y.1 { y } else { x });
        let argm: Vec<_> = pairs.iter().filter(|p| p.2 == mx).collect();
        for p in &argm { let mut v: Vec<u64> = vec![p.0]; for i in 0..=(j - 2) { v.push(p.1 + i * p.0); } v.sort(); v.dedup(); writeln!(am, "{}\t{}\t{}\t{}\t{}/{}", j, p.0, p.1, vs(&v), p.2 .0, p.2 .1).unwrap(); }
        println!("req3A j={}: pairs {} max ML {}/{} ({}) attained at {} pairs; first: {:?}", j, pairs.len(), mx.0, mx.1, fl(mx), argm.len(), argm.iter().take(6).map(|p| (p.0, p.1)).collect::<Vec<_>>());
        let cmp = |m: (u64, u64)| -> i32 { let l = m.0 * j; if l == m.1 { 0 } else if l < m.1 { -1 } else { 1 } };
        for &md in &[j, 2 * j] {
            let (mut pure_eq, mut pure_lt, mut mixed, mut gtc) = (0, 0, 0, 0);
            let mut cl: std::collections::BTreeMap<(u64, u64), [u64; 4]> = Default::default();
            for p in &pairs { let e = cl.entry((p.0 % md, p.1 % md)).or_insert([0; 4]); e[0] += 1; match cmp(p.2) { 0 => e[1] += 1, -1 => e[2] += 1, _ => e[3] += 1 } }
            for (k, e) in &cl { writeln!(f, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", j, md, k.0, k.1, e[0], e[1], e[2], e[3]).unwrap();
                if e[3] > 0 { gtc += 1; } if e[1] == e[0] { pure_eq += 1; } else if e[2] == e[0] { pure_lt += 1; } else { mixed += 1; } }
            println!("req3A j={} m={}: {} coprime classes: all-eq {}, all-lt {}, mixed {}, classes with gt {}", j, md, cl.len(), pure_eq, pure_lt, mixed, gtc);
            if (j == 3 && md == 3) || (j == 4 && md == 4) {
                let mut fail = 0;
                for p in &pairs {
                    let pred_eq = if j == 3 { p.0 % 3 == p.1 % 3 } else { matches!((p.0 % 4, p.1 % 4), (1, 1) | (3, 3) | (2, 1) | (2, 3)) };
                    let c = cmp(p.2);
                    let okp = if pred_eq { c == 0 } else { c < 0 };
                    if !okp { fail += 1; println!("PREDICTION FAIL j={} a={} b={} ML={}/{}", j, p.0, p.1, p.2 .0, p.2 .1); }
                }
                println!("req3A j={} hand-proof prediction: {} failing pairs of {}", j, fail, pairs.len());
            }
        }
        if j == 4 {
            for (a, b) in [(3u64, 1u64), (1, 2), (1, 1), (2, 1), (1, 3)] {
                let mut v: Vec<u64> = vec![a]; for i in 0..=(j - 2) { v.push(b + i * a); } v.sort(); v.dedup();
                let (m, _) = mls::ml(&v); println!("req3A control (a,b)=({},{}) set {:?} ML={}/{}", a, b, v, m.0, m.1);
            }
        }
    }
}

fn req3b() {
    let big = 400u64;
    let res = par((big - 2) as usize, |idx| {
        let u3 = big - idx as u64; let mut out = vec![];
        for u1 in 1..u3 { for u2 in u1 + 1..u3 {
            if gcd(gcd(u1, u2), u3) != 1 { continue; }
            let v = [u1, u2, u3];
            if ml_lt(&v, 8, 25) { out.push((u1, u2, u3, ml_fast(&v))); }
        } }
        out
    });
    let mut all: Vec<(u64, u64, u64, (u64, u64))> = res.into_iter().flatten().collect();
    all.sort_by(|a, b| (a.3 .0 * b.3 .1).cmp(&(b.3 .0 * a.3 .1)).then(a.2.cmp(&b.2)).then(a.1.cmp(&b.1)));
    let mut f = std::fs::File::create(format!("{}req3_B_list.tsv", OUT)).unwrap();
    writeln!(f, "u1\tu2\tu3\tML\tML_float\t1/u3").unwrap();
    for p in &all { writeln!(f, "{}\t{}\t{}\t{}/{}\t{:.6}\t{:.6}", p.0, p.1, p.2, p.3 .0, p.3 .1, fl(p.3), 1.0 / p.2 as f64).unwrap(); }
    let mut g = std::fs::File::create(format!("{}req3_B_partial_sums.tsv", OUT)).unwrap();
    writeln!(g, "ML\tML_float\tform_s/(3s+1)\tsets_with_this_ML\tmax_u3\tmin_u3\tcum_sets(ML<=s)\tpartial_sum_6*sum(1/u3)\tsets_with_u3_in_(200,400]").unwrap();
    let mut i = 0; let mut cum = 0usize; let mut sum = 0.0f64;
    println!("req3B: {} primitive 3-sets, u3<=400, ML<0.32", all.len());
    while i < all.len() {
        let m = all[i].3; let mut j = i; let (mut mx, mut mn, mut late) = (0u64, u64::MAX, 0);
        while j < all.len() && all[j].3 == m { sum += 6.0 / all[j].2 as f64; mx = mx.max(all[j].2); mn = mn.min(all[j].2); if all[j].2 > 200 { late += 1; } j += 1; }
        cum += j - i;
        let sform = if m.1 % 3 == 1 && m.0 == (m.1 - 1) / 3 { format!("s={}", m.0) } else { "NO".to_string() };
        writeln!(g, "{}/{}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}", m.0, m.1, fl(m), sform, j - i, mx, mn, cum, sum, late).unwrap();
        println!("  ML={}/{} ({:.5}) form {} sets {} u3 in [{},{}] cum {} partial sum {:.6} late(u3>200) {}", m.0, m.1, fl(m), sform, j - i, mn, mx, cum, sum, late);
        i = j;
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t0 = std::time::Instant::now();
    match a.get(1).map(|s| s.as_str()) {
        Some("xcheck") => xcheck(),
        Some("a") => { let ns: Vec<usize> = a[2].split(',').map(|x| x.parse().unwrap()).collect(); let s4 = a.get(3).map(|x| x.parse().unwrap()).unwrap_or(1_000_000); job_a(&ns, s4) }
        Some("b") => job_b(),
        Some("c") => job_c(),
        Some("req2") => req2(),
        Some("c2") => c2(),
        Some("chk49") => chk49(),
        Some("req3a") => req3a(),
        Some("req3b") => req3b(),
        _ => eprintln!("usage"),
    }
    println!("elapsed {:.1}s", t0.elapsed().as_secs_f64());
}
