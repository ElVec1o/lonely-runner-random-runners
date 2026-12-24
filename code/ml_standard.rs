// ml_standard.rs -- STANDARD exact ML routine for this project (Rule 25 / HAZARDS.md).
// ML(v) = max_{t in R/Z} min_i ||v_i t||, exact rational, integer arithmetic only.
//
// Candidate set (proof in REPORT.md, section "Completeness of the candidate set"):
//     t = k / L,   L in { v_i + v_j : 1 <= i <= j <= m },   k = 0, 1, ..., L-1   (EVERY numerator),
// i = j gives L = 2 v_i (peaks of a single tent, and t = 1/2 when L = 2).
// Differences |v_i - v_j| are not needed (a local maximum joins an increasing and a decreasing piece).
// NEVER filter k by gcd(k, L) = 1: the reduced denominator of a maximiser (e.g. 9 for (3,4,7,11), t = 1/9)
// need not be a sum of two speeds.
//
// Build:  rustc -O -C overflow-checks=on ml_standard.rs -o ml_standard
// Usage:  ml_standard selftest                      control battery, exit code 1 on any failure
//         ml_standard ml V1 [V2 ...]                each V = comma separated speeds; prints ML=a/b and a maximiser
//         ml_standard recheck PAIRS.tsv             lines: vector TAB claimed(a/b) TAB location TAB count
type U = u128;
fn gcd(a: U, b: U) -> U { let (mut a, mut b) = (a, b); while b != 0 { let t = a % b; a = b; b = t; } a }
/// Exact ML as a reduced fraction (num, den) together with one maximiser t = k/L (not reduced).
pub fn ml(v: &[u64]) -> ((U, U), (U, U)) {
    assert!(!v.is_empty() && v.iter().all(|&x| x > 0), "speeds must be positive integers");
    let (mut bn, mut bd): (U, U) = (0, 1);
    let mut arg: (U, U) = (0, 1);
    let mut ls: Vec<U> = Vec::new();
    for i in 0..v.len() { for j in i..v.len() { ls.push(v[i] as U + v[j] as U); } }
    ls.sort(); ls.dedup();
    for &l in &ls {
        for k in 0..l {                       // every numerator, no gcd filter, no symmetry shortcut
            let mut m = l;                    // min distance, in units of 1/l
            for &x in v {
                let r = (x as U * k) % l;
                let d = if r < l - r { r } else { l - r };
                if d < m { m = d; if m * bd <= bn * l { break; } }   // cannot beat the incumbent
            }
            if m * bd > bn * l { bn = m; bd = l; arg = (k, l); }
        }
    }
    let g = gcd(bn, bd).max(1);
    ((bn / g, bd / g), arg)
}
fn parse(s: &str) -> Vec<u64> { s.split(',').map(|x| x.trim().parse().expect("integer")).collect() }
/// rational-grid lower bound: max over t = p/q, q <= qmax, all p in 0..=q (independent of the candidate set)
pub fn grid(v: &[u64], qmax: u64) -> (U, U) {
    let (mut bn, mut bd): (U, U) = (0, 1);
    for q in 1..=qmax as U { for p in 0..=q {
        let mut m = q;
        for &x in v { let r = (x as U * p) % q; let d = if r < q - r { r } else { q - r }; if d < m { m = d; } }
        if m * bd > bn * q { bn = m; bd = q; } } }
    let g = gcd(bn, bd).max(1); (bn / g, bd / g)
}
struct Rng(u64);
impl Rng { fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 } }
fn selftest() -> bool {
    let controls: Vec<(Vec<u64>, (U, U))> = vec![
        (vec![1, 2, 3, 4, 5], (1, 6)), (vec![1, 3, 4, 7], (1, 5)), (vec![7, 19], (1, 2)),
        (vec![3, 4, 7, 11], (2, 9)), (vec![1, 4, 6, 7, 10, 11, 12, 13, 16, 17, 19, 23], (1, 9)),
        (vec![1, 5, 6, 11, 16, 17], (5, 33)), (vec![1, 2, 3, 4, 5, 7, 12], (1, 8)), (vec![2, 3, 6], (1, 3)),
        (vec![5], (1, 2)),
    ];
    let mut ok = true;
    for (v, e) in &controls {
        let (r, _) = ml(v); let g = grid(v, 200);
        let pass = r == *e && g == *e;
        println!("{:?} ML={}/{} expected {}/{} grid(q<=200)={}/{} {}", v, r.0, r.1, e.0, e.1, g.0, g.1, if pass { "OK" } else { "FAIL" });
        ok &= pass;
    }
    // 2000 random vectors, m = 2..6, speeds <= 40, seed fixed: ML must equal the grid maximum (all denominators <= 80 < 200)
    let mut rng = Rng(0x9E3779B97F4A7C15); let mut bad = 0;
    for _ in 0..2000 {
        let m = 2 + (rng.next() % 5) as usize; let mut v: Vec<u64> = vec![];
        while v.len() < m { let x = 1 + rng.next() % 40; if !v.contains(&x) { v.push(x); } }
        v.sort();
        let (r, _) = ml(&v); let g = grid(&v, 200);
        if r != g { bad += 1; println!("RANDOM MISMATCH {:?} ml={:?} grid={:?}", v, r, g); }
    }
    println!("random battery: {} mismatches of 2000", bad);
    ok && bad == 0
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("selftest") => { let ok = selftest(); println!("{}", if ok { "SELFTEST PASS" } else { "SELFTEST FAIL" }); if !ok { std::process::exit(1); } }
        Some("ml") => for s in &a[2..] { let v = parse(s); let (r, t) = ml(&v); let g = gcd(t.0, t.1).max(1); println!("{:?} ML={}/{} maximiser t={}/{}", v, r.0, r.1, t.0 / g, t.1 / g); },
        Some("recheck") => {
            let txt = std::fs::read_to_string(&a[2]).unwrap();
            let (mut n, mut mism, mut big) = (0, 0, 0);
            for line in txt.lines() {
                let f: Vec<&str> = line.split('\t').collect(); if f.len() < 3 { continue; }
                let v = parse(f[0]); let cl: Vec<U> = f[1].split('/').map(|x| x.parse().unwrap()).collect();
                if v.iter().any(|&x| x == 0) { println!("SKIPZERO\t{}\t{}\t{}", f[0], f[1], f[2]); continue; }
                if v.iter().max().unwrap() * 2 > 60000 { big += 1; println!("SKIPBIG\t{}\t{}\t{}", f[0], f[1], f[2]); continue; }
                let (r, _) = ml(&v); n += 1;
                let same = r.0 * cl[1] == cl[0] * r.1;
                if !same { mism += 1; let rel = if cl[0] * r.1 < r.0 * cl[1] { "claimed_LOW" } else { "claimed_HIGH" };
                    println!("MISMATCH\t{}\t{}\ttrue={}/{}\t{}\t{}", f[0], f[1], r.0, r.1, rel, f[2]); }
            }
            println!("recheck: {} checked, {} mismatches, {} skipped (speed too large)", n, mism, big);
        }
        _ => eprintln!("usage: ml_standard selftest | ml V... | recheck PAIRS.tsv"),
    }
}
