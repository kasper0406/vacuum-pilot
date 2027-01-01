// Rust, no external dependencies. Figure digitization only, no raw strain.
// LIGO/Virgo, The basic physics of the binary black hole merger GW150914,
// https://dcc.ligo.org/public/0126/P1600161/013/BBHBasicsANDPFullAuth.pdf
// p.4 Fig.3. Approximate horizontal centers of green markers, in pixels
// on a 1191-pixel-wide PDF rendering. x=678 to 1057 spans 90 ms.
// One marker per zero-crossing frequency estimate. Use only x coordinates.
const X: [f64; 12] = [
    716., 761., 803., 852., 890., 920., 948., 973., 990., 1004., 1016., 1024.,
];
fn fit(x: &[f64]) -> (f64, f64) {
    // OLS of log inter-marker time versus marker index.
    let y: Vec<_> = x.windows(2).map(|p| (p[1] - p[0]).ln()).collect();
    let n = y.len() as f64;
    let m = (n - 1.) / 2.;
    let mean = y.iter().sum::<f64>() / n;
    let b = y
        .iter()
        .enumerate()
        .map(|(i, &a)| (i as f64 - m) * (a - mean))
        .sum::<f64>()
        / (n * (n * n - 1.) / 12.);
    let rms = (y
        .iter()
        .enumerate()
        .map(|(i, &a)| (a - mean - b * (i as f64 - m)).powi(2))
        .sum::<f64>()
        / n)
        .sqrt();
    (b.exp(), rms)
}
fn main() {
    let dt: Vec<_> = X.windows(2).map(|p| (p[1] - p[0]) * 90. / 379.).collect();
    println!("Successive marker gaps, ms: {dt:.2?}");
    for (name, x) in [
        ("first five gaps", &X[..6]),
        ("last five gaps", &X[6..]),
        ("all gaps", &X[..]),
    ] {
        let (q, r) = fit(x);
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        // Corner perturbations are sensitivity tests, not confidence intervals.
        for mask in 0..1usize << x.len() {
            let z: Vec<_> = x
                .iter()
                .enumerate()
                .map(|(j, &p)| p + if (mask >> j) & 1 == 1 { 0.5 } else { -0.5 })
                .collect();
            let (s, _) = fit(&z);
            lo = lo.min(s);
            hi = hi.max(s);
        }
        println!("{name}: fitted gap ratio {q:.3}, RMS log residual {r:.3}, +/-0.5 pixel corner test {lo:.3}..{hi:.3}");
    }
    let (q, r) = fit(&[0., 8., 12., 14., 15.]);
    assert!((q - 0.5).abs() < 1e-10 && r < 1e-10);
}
