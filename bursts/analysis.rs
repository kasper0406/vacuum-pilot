// Standalone, stable Rust. No downloads or nonstandard libraries.
fn main() {
    let observing_years = 126.4 / 365.25;
    println!("LVK, Sec. IV: Poisson context, one pipeline and one band at a time");
    for line in include_str!("candidates.csv").lines().skip(1) {
        let v: Vec<&str> = line.split(',').collect();
        let ifar = v[4].parse::<f64>().unwrap();
        let expected = observing_years / ifar;
        println!(
            "{} {:<6} expected background {:.3}, P(at least one) {:.2}%",
            v[0],
            v[3],
            expected,
            -100.0 * (-expected).exp_m1()
        );
    }
    println!(
        "\nTable I. Q=9 sine-Gaussian injection recovery thresholds, units of 1e-22 Hz^(-1/2)"
    );
    println!("Hz   best h50  2G_XGB h50 / value at 235 Hz");
    let rows: Vec<Vec<f64>> = include_str!("o4a.csv")
        .lines()
        .skip(1)
        .map(|s| {
            s.split(',')
                .filter(|v| !v.is_empty())
                .map(|v| v.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    let reference = rows.iter().find(|r| r[0] == 235.).unwrap()[2];
    for row in rows {
        let best = row[2..].iter().copied().reduce(f64::min).unwrap();
        println!("{:4.0} {:>8.2} {:>10.2}", row[0], best, row[2] / reference);
    }
    println!("\nIllustrative log chirps. One cycle per frequency ratio r. 36 through 1615 Hz");
    println!("r     cycles   duration_ms   next/previous h_rss (adjacent cycles, beta=1)");
    for r in [1.2_f64, 1.5, 2., 3., 5.] {
        let cycles = (1615.0_f64 / 36.0).ln() / r.ln();
        let dt = (1. / 36. - 1. / 1615.) / r.ln();
        println!(
            "{:.1} {:8.2} {:11.2} {:16.3}",
            r,
            cycles,
            dt * 1e3,
            r.powf(-1.5)
        );
    }
}
