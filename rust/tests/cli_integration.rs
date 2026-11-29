//! End-to-end CLI integration tests for all 3 `weft` subcommands (discrete, factorial, continuous).

use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn weft_bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_weft"))
}

fn tmp_dir(tag: &str) -> PathBuf {
    let p = std::env::temp_dir().join(format!("weft_cli_test_{tag}_{}", std::process::id()));
    let _ = fs::create_dir_all(&p);
    p
}

#[test]
fn cli_discrete_matched_offsets_exposes_single_leg_pair() {
    let dir = tmp_dir("disc");
    let inp = dir.join("in.tsv");
    let out = dir.join("out");

    // 6-bp windows with offsets -3,-2,-1,+1,+2,+3.
    // Match (-1,+1) identically between fg and bg, but plant a strong WC pairing at (-3, +1)!
    let bases = ['A', 'C', 'G', 'T'];
    let mut lines = String::from("seq\tgroup\tstratum\n");
    let mut state: u64 = 123456789;
    let mut next = || -> usize {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((state >> 33) as usize) % 4
    };
    for _ in 0..2000 {
        let mut s = [next(), next(), next(), next(), next(), next()];
        let tri = s[2] * 4 + s[3];
        let seq_bg: String = s.iter().map(|&b| bases[b]).collect();
        lines.push_str(&format!("{seq_bg}\t0\tt{tri}\n"));
        // Foreground: 60% chance of WC closing pair (-3, +1) -> s[0] = 3 - s[3]
        if next() < 2 {
            s[0] = 3 - s[3];
        }
        let seq_fg: String = s.iter().map(|&b| bases[b]).collect();
        lines.push_str(&format!("{seq_fg}\t1\tt{tri}\n"));
    }
    fs::write(&inp, lines).unwrap();

    let status = Command::new(weft_bin())
        .args([
            "discrete",
            "--input", inp.to_str().unwrap(),
            "--output-prefix", out.to_str().unwrap(),
            "--matched-offsets", "-1,1",
            "--max-order", "2",
            "--n-perm", "200",
            "--seed", "7",
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let o2 = fs::read_to_string(format!("{}.order2.tsv", out.display())).unwrap();
    assert!(o2.contains("p_adj_minp\tperm_mean\tperm_sd"), "missing unified min-P headers");
    // Check that (-3, +1) is NOT excluded and IS highly significant, while (-1, +1) IS excluded!
    let mut found_m3_p1 = false;
    let mut found_m1_p1_excl = false;
    for line in o2.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c[2] == "-3" && c[3] == "1" {
            let excl = c[16];
            let padj: f64 = c[6].parse().unwrap();
            assert_eq!(excl, "0", "(-3,+1) should not be excluded under --matched-offsets -1,1");
            assert!(padj < 0.01, "(-3,+1) should be detected, got p_adj={padj}");
            found_m3_p1 = true;
        }
        if c[2] == "-1" && c[3] == "1" {
            assert_eq!(c[16], "1", "(-1,+1) must be excluded under --matched-offsets -1,1");
            found_m1_p1_excl = true;
        }
    }
    assert!(found_m3_p1 && found_m1_p1_excl);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_continuous_score_input_and_stratum_centering() {
    let dir = tmp_dir("cont");
    let inp = dir.join("in.tsv");
    let out = dir.join("out");

    let bases = ['A', 'C', 'G', 'T'];
    let mut lines = String::from("seq\tscore\tstratum\tweight\n");
    let mut state: u64 = 987654321;
    let mut next_u = || -> f64 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((state >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    };
    for _ in 0..3000 {
        let s = [(next_u() * 4.0) as usize, (next_u() * 4.0) as usize, (next_u() * 4.0) as usize, (next_u() * 4.0) as usize];
        let seq: String = s.iter().map(|&b| bases[b]).collect();
        // True logistic model depends on pos 0 (A -> p=0.45, else 0.15) + planted pairwise (1, 3) WC!
        let mut eta: f64 = if s[0] == 0 { -0.2 } else { -1.7 };
        if s[1] + s[3] == 3 {
            eta += 1.0;
        }
        let p_true = 1.0 / (1.0 + (-eta).exp());
        let y_obs = if next_u() < p_true { 1.0 } else { 0.0 };
        // Deliberately MISCALIBRATED model only knows pos 0 with wrong intercept!
        let p_hat = if s[0] == 0 { 0.25 } else { 0.30 };
        let u = y_obs - p_hat;
        let w = p_hat * (1.0 - p_hat);
        let st = if s[0] == 0 { "hi" } else { "lo" };
        lines.push_str(&format!("{seq}\t{u:.6}\t{st}\t{w:.6}\n"));
    }
    fs::write(&inp, lines).unwrap();

    let status = Command::new(weft_bin())
        .args([
            "continuous",
            "--input", inp.to_str().unwrap(),
            "--output-prefix", out.to_str().unwrap(),
            "--score-input",
            "--max-order", "2",
            "--n-perm", "200",
            "--seed", "13",
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let sum = fs::read_to_string(format!("{}.summary.json", out.display())).unwrap();
    assert!(sum.contains("\"weft_version\": \"1.0.0\""));
    assert!(sum.contains("\"cli_args\": ["));
    assert!(sum.contains("\"centered_strata\": true"));
    assert!(sum.contains("\"score_input\": true"));

    let o2 = fs::read_to_string(format!("{}.order2.tsv", out.display())).unwrap();
    let mut hit_1_3 = false;
    for line in o2.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c[0] == "1" && c[1] == "3" {
            let padj: f64 = c[7].parse().unwrap();
            assert!(padj < 0.01, "Planted (1,3) logit interaction should be caught by score test, got p_adj={padj}");
            hit_1_3 = true;
        }
    }
    assert!(hit_1_3);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_factorial_rejects_excessive_strata_without_pooled_flag() {
    let dir = tmp_dir("fact_err");
    let inp = dir.join("in.tsv");
    let out = dir.join("out");
    let mut lines = String::from("seq\tcond\tgroup\tstratum\n");
    for i in 0..300 {
        lines.push_str(&format!("ACGT\t{}\t{}\ts{i}\n", i % 2, (i / 2) % 2));
    }
    fs::write(&inp, lines).unwrap();

    let status = Command::new(weft_bin())
        .args([
            "factorial",
            "--input", inp.to_str().unwrap(),
            "--output-prefix", out.to_str().unwrap(),
            "--n-perm", "10",
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(!status.success(), "factorial with >256 strata without --factorial-pooled should fail cleanly");
    let _ = fs::remove_dir_all(&dir);
}
