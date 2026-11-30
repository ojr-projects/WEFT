//! WEFT (Windowed Exact Factorial Testing) standalone CLI: anchored 4^k PEXT sequence-interaction & model-auditing engine.

mod count;
mod eb;
mod gpd;
mod hoeffding;
mod io;
mod ipf;
mod pack;
mod perm;

use std::collections::HashSet;
use std::process;
use std::time::Instant;

use clap::{Args, Parser, Subcommand};

use crate::io::{
    read_continuous_tsv, read_discrete_tsv, read_factorial_tsv, write_continuous_outputs,
    write_discrete_outputs, write_factorial_outputs,
};
use crate::pack::cpu_has_bmi2;
use crate::perm::{run_continuous, run_discrete, run_factorial, DiscreteConfig};

#[derive(Parser)]
#[command(
    name = "weft",
    version,
    about = "WEFT (Windowed Exact Factorial Testing): anchored 4^k sequence-interaction and residual-auditing engine (IPF, stratified contrasts, weighted ANOVA, Westfall-Young max-T)"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Command,
}

#[derive(Args, Clone)]
struct CommonArgs {
    /// Input TSV path (.tsv, .tsv.gz, or '-' for stdin)
    #[arg(short, long)]
    input: String,

    /// Output file prefix (writes <prefix>.summary.json, <prefix>.order{1,2,3}.tsv)
    #[arg(short, long)]
    output_prefix: String,

    /// Maximum interaction order to evaluate (1, 2, or 3)
    #[arg(long, default_value_t = 2)]
    max_order: usize,

    /// Number of stratified Westfall-Young permutations
    #[arg(long, default_value_t = 1000)]
    n_perm: usize,

    /// Deterministic PRNG seed
    #[arg(long, default_value_t = 271828)]
    seed: u64,

    /// Number of Rayon worker threads (0 = all logical cores)
    #[arg(short = 't', long, default_value_t = 0)]
    threads: usize,

    /// Input file has a header line (also auto-skipped if column 2 is 'group'/'cond'/'y')
    #[arg(long, default_value_t = false)]
    has_header: bool,

    /// Drop the exact center base of odd-length (2W+1) anchored windows before counting
    #[arg(long, default_value_t = false)]
    drop_center: bool,

    /// Comma-separated integer offsets for each flanking position (default: -W..-1,+1..+W if even L, else 0..L-1)
    #[arg(long, allow_hyphen_values = true)]
    offsets: Option<String>,

    /// Comma-separated offsets to exclude from ALL orders in the Westfall-Young max-T family
    #[arg(long, allow_hyphen_values = true)]
    exclude_offsets: Option<String>,

    /// Comma-separated matched context offsets (e.g. '-1,1'): excluded from order-1 and pairs where BOTH legs are matched, while testing pairs with ONE matched leg (e.g. (-3,+1))
    #[arg(long, allow_hyphen_values = true)]
    matched_offsets: Option<String>,

    /// Dirichlet pseudocount for Amari KL and log-OR matrices
    #[arg(long, default_value_t = 0.5)]
    pseudo: f64,

    /// Minimum GPD shape parameter xi (0.0 prevents artificial finite upper endpoints on Gumbel tails)
    #[arg(long, default_value_t = 0.0, allow_hyphen_values = true)]
    gpd_min_xi: f64,

    /// Minimum expected cell count for order-3 shapes to be included in max-T (Tarone/sparsity guard)
    #[arg(long, default_value_t = 0.0)]
    min_exp: f64,

    /// In factorial mode, pool strata into a single 2x2x4^k table instead of exact stratified Sx2x2x4^k IPF
    #[arg(long, default_value_t = false)]
    factorial_pooled: bool,

    /// In continuous mode, disable within-stratum weighted residual centering (NOT recommended for miscalibrated model audits)
    #[arg(long, default_value_t = false)]
    no_center_strata: bool,

    /// In continuous mode, treat column 2 directly as raw score u_i (e.g. y-p or g'(eta)*(y-g(eta))) and column 4 as Fisher weight w_i (e.g. p*(1-p) or g'(eta)^2)
    #[arg(long, default_value_t = false)]
    score_input: bool,

    /// Write permutation maxima to <prefix>.perm_max.tsv
    #[arg(long, default_value_t = false)]
    dump_perm_max: bool,

    /// Suppress progress logging on stderr
    #[arg(short, long, default_value_t = false)]
    quiet: bool,
}

#[derive(Subcommand)]
enum Command {
    /// Two-sample discrete 2x4^k IPF + Amari KL (input: seq, group[0/1], [stratum])
    Discrete(CommonArgs),
    /// 2x2x4^k factorial difference-in-differences IPF (input: seq, cond[0/1], group[0/1], [stratum])
    Factorial(CommonArgs),
    /// Continuous / model-residual exact weighted 4^k ANOVA (input: seq, y[float], [stratum])
    Continuous(CommonArgs),
}

fn parse_offsets(len: usize, spec: &Option<String>) -> Result<Vec<i32>, String> {
    if let Some(s) = spec {
        let vals: Result<Vec<i32>, _> = s.split(',').map(|x| x.trim().parse::<i32>()).collect();
        let vals = vals.map_err(|e| format!("Invalid --offsets '{s}': {e}"))?;
        if vals.len() != len {
            return Err(format!("--offsets length {} does not match sequence length {len}", vals.len()));
        }
        Ok(vals)
    } else if len % 2 == 0 {
        let w = (len / 2) as i32;
        let mut v = Vec::with_capacity(len);
        for o in -w..0 {
            v.push(o);
        }
        for o in 1..=w {
            v.push(o);
        }
        Ok(v)
    } else {
        Ok((0..len as i32).collect())
    }
}

fn parse_exclude(offsets: &[i32], spec: &Option<String>) -> Result<Vec<bool>, String> {
    let mut ex = vec![false; offsets.len()];
    if let Some(s) = spec {
        if s.trim().is_empty() {
            return Ok(ex);
        }
        let mut set = HashSet::new();
        for tok in s.split(',') {
            let v: i32 = tok
                .trim()
                .parse()
                .map_err(|e| format!("Invalid --exclude-offsets token '{tok}': {e}"))?;
            set.insert(v);
        }
        for (i, o) in offsets.iter().enumerate() {
            if set.contains(o) {
                ex[i] = true;
            }
        }
    }
    Ok(ex)
}

fn run(cli: Cli) -> Result<(), String> {
    let raw_cli_args: Vec<String> = std::env::args().collect();
    let args = match &cli.cmd {
        Command::Discrete(a) | Command::Factorial(a) | Command::Continuous(a) => a.clone(),
    };
    if args.max_order < 1 || args.max_order > 3 {
        return Err(format!("--max-order must be 1, 2, or 3; got {}", args.max_order));
    }
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .map_err(|e| format!("Failed to set thread pool: {e}"))?;
    }

    let t0 = Instant::now();
    match cli.cmd {
        Command::Discrete(a) => {
            let (bank, is_fg, strata) = read_discrete_tsv(&a.input, a.has_header, a.drop_center)?;
            let offsets = parse_offsets(bank.len, &a.offsets)?;
            let exclude_pos = parse_exclude(&offsets, &a.exclude_offsets)?;
            let matched_pos = parse_exclude(&offsets, &a.matched_offsets)?;
            let cfg = DiscreteConfig {
                max_order: a.max_order,
                n_perm: a.n_perm,
                seed: a.seed,
                pseudo: a.pseudo,
                gpd_min_xi: a.gpd_min_xi,
                min_exp: a.min_exp,
                factorial_pooled: a.factorial_pooled,
                center_strata: !a.no_center_strata,
                score_input: a.score_input,
                exclude_pos,
                matched_pos,
            };
            let out = run_discrete(&bank, &is_fg, &strata, &cfg);
            let dt = t0.elapsed().as_secs_f64();
            write_discrete_outputs(
                &a.output_prefix,
                &out,
                &offsets,
                a.max_order,
                a.n_perm,
                a.seed,
                dt,
                a.dump_perm_max,
                &raw_cli_args,
            )
            .map_err(|e| format!("Failed writing outputs: {e}"))?;
            if !a.quiet {
                let s1 = out.order1.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                let s2 = out.order2.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                let s3 = out.order3.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                eprintln!(
                    "[weft discrete] N_fg={} N_bg={} L={} max_k={} R={} bmi2={} | lam=({:.3},{:.3},{:.3}) sig05=({},{},{}) | {:.2}s",
                    out.n_fg, out.n_bg, bank.len, a.max_order, a.n_perm, cpu_has_bmi2(),
                    out.lam_1, out.lam_2, out.lam_3, s1, s2, s3, dt
                );
            }
        }
        Command::Factorial(a) => {
            let (bank, cond, is_fg, strata) =
                read_factorial_tsv(&a.input, a.has_header, a.drop_center)?;
            let n_unique_strata = strata.iter().copied().collect::<HashSet<_>>().len();
            if !a.factorial_pooled && n_unique_strata > 256 {
                return Err(format!(
                    "factorial received {n_unique_strata} strata (> 256 limit for stratified Sx2x2x4^k IPF). Use coarser strata (e.g. 16 trinucleotides) or pass --factorial-pooled explicitly."
                ));
            }
            let offsets = parse_offsets(bank.len, &a.offsets)?;
            let exclude_pos = parse_exclude(&offsets, &a.exclude_offsets)?;
            let matched_pos = parse_exclude(&offsets, &a.matched_offsets)?;
            let cfg = DiscreteConfig {
                max_order: a.max_order,
                n_perm: a.n_perm,
                seed: a.seed,
                pseudo: a.pseudo,
                gpd_min_xi: a.gpd_min_xi,
                min_exp: a.min_exp,
                factorial_pooled: a.factorial_pooled,
                center_strata: !a.no_center_strata,
                score_input: a.score_input,
                exclude_pos,
                matched_pos,
            };
            let out = run_factorial(&bank, &cond, &is_fg, &strata, &cfg);
            let dt = t0.elapsed().as_secs_f64();
            write_factorial_outputs(
                &a.output_prefix,
                &out,
                &offsets,
                a.max_order,
                a.n_perm,
                a.seed,
                dt,
                a.dump_perm_max,
                &raw_cli_args,
            )
            .map_err(|e| format!("Failed writing outputs: {e}"))?;
            if !a.quiet {
                let s1 = out.order1.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                let s2 = out.order2.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                let s3 = out.order3.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                eprintln!(
                    "[weft factorial] N=({},{},{},{}) L={} max_k={} R={} bmi2={} | lam=({:.3},{:.3},{:.3}) sig05=({},{},{}) | {:.2}s",
                    out.n_a1, out.n_b1, out.n_a2, out.n_b2, bank.len, a.max_order, a.n_perm, cpu_has_bmi2(),
                    out.lam_1, out.lam_2, out.lam_3, s1, s2, s3, dt
                );
            }
        }
        Command::Continuous(a) => {
            let (bank, y, strata, weights) =
                read_continuous_tsv(&a.input, a.has_header, a.drop_center)?;
            if a.score_input && weights.is_none() {
                return Err("--score-input requires a 4th column of positive Fisher weights w_i (seq\\tu_i\\tstratum\\tw_i)".to_string());
            }
            let offsets = parse_offsets(bank.len, &a.offsets)?;
            let exclude_pos = parse_exclude(&offsets, &a.exclude_offsets)?;
            let matched_pos = parse_exclude(&offsets, &a.matched_offsets)?;
            let cfg = DiscreteConfig {
                max_order: a.max_order,
                n_perm: a.n_perm,
                seed: a.seed,
                pseudo: a.pseudo,
                gpd_min_xi: a.gpd_min_xi,
                min_exp: a.min_exp,
                factorial_pooled: a.factorial_pooled,
                center_strata: !a.no_center_strata,
                score_input: a.score_input,
                exclude_pos,
                matched_pos,
            };
            let out = run_continuous(&bank, &y, &strata, weights.as_deref(), &cfg);
            let dt = t0.elapsed().as_secs_f64();
            write_continuous_outputs(
                &a.output_prefix,
                &out,
                &offsets,
                a.max_order,
                a.n_perm,
                a.seed,
                dt,
                a.dump_perm_max,
                &raw_cli_args,
            )
            .map_err(|e| format!("Failed writing outputs: {e}"))?;
            if !a.quiet {
                let s1 = out.order1.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                let s2 = out.order2.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                let s3 = out.order3.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
                eprintln!(
                    "[weft continuous] N={} S={} centered={} weighted={} score={} L={} max_k={} R={} | q80=({:.2},{:.2}) sig05=({},{},{}) | {:.2}s",
                    out.n_seqs, out.n_strata, out.centered_strata, out.weighted, out.score_input,
                    bank.len, a.max_order, a.n_perm, out.perm_max_o1_q80, out.perm_max_o2_q80, s1, s2, s3, dt
                );
            }
        }
    }
    Ok(())
}

fn main() {
    let cli = Cli::parse();
    if let Err(e) = run(cli) {
        eprintln!("weft error: {e}");
        process::exit(1);
    }
}
