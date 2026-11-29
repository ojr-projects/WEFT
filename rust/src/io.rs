//! Fast buffered TSV (plain, `.gz`, or stdin) readers and TSV/JSON writers.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use flate2::read::MultiGzDecoder;

use crate::gpd::GpdDiag;
use crate::pack::SeqBank;
use crate::perm::{ContinuousOutput, DiscreteOutput, FactorialOutput};

fn open_reader(path: &str) -> io::Result<Box<dyn BufRead>> {
    if path == "-" {
        Ok(Box::new(BufReader::with_capacity(256 * 1024, io::stdin())))
    } else if path.ends_with(".gz") {
        let f = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, MultiGzDecoder::new(f))))
    } else {
        let f = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, f)))
    }
}

fn parse_bool01(s: &str) -> Result<bool, String> {
    match s.trim() {
        "1" | "true" | "True" | "TRUE" | "fg" | "FG" => Ok(true),
        "0" | "false" | "False" | "FALSE" | "bg" | "BG" => Ok(false),
        other => Err(format!("Expected 0/1 boolean flag, got '{other}'")),
    }
}

fn intern_stratum(map: &mut HashMap<String, u32>, s: &str) -> u32 {
    if let Some(&id) = map.get(s) {
        id
    } else {
        let id = map.len() as u32;
        map.insert(s.to_owned(), id);
        id
    }
}

fn resolve_drop_idx(raw_len: usize, drop_center: bool) -> Result<(usize, Option<usize>), String> {
    if drop_center {
        if raw_len % 2 == 0 || raw_len < 3 {
            return Err(format!(
                "--drop-center requires odd sequence length >= 3, got {raw_len}"
            ));
        }
        Ok((raw_len - 1, Some(raw_len / 2)))
    } else {
        Ok((raw_len, None))
    }
}

/// Read discrete TSV: `seq \t group [\t stratum]`
pub fn read_discrete_tsv(
    path: &str,
    has_header: bool,
    drop_center: bool,
) -> Result<(SeqBank, Vec<bool>, Vec<u32>), String> {
    let mut reader = open_reader(path).map_err(|e| format!("Failed to open '{path}': {e}"))?;
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut bank: Option<SeqBank> = None;
    let mut drop_idx: Option<usize> = None;
    let mut is_fg = Vec::new();
    let mut strata = Vec::new();
    let mut smap: HashMap<String, u32> = HashMap::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line).map_err(|e| format!("Read error: {e}"))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let seq = parts.next().ok_or_else(|| format!("Line {line_no}: missing seq"))?;
        let grp_s = parts.next().ok_or_else(|| format!("Line {line_no}: missing group"))?;
        let strat_s = parts.next();

        if line_no == 1 && (has_header || grp_s.eq_ignore_ascii_case("group") || grp_s.eq_ignore_ascii_case("is_fg")) {
            continue;
        }
        let grp = parse_bool01(grp_s).map_err(|e| format!("Line {line_no}: {e}"))?;
        if bank.is_none() {
            let (eff_len, di) = resolve_drop_idx(seq.len(), drop_center)?;
            drop_idx = di;
            bank = Some(SeqBank::new(eff_len, 16384));
        }
        bank.as_mut()
            .unwrap()
            .push_bytes(seq.as_bytes(), drop_idx)
            .map_err(|e| format!("Line {line_no}: {e}"))?;
        is_fg.push(grp);
        let sid = match strat_s {
            Some(s) if !s.is_empty() => intern_stratum(&mut smap, s),
            _ => 0,
        };
        strata.push(sid);
    }

    let bank = bank.ok_or_else(|| "Input file contained no data rows".to_string())?;
    Ok((bank, is_fg, strata))
}

/// Read factorial TSV: `seq \t cond \t group [\t stratum]`
pub fn read_factorial_tsv(
    path: &str,
    has_header: bool,
    drop_center: bool,
) -> Result<(SeqBank, Vec<bool>, Vec<bool>, Vec<u32>), String> {
    let mut reader = open_reader(path).map_err(|e| format!("Failed to open '{path}': {e}"))?;
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut bank: Option<SeqBank> = None;
    let mut drop_idx: Option<usize> = None;
    let mut cond = Vec::new();
    let mut is_fg = Vec::new();
    let mut strata = Vec::new();
    let mut smap: HashMap<String, u32> = HashMap::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line).map_err(|e| format!("Read error: {e}"))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let seq = parts.next().ok_or_else(|| format!("Line {line_no}: missing seq"))?;
        let cond_s = parts.next().ok_or_else(|| format!("Line {line_no}: missing cond"))?;
        let grp_s = parts.next().ok_or_else(|| format!("Line {line_no}: missing group"))?;
        let strat_s = parts.next();

        if line_no == 1 && (has_header || cond_s.eq_ignore_ascii_case("cond")) {
            continue;
        }
        let c = parse_bool01(cond_s).map_err(|e| format!("Line {line_no}: cond: {e}"))?;
        let g = parse_bool01(grp_s).map_err(|e| format!("Line {line_no}: group: {e}"))?;
        if bank.is_none() {
            let (eff_len, di) = resolve_drop_idx(seq.len(), drop_center)?;
            drop_idx = di;
            bank = Some(SeqBank::new(eff_len, 16384));
        }
        bank.as_mut()
            .unwrap()
            .push_bytes(seq.as_bytes(), drop_idx)
            .map_err(|e| format!("Line {line_no}: {e}"))?;
        cond.push(c);
        is_fg.push(g);
        let sid = match strat_s {
            Some(s) if !s.is_empty() => intern_stratum(&mut smap, s),
            _ => 0,
        };
        strata.push(sid);
    }

    let bank = bank.ok_or_else(|| "Input file contained no data rows".to_string())?;
    Ok((bank, cond, is_fg, strata))
}

/// Read continuous TSV: `seq \t y [\t stratum [\t weight]]`
pub fn read_continuous_tsv(
    path: &str,
    has_header: bool,
    drop_center: bool,
) -> Result<(SeqBank, Vec<f64>, Vec<u32>, Option<Vec<f64>>), String> {
    let mut reader = open_reader(path).map_err(|e| format!("Failed to open '{path}': {e}"))?;
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut bank: Option<SeqBank> = None;
    let mut drop_idx: Option<usize> = None;
    let mut y = Vec::new();
    let mut strata = Vec::new();
    let mut weights: Option<Vec<f64>> = None;
    let mut smap: HashMap<String, u32> = HashMap::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line).map_err(|e| format!("Read error: {e}"))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let seq = parts.next().ok_or_else(|| format!("Line {line_no}: missing seq"))?;
        let y_s = parts.next().ok_or_else(|| format!("Line {line_no}: missing y"))?;
        let strat_s = parts.next();
        let w_s = parts.next();

        if line_no == 1
            && (has_header
                || y_s.eq_ignore_ascii_case("y")
                || y_s.eq_ignore_ascii_case("value")
                || y_s.eq_ignore_ascii_case("residual")
                || y_s.eq_ignore_ascii_case("score"))
        {
            continue;
        }
        let yv: f64 = y_s
            .trim()
            .parse()
            .map_err(|_| format!("Line {line_no}: invalid float '{y_s}'"))?;
        if !yv.is_finite() {
            return Err(format!("Line {line_no}: non-finite y '{y_s}'"));
        }
        if bank.is_none() {
            let (eff_len, di) = resolve_drop_idx(seq.len(), drop_center)?;
            drop_idx = di;
            bank = Some(SeqBank::new(eff_len, 16384));
        }
        bank.as_mut()
            .unwrap()
            .push_bytes(seq.as_bytes(), drop_idx)
            .map_err(|e| format!("Line {line_no}: {e}"))?;
        y.push(yv);
        let sid = match strat_s {
            Some(s) if !s.is_empty() => intern_stratum(&mut smap, s),
            _ => 0,
        };
        strata.push(sid);
        if let Some(ws) = w_s {
            if !ws.trim().is_empty() {
                let wv: f64 = ws
                    .trim()
                    .parse()
                    .map_err(|_| format!("Line {line_no}: invalid weight '{ws}'"))?;
                if !wv.is_finite() || wv <= 0.0 {
                    return Err(format!("Line {line_no}: weight must be finite and > 0, got '{ws}'"));
                }
                if weights.is_none() {
                    weights = Some(vec![1.0; y.len() - 1]);
                }
                weights.as_mut().unwrap().push(wv);
            } else if let Some(wv) = weights.as_mut() {
                wv.push(1.0);
            }
        } else if let Some(wv) = weights.as_mut() {
            wv.push(1.0);
        }
    }

    let bank = bank.ok_or_else(|| "Input file contained no data rows".to_string())?;
    Ok((bank, y, strata, weights))
}

fn ensure_parent_dir(prefix: &str) -> io::Result<()> {
    if let Some(parent) = Path::new(prefix).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    Ok(())
}

fn fmt_arr16(a: &[f64; 16]) -> String {
    let mut s = String::with_capacity(140);
    for (i, &v) in a.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&format!("{v:.6}"));
    }
    s
}

fn gpd_json(d: &GpdDiag) -> String {
    format!(
        "{{\"used_gpd\":{},\"n_exc\":{},\"threshold\":{:.6},\"xi\":{:.6},\"sigma\":{:.6},\"ad_stat\":{:.6},\"ad_crit\":{:.6},\"ad_pass\":{}}}",
        d.used_gpd, d.n_exc, d.threshold, d.xi, d.sigma, d.ad_stat, d.ad_crit, d.ad_pass
    )
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn cli_args_json(args: &[String]) -> String {
    let mut out = String::from("[");
    for (i, a) in args.iter().enumerate() {
        if i > 0 {
            out.push_str(", ");
        }
        out.push_str(&json_escape(a));
    }
    out.push(']');
    out
}

fn write_perm_max(prefix: &str, m1: &[f64], m2: &[f64], m3: &[f64]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(format!("{prefix}.perm_max.tsv"))?);
    writeln!(w, "perm\tmax_o1\tmax_o2\tmax_o3")?;
    for r in 0..m1.len() {
        writeln!(w, "{r}\t{:.8}\t{:.8}\t{:.8}", m1[r], m2[r], m3[r])?;
    }
    w.flush()
}

pub fn write_discrete_outputs(
    prefix: &str,
    out: &DiscreteOutput,
    offsets: &[i32],
    max_order: usize,
    n_perm: usize,
    seed: u64,
    elapsed_sec: f64,
    dump_perm_max: bool,
    cli_args: &[String],
) -> io::Result<()> {
    ensure_parent_dir(prefix)?;

    // order1.tsv
    {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order1.tsv"))?);
        writeln!(
            w,
            "pos_idx\toffset\tg2\tp_emp\tp_adj\tp_adj_minp\tperm_mean\tperm_sd\tkl\teb_kl\texcluded\tcA_A\tcA_C\tcA_G\tcA_T\tcB_A\tcB_C\tcB_G\tcB_T"
        )?;
        for r in &out.order1 {
            writeln!(
                w,
                "{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{:.6}\t{:.8e}\t{:.8e}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.pos,
                offsets[r.pos],
                r.g2,
                r.p_emp,
                r.p_adj,
                r.p_adj_minp,
                r.perm_mean,
                r.perm_sd,
                r.kl,
                r.eb_kl,
                u8::from(r.excluded),
                r.ca[0],
                r.ca[1],
                r.ca[2],
                r.ca[3],
                r.cb[0],
                r.cb[1],
                r.cb[2],
                r.cb[3],
            )?;
        }
        w.flush()?;
    }

    // order2.tsv
    if max_order >= 2 {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order2.tsv"))?);
        writeln!(
            w,
            "i\tj\toff1\toff2\tg2\tp_emp\tp_adj\tp_adj_minp\tperm_mean\tperm_sd\tkl_tot\tkl_1\tkl_2\teb_kl2\twc_lor\tnon_wc_lor\texcluded\tlor_16"
        )?;
        for r in &out.order2 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{:.6}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{:.6}\t{}\t{}",
                r.i,
                r.j,
                offsets[r.i],
                offsets[r.j],
                r.g2,
                r.p_emp,
                r.p_adj,
                r.p_adj_minp,
                r.perm_mean,
                r.perm_sd,
                r.kl_tot,
                r.kl_1,
                r.kl_2,
                r.eb_kl2,
                r.wc_lor,
                r.non_wc_lor,
                u8::from(r.excluded),
                fmt_arr16(&r.lor),
            )?;
        }
        w.flush()?;
    }

    // order3.tsv
    if max_order >= 3 {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order3.tsv"))?);
        writeln!(
            w,
            "i\tj\tk\toff1\toff2\toff3\tg2\tp_emp\tp_adj\tkl_tot\tkl_1\tkl_2\tkl_3\teb_kl3\tmin_exp\tn_pos_cells\texcluded"
        )?;
        for r in &out.order3 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{}\t{}",
                r.i,
                r.j,
                r.k,
                offsets[r.i],
                offsets[r.j],
                offsets[r.k],
                r.g2,
                r.p_emp,
                r.p_adj,
                r.kl_tot,
                r.kl_1,
                r.kl_2,
                r.kl_3,
                r.eb_kl3,
                r.min_exp,
                r.n_pos_cells,
                u8::from(r.excluded),
            )?;
        }
        w.flush()?;
    }

    if dump_perm_max {
        write_perm_max(prefix, &out.max1, &out.max2, &out.max3)?;
    }

    // summary.json
    let sig1 = out.order1.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
    let sig2 = out.order2.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
    let sig3 = out.order3.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
    let min_p1 = out.order1.iter().filter(|r| !r.excluded).map(|r| r.p_adj).fold(1.0f64, f64::min);
    let min_p2 = out.order2.iter().filter(|r| !r.excluded).map(|r| r.p_adj).fold(1.0f64, f64::min);
    let min_p3 = out.order3.iter().filter(|r| !r.excluded).map(|r| r.p_adj).fold(1.0f64, f64::min);

    let mut w = BufWriter::new(File::create(format!("{prefix}.summary.json"))?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"weft_version\": \"{}\",", env!("CARGO_PKG_VERSION"))?;
    writeln!(w, "  \"cli_args\": {},", cli_args_json(cli_args))?;
    writeln!(w, "  \"mode\": \"discrete\",")?;
    writeln!(w, "  \"n_fg\": {},", out.n_fg)?;
    writeln!(w, "  \"n_bg\": {},", out.n_bg)?;
    writeln!(w, "  \"n_strata\": {},", out.n_strata)?;
    writeln!(w, "  \"n_permutable_strata\": {},", out.n_permutable_strata)?;
    writeln!(w, "  \"frac_permutable_fg\": {:.6},", out.frac_permutable_fg)?;
    writeln!(w, "  \"perm_max_o1_q80\": {:.6},", out.perm_max_o1_q80)?;
    writeln!(w, "  \"perm_max_o1_q95\": {:.6},", out.perm_max_o1_q95)?;
    writeln!(w, "  \"perm_max_o2_q80\": {:.6},", out.perm_max_o2_q80)?;
    writeln!(w, "  \"perm_max_o2_q95\": {:.6},", out.perm_max_o2_q95)?;
    writeln!(w, "  \"len\": {},", offsets.len())?;
    writeln!(w, "  \"max_order\": {},", max_order)?;
    writeln!(w, "  \"n_perm\": {},", n_perm)?;
    writeln!(w, "  \"seed\": {},", seed)?;
    writeln!(w, "  \"elapsed_sec\": {:.4},", elapsed_sec)?;
    writeln!(w, "  \"lambda_1\": {:.6},", out.lam_1)?;
    writeln!(w, "  \"lambda_2\": {:.6},", out.lam_2)?;
    writeln!(w, "  \"lambda_3\": {:.6},", out.lam_3)?;
    writeln!(w, "  \"sig_005_o1\": {},", sig1)?;
    writeln!(w, "  \"sig_005_o2\": {},", sig2)?;
    writeln!(w, "  \"sig_005_o3\": {},", sig3)?;
    writeln!(w, "  \"min_p_adj_o1\": {:.8e},", min_p1)?;
    writeln!(w, "  \"min_p_adj_o2\": {:.8e},", min_p2)?;
    writeln!(w, "  \"min_p_adj_o3\": {:.8e},", min_p3)?;
    writeln!(w, "  \"eb_tau2_o1\": {:.8e},", out.tau2_1)?;
    writeln!(w, "  \"eb_tau2_o2\": {:.8e},", out.tau2_2)?;
    writeln!(w, "  \"eb_tau2_o3\": {:.8e},", out.tau2_3)?;
    writeln!(w, "  \"gpd_o1\": {},", gpd_json(&out.gpd1))?;
    writeln!(w, "  \"gpd_o2\": {},", gpd_json(&out.gpd2))?;
    writeln!(w, "  \"gpd_o3\": {}", gpd_json(&out.gpd3))?;
    writeln!(w, "}}")?;
    w.flush()
}

pub fn write_factorial_outputs(
    prefix: &str,
    out: &FactorialOutput,
    offsets: &[i32],
    max_order: usize,
    n_perm: usize,
    seed: u64,
    elapsed_sec: f64,
    dump_perm_max: bool,
    cli_args: &[String],
) -> io::Result<()> {
    ensure_parent_dir(prefix)?;

    {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order1.tsv"))?);
        writeln!(w, "pos_idx\toffset\tg2_dd\tp_emp\tp_adj\tp_adj_minp\tperm_mean\tperm_sd\teb_eff\texcluded")?;
        for r in &out.order1 {
            writeln!(
                w,
                "{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{:.6}\t{:.8e}\t{}",
                r.pos,
                offsets[r.pos],
                r.g2_dd,
                r.p_emp,
                r.p_adj,
                r.p_adj_minp,
                r.perm_mean,
                r.perm_sd,
                r.eb_eff,
                u8::from(r.excluded)
            )?;
        }
        w.flush()?;
    }

    if max_order >= 2 {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order2.tsv"))?);
        writeln!(
            w,
            "i\tj\toff1\toff2\tg2_dd\tp_emp\tp_adj\tp_adj_minp\tperm_mean\tperm_sd\teb_eff\twc_lor_diff\texcluded\tlor_diff_16"
        )?;
        for r in &out.order2 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{:.6}\t{:.8e}\t{:.6}\t{}\t{}",
                r.i,
                r.j,
                offsets[r.i],
                offsets[r.j],
                r.g2_dd,
                r.p_emp,
                r.p_adj,
                r.p_adj_minp,
                r.perm_mean,
                r.perm_sd,
                r.eb_eff,
                r.wc_lor_diff,
                u8::from(r.excluded),
                fmt_arr16(&r.lor_diff)
            )?;
        }
        w.flush()?;
    }

    if max_order >= 3 {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order3.tsv"))?);
        writeln!(
            w,
            "i\tj\tk\toff1\toff2\toff3\tg2_dd\tp_emp\tp_adj\teb_eff\tmin_exp\texcluded"
        )?;
        for r in &out.order3 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{}",
                r.i,
                r.j,
                r.k,
                offsets[r.i],
                offsets[r.j],
                offsets[r.k],
                r.g2_dd,
                r.p_emp,
                r.p_adj,
                r.eb_eff,
                r.min_exp,
                u8::from(r.excluded)
            )?;
        }
        w.flush()?;
    }

    if dump_perm_max {
        write_perm_max(prefix, &out.max1, &out.max2, &out.max3)?;
    }

    let sig1 = out.order1.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
    let sig2 = out.order2.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
    let sig3 = out.order3.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();

    let mut w = BufWriter::new(File::create(format!("{prefix}.summary.json"))?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"weft_version\": \"{}\",", env!("CARGO_PKG_VERSION"))?;
    writeln!(w, "  \"cli_args\": {},", cli_args_json(cli_args))?;
    writeln!(w, "  \"mode\": \"factorial\",")?;
    writeln!(w, "  \"n_a1\": {},", out.n_a1)?;
    writeln!(w, "  \"n_b1\": {},", out.n_b1)?;
    writeln!(w, "  \"n_a2\": {},", out.n_a2)?;
    writeln!(w, "  \"n_b2\": {},", out.n_b2)?;
    writeln!(w, "  \"n_strata\": {},", out.n_strata)?;
    writeln!(w, "  \"stratified_stat\": {},", out.stratified_stat)?;
    writeln!(w, "  \"perm_max_o1_q80\": {:.6},", out.perm_max_o1_q80)?;
    writeln!(w, "  \"perm_max_o1_q95\": {:.6},", out.perm_max_o1_q95)?;
    writeln!(w, "  \"perm_max_o2_q80\": {:.6},", out.perm_max_o2_q80)?;
    writeln!(w, "  \"perm_max_o2_q95\": {:.6},", out.perm_max_o2_q95)?;
    writeln!(w, "  \"len\": {},", offsets.len())?;
    writeln!(w, "  \"max_order\": {},", max_order)?;
    writeln!(w, "  \"n_perm\": {},", n_perm)?;
    writeln!(w, "  \"seed\": {},", seed)?;
    writeln!(w, "  \"elapsed_sec\": {:.4},", elapsed_sec)?;
    writeln!(w, "  \"lambda_1\": {:.6},", out.lam_1)?;
    writeln!(w, "  \"lambda_2\": {:.6},", out.lam_2)?;
    writeln!(w, "  \"lambda_3\": {:.6},", out.lam_3)?;
    writeln!(w, "  \"sig_005_o1\": {},", sig1)?;
    writeln!(w, "  \"sig_005_o2\": {},", sig2)?;
    writeln!(w, "  \"sig_005_o3\": {},", sig3)?;
    writeln!(w, "  \"gpd_o1\": {},", gpd_json(&out.gpd1))?;
    writeln!(w, "  \"gpd_o2\": {},", gpd_json(&out.gpd2))?;
    writeln!(w, "  \"gpd_o3\": {}", gpd_json(&out.gpd3))?;
    writeln!(w, "}}")?;
    w.flush()
}

pub fn write_continuous_outputs(
    prefix: &str,
    out: &ContinuousOutput,
    offsets: &[i32],
    max_order: usize,
    n_perm: usize,
    seed: u64,
    elapsed_sec: f64,
    dump_perm_max: bool,
    cli_args: &[String],
) -> io::Result<()> {
    ensure_parent_dir(prefix)?;

    {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order1.tsv"))?);
        writeln!(w, "pos_idx\toffset\tf1\tr2_1\tp_emp\tp_adj\tp_adj_minp\tperm_mean\tperm_sd\teb_r2\texcluded")?;
        for r in &out.order1 {
            writeln!(
                w,
                "{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{:.6}\t{:.8e}\t{}",
                r.pos,
                offsets[r.pos],
                r.f1,
                r.r2_1,
                r.p_emp,
                r.p_adj,
                r.p_adj_minp,
                r.perm_mean,
                r.perm_sd,
                r.eb_r2,
                u8::from(r.excluded)
            )?;
        }
        w.flush()?;
    }

    if max_order >= 2 {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order2.tsv"))?);
        writeln!(
            w,
            "i\tj\toff1\toff2\tf2\tdr2_2\tp_emp\tp_adj\tp_adj_minp\tperm_mean\tperm_sd\teb_dr2\tdf_int\texcluded\tint_resid_16"
        )?;
        for r in &out.order2 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.6}\t{:.6}\t{:.8e}\t{}\t{}\t{}",
                r.i,
                r.j,
                offsets[r.i],
                offsets[r.j],
                r.f2,
                r.dr2_2,
                r.p_emp,
                r.p_adj,
                r.p_adj_minp,
                r.perm_mean,
                r.perm_sd,
                r.eb_dr2,
                r.df_int,
                u8::from(r.excluded),
                fmt_arr16(&r.resid)
            )?;
        }
        w.flush()?;
    }

    if max_order >= 3 {
        let mut w = BufWriter::new(File::create(format!("{prefix}.order3.tsv"))?);
        writeln!(
            w,
            "i\tj\tk\toff1\toff2\toff3\tf3\tdr2_3\tp_emp\tp_adj\teb_dr2\tdf_int\texcluded"
        )?;
        for r in &out.order3 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.8}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{}\t{}",
                r.i,
                r.j,
                r.k,
                offsets[r.i],
                offsets[r.j],
                offsets[r.k],
                r.f3,
                r.dr2_3,
                r.p_emp,
                r.p_adj,
                r.eb_dr2,
                r.df_int,
                u8::from(r.excluded)
            )?;
        }
        w.flush()?;
    }

    if dump_perm_max {
        write_perm_max(prefix, &out.max1, &out.max2, &out.max3)?;
    }

    let sig1 = out.order1.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
    let sig2 = out.order2.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();
    let sig3 = out.order3.iter().filter(|r| !r.excluded && r.p_adj <= 0.05).count();

    let mut w = BufWriter::new(File::create(format!("{prefix}.summary.json"))?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"weft_version\": \"{}\",", env!("CARGO_PKG_VERSION"))?;
    writeln!(w, "  \"cli_args\": {},", cli_args_json(cli_args))?;
    writeln!(w, "  \"mode\": \"continuous\",")?;
    writeln!(w, "  \"n_seqs\": {},", out.n_seqs)?;
    writeln!(w, "  \"n_strata\": {},", out.n_strata)?;
    writeln!(w, "  \"centered_strata\": {},", out.centered_strata)?;
    writeln!(w, "  \"weighted\": {},", out.weighted)?;
    writeln!(w, "  \"score_input\": {},", out.score_input)?;
    writeln!(w, "  \"total_weight\": {:.6},", out.total_weight)?;
    writeln!(w, "  \"eff_n\": {:.2},", out.eff_n)?;
    writeln!(w, "  \"top2_stratum_weight_frac\": {:.6},", out.top2_stratum_weight_frac)?;
    writeln!(w, "  \"perm_max_o1_q80\": {:.6},", out.perm_max_o1_q80)?;
    writeln!(w, "  \"perm_max_o1_q95\": {:.6},", out.perm_max_o1_q95)?;
    writeln!(w, "  \"perm_max_o2_q80\": {:.6},", out.perm_max_o2_q80)?;
    writeln!(w, "  \"perm_max_o2_q95\": {:.6},", out.perm_max_o2_q95)?;
    writeln!(w, "  \"len\": {},", offsets.len())?;
    writeln!(w, "  \"max_order\": {},", max_order)?;
    writeln!(w, "  \"n_perm\": {},", n_perm)?;
    writeln!(w, "  \"seed\": {},", seed)?;
    writeln!(w, "  \"elapsed_sec\": {:.4},", elapsed_sec)?;
    writeln!(w, "  \"sig_005_o1\": {},", sig1)?;
    writeln!(w, "  \"sig_005_o2\": {},", sig2)?;
    writeln!(w, "  \"sig_005_o3\": {},", sig3)?;
    writeln!(w, "  \"gpd_o1\": {},", gpd_json(&out.gpd1))?;
    writeln!(w, "  \"gpd_o2\": {},", gpd_json(&out.gpd2))?;
    writeln!(w, "  \"gpd_o3\": {}", gpd_json(&out.gpd3))?;
    writeln!(w, "}}")?;
    w.flush()
}
