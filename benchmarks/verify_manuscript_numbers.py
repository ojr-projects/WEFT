"""Audit every Supplementary Table cell and check Abstract/Main Text word counts."""
import json
import re
from pathlib import Path

ROOT = Path("/home/oliver/code/WEFT")
R = ROOT / "benchmarks/results"

a1 = json.loads((R / "a1_nonpcawg/a1_summary.json").read_text())
print("=== A1 WGS DD & WES DD EXACT NUMBERS ===")
for row in a1["wgs_dd"] + a1["wes_dd"]:
    top = row["top_o2"][0] if row["top_o2"] else None
    print(f"  {row['contrast']:22s} n_a={row['n_a']:6,d} n_b={row['n_b']:6,d} lam2={row['lam2']:.3f} sig={row['sig_maxt']:2d} top={top}")

a3_22 = json.loads((R / "a3_germline/a3_summary.json").read_text())
a3_ev = json.loads((R / "a3_germline/a3_confirm_chr20_chr18.json").read_text())
d18 = json.loads((R / "a3_germline/a3_chr18_diagnostic.json").read_text())
gexp = json.loads((R / "paper_assets/germline_exports/germline_exports_summary.json").read_text())
print("\n=== GERMLINE EXACT NUMBERS ===")
print("  chr22 CpG Baymer9:", a3_22["classes"]["C>T_CpG"]["audits"]["Baymer_9mer"]["auroc"],
      "Roulette:", a3_22["classes"]["C>T_CpG"]["audits"]["Roulette_v5.2"]["auroc"])
print("  chr22 A>C Baymer9:", a3_22["classes"]["A>C"]["audits"]["Baymer_9mer"]["auroc"])
print("  chr22 unmasked A>C:", gexp["chr22_unmasked_sampler_check"]["A>C"])
print("  chr20 A>C Baymer9:", a3_ev["chroms"]["chr20"]["A>C"]["n_audit"], a3_ev["chroms"]["chr20"]["A>C"]["audits"]["Baymer_9mer"])
print("  chr18 A>C Baymer9:", a3_ev["chroms"]["chr18"]["A>C"]["n_audit"], a3_ev["chroms"]["chr18"]["A>C"]["audits"]["Baymer_9mer"])
print("  chr18 high_gc:", d18["chr18_A>C"]["gc_domain_split"]["high_gc_ge_0.41"])

b2 = json.loads((R / "b2_spliceai/b2_hard_decoy_5chrom.json").read_text())
ss = json.loads((R / "paper_assets/splicing_exports/splicing_exports_summary.json").read_text())
print("\n=== SPLICING EXACT NUMBERS ===")
print("  5SS ME AUROC:", b2["shared_domain_5ss"]["audits"]["MaxEntScan"]["auroc"],
      "SA AUROC:", b2["shared_domain_5ss"]["audits"]["SpliceAI_10k"]["auroc"])
print("  3SS ME AUROC:", b2["shared_domain_3ss"]["audits"]["MaxEntScan"]["auroc"],
      "SA AUROC:", b2["shared_domain_3ss"]["audits"]["SpliceAI_10k"]["auroc"])
print("  Wong GT audits:", ss["wong_brca2_gt_audits"])

# Check Abstract & Main Text word counts
tex = (ROOT / "paper/manuscript.tex").read_text()
abs_m = re.search(r"\\textbf\{Abstract\}\\\\\[0\.25em\]\s*(.*?)\\end\{quote\}", tex, re.S)
main_m = re.search(r"\\end\{quote\}(.*?)\\section\{Methods\}", tex, re.S)
def clean_words(s):
    s = re.sub(r"\\begin\{figure\}.*?\\end\{figure\}", " ", s, flags=re.S)
    s = re.sub(r"\\cite\{[^}]*\}", " ", s)
    s = re.sub(r"\\[a-zA-Z]+\*?(\[[^\]]*\])?(\{[^}]*\})?", " ", s)
    return len(re.findall(r"[A-Za-z0-9\-']+", s))
print("\n=== WORD COUNTS ===")
print("  Abstract words:", clean_words(abs_m.group(1)) if abs_m else "N/A")
print("  Main Text (Intro+Results+Discussion) words:", clean_words(main_m.group(1)) if main_m else "N/A")
