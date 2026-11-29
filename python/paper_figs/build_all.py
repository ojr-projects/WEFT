"""Rebuild all 6 Main Figures and 5 Extended Data Figures for the WEFT manuscript."""
from __future__ import annotations

from extended_data import main as build_ed
from fig1_method import build_fig1
from fig2_audit_concept import build_fig2
from fig3_apobec import build_fig3
from fig4_atlas import build_fig4
from fig5_mutation_models import build_fig5
from fig6_splicing import build_fig6


def main() -> None:
    print("Building Main Figures 1-6...", flush=True)
    build_fig1()
    build_fig2()
    build_fig3()
    build_fig4()
    build_fig5()
    build_fig6()
    print("Building Extended Data Figures 1-5...", flush=True)
    build_ed()
    print("All figures complete!", flush=True)


if __name__ == "__main__":
    main()
