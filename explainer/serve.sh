#!/usr/bin/env bash
# Serve the explainer site locally, then open http://localhost:8765
# The report PDFs live in ../paper; copy them in so the header links work locally
# (GitHub Pages does the same copy at deploy time; explainer/reports/ is git-ignored).
cd "$(dirname "$0")"
mkdir -p reports && cp -u ../paper/weft_technical_report.pdf ../paper/weft_process_report.pdf reports/ 2>/dev/null || true
exec python3 -m http.server "${1:-8765}"
