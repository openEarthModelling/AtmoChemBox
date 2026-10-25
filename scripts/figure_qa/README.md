# figure_qa — vendored figure QA scripts

Copied verbatim from the nature-figure skill
(`~/.claude/local-marketplaces/nature-skills/skills/nature-figure/scripts/`,
snapshot 2026-10-25) so figure generation in this repository has no dependency
outside the checkout:

- `audit_panel_alignment.py` — panel-alignment gate; plot scripts import
  `require_matplotlib_panel_alignment` from here.
- `audit_pdf_text.py` — PDF text audit (minimum glyph size, extractable text).
- `audit_figure_collisions.py` — text/element collision audit of the rendered
  PDF (needs PyMuPDF at runtime).

Keep the copies byte-identical to upstream; update by re-copying and noting
the new snapshot date here.
