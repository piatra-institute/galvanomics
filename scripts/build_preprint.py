#!/usr/bin/env python3
"""Build print-ready archival HTML and vector PDF preprint from docs/manuscript-cornea.md
and docs/figures/paper/fig1..fig6.svg (zero external packages, zero CDN dependencies).
"""

from __future__ import annotations

import html
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT_MD = ROOT / "docs" / "manuscript-cornea.md"
FIG_DIR = ROOT / "docs" / "figures" / "paper"
OUT_HTML = ROOT / "docs" / "preprint-cornea.html"
OUT_PDF = ROOT / "docs" / "preprint-cornea.pdf"

CHROME_CANDIDATES = (
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
)

GREEK_AND_SYMBOLS: tuple[tuple[str, str], ...] = (
    (r"\left(", "("),
    (r"\right)", ")"),
    (r"\left[", "["),
    (r"\right]", "]"),
    (r"\qquad", '<span class="mquad"></span>'),
    (r"\quad", '<span class="mspc"></span>'),
    (r"\,", "&#8201;"),
    (r"\cdot", "&middot;"),
    (r"\times", "&times;"),
    (r"\pm", "&plusmn;"),
    (r"\le", "&le;"),
    (r"\ge", "&ge;"),
    (r"\to", "&rarr;"),
    (r"\approx", "&approx;"),
    (r"\in", "&isin;"),
    (r"\partial", "&part;"),
    (r"\top", "&#8868;"),
    (r"\circ", "&deg;"),
    (r"\tilde", ""),
    (r"\{", "{"),
    (r"\}", "}"),
    (r"\%", "%"),
    (r"\Delta", "&Delta;"),
    (r"\Phi", "&Phi;"),
    (r"\Sigma", "&Sigma;"),
    (r"\Omega", "&Omega;"),
    (r"\alpha", "&alpha;"),
    (r"\beta", "&beta;"),
    (r"\delta", "&delta;"),
    (r"\zeta", "&zeta;"),
    (r"\theta", "&theta;"),
    (r"\kappa", "&kappa;"),
    (r"\lambda", "&lambda;"),
    (r"\mu", "&mu;"),
    (r"\sigma", "&sigma;"),
    (r"\phi", "&phi;"),
    (r"\sum", '<span class="mop">&sum;</span>'),
    (r"\int", '<span class="mop">&int;</span>'),
    (r"\max", '<span class="mtext">max</span>'),
    (r"\log", '<span class="mtext">log</span>'),
)

FIGURE_PLACEMENTS: dict[str, list[tuple[str, str, str]]] = {
    "### 3.1 ": [
        (
            "fig1_cornea_0d_vs_3d.svg",
            "Figure 1 — Pre-registered 3D rat corneal pharmacology vs. 0D intact-TEP comparator.",
            (
                "Comparison of published wound-current shifts (Reid et al. 2005; Vieira et al. "
                "2011) against the 0D proportional intact-TEP rule and conservative 3D GHK "
                "simulations (C1). Aminophylline (+56.2% 3D vs. +7.6% 0D vs. +48.0% measured) "
                "isolates the predictive gain of 3D series-resistance modeling, while passive "
                "Cl⁻-free (-10.9% vs. +137% measured) falsifies passive liquid-junction models."
            ),
        ),
        (
            "fig6_cornea_vibrating_probe.svg",
            "Figure 6 — Exact 3D finite-depth Laplace tear-bath vibrating-probe forward model.",
            (
                "Left: Radial probe current attenuation and vertical return-loop reversal across "
                "25–100 µm standoffs and probe heights (excursion 30 µm). Right: Relative H2b "
                "drug shifts remain invariant within 0.04 pp across all probe positions, while "
                "surviving rivals C3 and C4 retain >150 pp opposite-sign separation."
            ),
        ),
    ],
    "### 3.2 ": [
        (
            "fig3_cornea_c3_vs_c4_planner.svg",
            "Figure 3 — Mutual-information experimental design separating surviving rivals.",
            (
                "Both external-[Cl⁻]_ap-gated mechanisms C3 (3.25× Cl⁻/NKCC1) and C4 (7.08× ENaC "
                "self-inhibition relief) pass 6/6 benchmarks with 0.0% collateral shift. Intact-"
                "sheet O₂/ATP respirometry (1.576 / 1.585 bits) and paired Cl⁻-free + DIDS/"
                "furosemide vs. amiloride vibrating-probe assays decisively separate C1, C3, C4."
            ),
        ),
    ],
    "### 3.3 ": [
        (
            "fig2_cornea_identifiability_d1_d5.svg",
            "Figure 2 — Five-design Fisher-information Cramér–Rao identifiability audit (D1–D5).",
            (
                "Steady-state pump homeostasis leaves α_NaK unidentifiable (86.1% CRLB in D4) "
                "until intracellular [Na⁺]_i is measured in Design D5 (FIM condition κ = 6.65, "
                "all 5 parameter CRLBs ≤ 16.1%, noisy synthetic recovery max error 7.78%)."
            ),
        ),
        (
            "fig4_metrology_and_scaling.svg",
            "Figure 4 — Sensor metrology across degenerate 30 mV corneas & 10,000-cell scaling.",
            (
                "Panel A: Mutual information across three corneas sharing 30.0 mV intact TEP "
                "(1.581 bits for ATP respirometry vs. 0.025 bits for single-trial 19 mV FLIM). "
                "Panel B: Isolated-process laptop scaling from 100 to 10,000 3D prism cells "
                "(β = 0.95, 326.8 ms/step and 570.5 MiB peak RSS at 10,000 cells)."
            ),
        ),
    ],
    "### 3.4 ": [
        (
            "fig5_skin_rival_a_vs_c.svg",
            "Figure 5 — Cross-tissue falsification workflow on 3D polyhedral mammalian skin.",
            (
                "Separating limited topical amiloride penetration (Rival A, d* = 177 µm) from a "
                "7.42% amiloride-insensitive apical Na⁺ battery (Rival C) via opposite-sign "
                "200–400 µm far-band electric-field predictions (+164.8% vs. -59.6% point; "
                "+87.2% vs. -60.8% under the 320 × 700 µm Kelvin Bioelectric Field Imager)."
            ),
        ),
    ],
}


def _extract_braced(s: str, pos: int) -> tuple[str, int]:
    """Extract balanced {...} starting at s[pos] == '{', returning (inner, next_pos)."""
    assert s[pos] == "{"
    depth = 0
    for idx in range(pos, len(s)):
        if s[idx] == "{" and (idx == 0 or s[idx - 1] != "\\"):
            depth += 1
        elif s[idx] == "}" and (idx == 0 or s[idx - 1] != "\\"):
            depth -= 1
            if depth == 0:
                return s[pos + 1 : idx], idx + 1
    return s[pos + 1 :], len(s)


def _replace_macro1(tex: str, macro: str, fmt: str, *, raw_inner: bool = False) -> str:
    out: list[str] = []
    i = 0
    while i < len(tex):
        idx = tex.find(macro, i)
        if idx == -1:
            out.append(tex[i:])
            break
        out.append(tex[i:idx])
        j = idx + len(macro)
        while j < len(tex) and tex[j] == " ":
            j += 1
        if j < len(tex) and tex[j] == "{":
            inner, nxt = _extract_braced(tex, j)
            rendered = html.escape(inner) if raw_inner else _tex_to_html(inner)
            out.append(fmt.format(rendered))
            i = nxt
        else:
            out.append(macro)
            i = j
    return "".join(out)


def _replace_frac(tex: str) -> str:
    out: list[str] = []
    i = 0
    macro = r"\frac"
    while i < len(tex):
        idx = tex.find(macro, i)
        if idx == -1:
            out.append(tex[i:])
            break
        out.append(tex[i:idx])
        j = idx + len(macro)
        while j < len(tex) and tex[j] == " ":
            j += 1
        if j < len(tex) and tex[j] == "{":
            num, j2 = _extract_braced(tex, j)
            while j2 < len(tex) and tex[j2] == " ":
                j2 += 1
            if j2 < len(tex) and tex[j2] == "{":
                den, nxt = _extract_braced(tex, j2)
                out.append(
                    f'<span class="mfrac"><span class="mnum">{_tex_to_html(num)}</span>'
                    f'<span class="mden">{_tex_to_html(den)}</span></span>'
                )
                i = nxt
                continue
        out.append(macro)
        i = j
    return "".join(out)


def _replace_scripts(tex: str, op: str, tag: str) -> str:
    out: list[str] = []
    i = 0
    while i < len(tex):
        if tex[i] == op and (i == 0 or tex[i - 1] != "\\"):
            if i + 1 < len(tex) and tex[i + 1] == "{":
                inner, nxt = _extract_braced(tex, i + 1)
                out.append(f"<{tag}>{_tex_to_html(inner)}</{tag}>")
                i = nxt
                continue
            if i + 1 < len(tex) and tex[i + 1] == "\\":
                m = re.match(r"\\[A-Za-z]+", tex[i + 1 :])
                if m:
                    tok = m.group(0)
                    out.append(f"<{tag}>{_tex_to_html(tok)}</{tag}>")
                    i += 1 + len(tok)
                    continue
            if i + 1 < len(tex) and (tex[i + 1].isalnum() or tex[i + 1] in "+-"):
                ch = "&minus;" if tex[i + 1] == "-" else html.escape(tex[i + 1])
                out.append(f"<{tag}>{ch}</{tag}>")
                i += 2
                continue
        out.append(tex[i])
        i += 1
    return "".join(out)


def _tex_to_html(tex: str) -> str:
    s = tex.strip()
    s = _replace_frac(s)
    s = _replace_macro1(s, r"\text", '<span class="mtext">{}</span>', raw_inner=True)
    s = _replace_macro1(
        s, r"\sqrt", '<span class="msqrt">&radic;<span class="mrad">{}</span></span>'
    )
    s = _replace_macro1(s, r"\hat", '<span class="mhat">{}&#770;</span>')
    s = _replace_macro1(s, r"\bar", '<span class="mbar">{}</span>')
    s = _replace_scripts(s, "_", "sub")
    s = _replace_scripts(s, "^", "sup")
    for src, dst in GREEK_AND_SYMBOLS:
        s = s.replace(src, dst)
    s = s.replace(" - ", " &minus; ").replace("(-", "(&minus;")
    if s.startswith("-"):
        s = "&minus;" + s[1:]
    return s


def _inline_md(text: str) -> str:
    stash: list[str] = []

    def _put(fragment: str) -> str:
        idx = len(stash)
        stash.append(fragment)
        return f"\x00STASH{idx}\x00"

    # 1. Code spans first so backticks protect raw symbols.
    text = re.sub(
        r"`([^`]+)`",
        lambda m: _put(f"<code>{html.escape(m.group(1))}</code>"),
        text,
    )
    # 2. Inline math $...$
    text = re.sub(
        r"\$([^$]+)\$",
        lambda m: _put(f'<span class="math-inline">{_tex_to_html(m.group(1))}</span>'),
        text,
    )
    # 3. Escape remaining HTML characters
    text = html.escape(text, quote=False)
    # 4. Markdown links [label](target)
    text = re.sub(
        r"\[([^\]]+)\]\(([^)]+)\)",
        lambda m: f'<span class="xref">{m.group(1)}</span>',
        text,
    )
    # 5. Bold and italic
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", text)

    for idx, frag in enumerate(stash):
        text = text.replace(f"\x00STASH{idx}\x00", frag)
    return text


def _figure_html(svg_name: str, title: str, caption: str) -> str:
    svg_path = FIG_DIR / svg_name
    if not svg_path.exists():
        return ""
    svg_raw = svg_path.read_text(encoding="utf-8")
    svg_clean = re.sub(r"<\?xml[^>]*\?>\s*", "", svg_raw)
    return (
        '<figure class="paper-fig">'
        f'<div class="svg-box">{svg_clean}</div>'
        f"<figcaption><strong>{html.escape(title)}</strong> "
        f"{html.escape(caption)}</figcaption>"
        "</figure>"
    )


def _render_table(rows: list[str]) -> str:
    parsed = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    if len(parsed) < 2:
        return ""
    headers = parsed[0]
    sep = parsed[1]
    aligns: list[str] = []
    for col in sep:
        c = col.strip()
        if c.startswith(":") and c.endswith(":"):
            aligns.append("center")
        elif c.endswith(":"):
            aligns.append("right")
        else:
            aligns.append("left")

    th_html = "".join(
        f'<th style="text-align:{aligns[i] if i < len(aligns) else "left"}">'
        f"{_inline_md(h)}</th>"
        for i, h in enumerate(headers)
    )
    body_rows: list[str] = []
    for row in parsed[2:]:
        tds = "".join(
            f'<td style="text-align:{aligns[i] if i < len(aligns) else "left"}">'
            f"{_inline_md(cell)}</td>"
            for i, cell in enumerate(row)
        )
        body_rows.append(f"<tr>{tds}</tr>")
    return (
        '<div class="table-wrap"><table class="booktabs">'
        f"<thead><tr>{th_html}</tr></thead>"
        f"<tbody>{''.join(body_rows)}</tbody></table></div>"
    )


def render_manuscript_html(md_text: str) -> str:
    lines = md_text.splitlines()
    blocks: list[str] = []
    pending_figs: list[tuple[str, str, str]] = []
    in_abstract = False
    i = 0

    def _flush_figs() -> None:
        nonlocal pending_figs
        for svg_name, title, cap in pending_figs:
            blocks.append(_figure_html(svg_name, title, cap))
        pending_figs = []

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            i += 1
            continue

        if stripped == "---":
            if in_abstract:
                blocks.append("</div>")
                in_abstract = False
            _flush_figs()
            blocks.append('<hr class="sec-rule" />')
            i += 1
            continue

        if stripped.startswith("# "):
            blocks.append(f"<h1>{_inline_md(stripped[2:])}</h1>")
            i += 1
            continue

        if stripped.startswith("## "):
            if in_abstract:
                blocks.append("</div>")
                in_abstract = False
            _flush_figs()
            heading = stripped[3:].strip()
            if heading.lower() == "abstract":
                blocks.append('<div class="abstract-box"><h2>Abstract</h2>')
                in_abstract = True
            else:
                blocks.append(f"<h2>{_inline_md(heading)}</h2>")
            i += 1
            continue

        if stripped.startswith("### "):
            _flush_figs()
            for prefix, figs in FIGURE_PLACEMENTS.items():
                if stripped.startswith(prefix):
                    pending_figs = list(figs)
                    break
            blocks.append(f"<h3>{_inline_md(stripped[4:])}</h3>")
            i += 1
            continue

        if stripped.startswith("$$"):
            eq_lines = [stripped[2:]]
            while not eq_lines[-1].endswith("$$") and i + 1 < len(lines):
                i += 1
                eq_lines.append(lines[i].strip())
            raw_eq = " ".join(eq_lines)
            if raw_eq.endswith("$$"):
                raw_eq = raw_eq[:-2]
            blocks.append(f'<div class="math-display">{_tex_to_html(raw_eq)}</div>')
            i += 1
            continue

        if stripped.startswith("|"):
            tbl_lines: list[str] = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i])
                i += 1
            blocks.append(_render_table(tbl_lines))
            continue

        if re.match(r"^\d+\.\s+", stripped):
            items: list[str] = []
            while i < len(lines) and re.match(r"^\d+\.\s+", lines[i].strip()):
                item_txt = re.sub(r"^\d+\.\s+", "", lines[i].strip())
                i += 1
                while (
                    i < len(lines)
                    and lines[i].startswith("   ")
                    and not lines[i].strip().startswith("-")
                ):
                    item_txt += " " + lines[i].strip()
                    i += 1
                sub_bullets: list[str] = []
                while (
                    i < len(lines)
                    and lines[i].startswith("  ")
                    and lines[i].strip().startswith("- ")
                ):
                    sub_bullets.append(f"<li>{_inline_md(lines[i].strip()[2:])}</li>")
                    i += 1
                sub_html = f"<ul>{''.join(sub_bullets)}</ul>" if sub_bullets else ""
                items.append(f"<li>{_inline_md(item_txt)}{sub_html}</li>")
            blocks.append(f"<ol>{''.join(items)}</ol>")
            continue

        if stripped.startswith("- "):
            items = []
            while i < len(lines) and (
                lines[i].strip().startswith("- ")
                or (lines[i].startswith("  ") and lines[i].strip().startswith("- "))
            ):
                cur = lines[i].strip()[2:]
                i += 1
                sub: list[str] = []
                while (
                    i < len(lines)
                    and lines[i].startswith("  ")
                    and lines[i].strip().startswith("- ")
                ):
                    sub.append(f"<li>{_inline_md(lines[i].strip()[2:])}</li>")
                    i += 1
                sub_html = f"<ul>{''.join(sub)}</ul>" if sub else ""
                items.append(f"<li>{_inline_md(cur)}{sub_html}</li>")
            blocks.append(f"<ul>{''.join(items)}</ul>")
            continue

        # Standard paragraph (merge consecutive plain lines, honoring markdown 2-space breaks)
        para_parts: list[str] = []
        while (
            i < len(lines)
            and lines[i].strip()
            and not lines[i].strip().startswith(("#", "$$", "|", "---", "- "))
            and not re.match(r"^\d+\.\s+", lines[i].strip())
        ):
            raw_ln = lines[i]
            has_br = raw_ln.endswith("  ")
            seg = _inline_md(raw_ln.strip())
            para_parts.append(seg + ("<br />" if has_br else ""))
            i += 1
        cls = ' class="meta-block"' if para_parts and "Authors:" in para_parts[0] else ""
        blocks.append(f"<p{cls}>{' '.join(para_parts)}</p>")

    if in_abstract:
        blocks.append("</div>")
    _flush_figs()

    body = "\n".join(blocks)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Galvanomics Corneal Bioelectric Preprint</title>
<style>
  @page {{
    size: letter;
    margin: 0.72in 0.74in 0.76in 0.74in;
  }}
  :root {{
    --ink: #161513;
    --ink-2: #3f3c36;
    --ink-3: #6e6a61;
    --rule: #d6d1c4;
    --rule-strong: #1b1a17;
    --tint: #f6f5f0;
    --serif: "Iowan Old Style", "Palatino Linotype", Palatino, Georgia, serif;
    --sans: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    --mono: "SF Mono", Menlo, Consolas, monospace;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0 auto;
    max-width: 7.1in;
    color: var(--ink);
    font-family: var(--serif);
    font-size: 10pt;
    line-height: 1.48;
    background: #ffffff;
    -webkit-print-color-adjust: exact;
    print-color-adjust: exact;
  }}
  .preprint-kicker {{
    font-family: var(--mono);
    font-size: 7.4pt;
    letter-spacing: 0.09em;
    text-transform: uppercase;
    color: var(--ink-3);
    border-bottom: 1.5px solid var(--rule-strong);
    padding-bottom: 5px;
    margin-bottom: 14px;
    display: flex;
    justify-content: space-between;
    gap: 18px;
  }}
  h1 {{
    font-size: 16.5pt;
    line-height: 1.24;
    font-weight: 700;
    margin: 0 0 10px 0;
    letter-spacing: -0.01em;
  }}
  h2 {{
    font-size: 12pt;
    font-weight: 700;
    margin: 18px 0 7px 0;
    border-bottom: 0.75px solid var(--rule);
    padding-bottom: 3px;
    break-after: avoid;
  }}
  h3 {{
    font-size: 10.4pt;
    font-weight: 700;
    margin: 13px 0 5px 0;
    color: var(--ink);
    break-after: avoid;
  }}
  p {{ margin: 0 0 8px 0; text-align: justify; hyphens: auto; }}
  p.meta-block {{
    font-family: var(--sans);
    font-size: 8.6pt;
    line-height: 1.45;
    color: var(--ink-2);
    text-align: left;
    margin-bottom: 12px;
  }}
  .abstract-box {{
    background: var(--tint);
    border-top: 1.25px solid var(--rule-strong);
    border-bottom: 1.25px solid var(--rule-strong);
    padding: 10px 14px 11px 14px;
    margin: 10px 0 14px 0;
    font-size: 9.3pt;
    line-height: 1.44;
  }}
  .abstract-box h2 {{
    font-family: var(--mono);
    font-size: 8pt;
    text-transform: uppercase;
    letter-spacing: 0.1em;
    border: none;
    margin: 0 0 5px 0;
    padding: 0;
  }}
  .abstract-box p {{ margin: 0; }}
  hr.sec-rule {{ display: none; }}
  ul, ol {{ margin: 4px 0 9px 0; padding-left: 20px; }}
  li {{ margin-bottom: 3.5px; text-align: justify; }}
  code {{
    font-family: var(--mono);
    font-size: 8.4pt;
    background: #f3f1ea;
    padding: 0.5px 3.5px;
    border-radius: 2px;
  }}
  .xref {{ color: #1d4ed8; }}
  .math-inline {{
    font-family: "Times New Roman", Times, var(--serif);
    font-style: italic;
    white-space: nowrap;
  }}
  .math-display {{
    font-family: "Times New Roman", Times, var(--serif);
    font-style: italic;
    font-size: 10.5pt;
    text-align: center;
    margin: 9px 0 10px 0;
    padding: 4px 0;
    break-inside: avoid;
  }}
  .mtext {{ font-style: normal; font-family: var(--serif); }}
  .mop {{ font-style: normal; font-size: 1.15em; vertical-align: -0.05em; }}
  .mbar {{ text-decoration: overline; }}
  .mquad {{ display: inline-block; width: 1.8em; }}
  .mspc {{ display: inline-block; width: 0.9em; }}
  .mfrac {{
    display: inline-flex;
    flex-direction: column;
    vertical-align: middle;
    text-align: center;
    font-size: 0.9em;
    margin: 0 2px;
  }}
  .mfrac .mnum {{
    border-bottom: 0.8px solid var(--ink);
    padding: 0 3px 1px 3px;
    line-height: 1.1;
  }}
  .mfrac .mden {{ padding: 1px 3px 0 3px; line-height: 1.1; }}
  .msqrt {{ display: inline-block; }}
  .msqrt .mrad {{ border-top: 0.75px solid var(--ink); padding-top: 1px; }}
  .table-wrap {{ margin: 10px 0 12px 0; break-inside: avoid; }}
  table.booktabs {{
    width: 100%;
    border-collapse: collapse;
    font-family: var(--sans);
    font-size: 8.1pt;
    line-height: 1.32;
    border-top: 1.4px solid var(--rule-strong);
    border-bottom: 1.4px solid var(--rule-strong);
  }}
  table.booktabs thead th {{
    border-bottom: 0.9px solid var(--rule-strong);
    padding: 4.5px 5px;
    font-weight: 700;
    color: var(--ink);
  }}
  table.booktabs tbody td {{
    padding: 4px 5px;
    border-bottom: 0.5px solid #e7e3d8;
    font-variant-numeric: tabular-nums;
  }}
  table.booktabs tbody tr:last-child td {{ border-bottom: none; }}
  table.booktabs code {{ font-size: 7.7pt; }}
  figure.paper-fig {{
    margin: 12px 0 14px 0;
    padding: 8px 10px;
    border: 0.75px solid var(--rule);
    background: #fcfbf8;
    break-inside: avoid;
  }}
  figure.paper-fig .svg-box svg {{
    width: 100%;
    height: auto;
    display: block;
  }}
  figure.paper-fig figcaption {{
    margin-top: 6px;
    font-family: var(--sans);
    font-size: 8.1pt;
    line-height: 1.38;
    color: var(--ink-2);
    text-align: left;
  }}
</style>
</head>
<body>
<div class="preprint-kicker">
  <span>Piatra Institute &middot; Galvanomics Preprint</span>
  <span>Prospective Blinded Counter: 0 &middot; Frozen Archives</span>
</div>
{body}
</body>
</html>
"""


def find_chrome() -> str | None:
    for cand in CHROME_CANDIDATES:
        if Path(cand).exists():
            return cand
    return shutil.which("google-chrome") or shutil.which("chromium")


def main() -> int:
    md_text = MANUSCRIPT_MD.read_text(encoding="utf-8")
    html_doc = render_manuscript_html(md_text)
    OUT_HTML.write_text(html_doc, encoding="utf-8")
    print(f"wrote {OUT_HTML} ({OUT_HTML.stat().st_size / 1024:.1f} KiB)")

    chrome = find_chrome()
    if chrome is None:
        print("Chrome/Chromium not found; skipped PDF export.")
        return 0

    with tempfile.TemporaryDirectory(prefix="galvanomics_preprint_chrome_") as profile_dir:
        cmd = [
            chrome,
            "--headless=new",
            "--no-sandbox",
            f"--user-data-dir={profile_dir}",
            "--no-pdf-header-footer",
            f"--print-to-pdf={OUT_PDF}",
            OUT_HTML.as_uri(),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        pdf_ok = (
            OUT_PDF.exists()
            and OUT_PDF.stat().st_size > 1024
            and OUT_PDF.read_bytes().startswith(b"%PDF-")
            and b"%%EOF" in OUT_PDF.read_bytes()[-128:]
        )
        if not pdf_ok:
            print(proc.stderr)
            return 1

    print(f"wrote {OUT_PDF} ({OUT_PDF.stat().st_size / 1024:.1f} KiB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
