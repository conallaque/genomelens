# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shell and stylesheet of a standalone page the documents stage writes beside the report (E39).

Layer: a page component beside `report/start_here.py`, which it follows: a skip link, one `h1` in a `header`, one `main` landmark, one `h2` for each section, and the tokens of light, dark and print. The dark tokens are for the screen
only (a browser in dark mode prints a page light: `tests/unit/test_start_here_print_e33.py`, ledger E-330), so the print tokens are not overridden by them on specificity. A page that uses this shell writes only its own body and
its own extra rules: `shell(...)` returns the whole document. Pure: the same arguments give the same page.
"""
from __future__ import annotations

import html

TOKENS_CSS = """
:root{color-scheme:light dark;--bg:#fbfaf7;--card:#fff;--ink:#1d2430;--soft:#4b5565;--line:#d9dde3;--accent:#1f5f8b;
--accent-ink:#fff;--warn-bg:#fff4dc;--warn-line:#d9a21b;--ok:#216e39;--bad:#8f2a2a;--shadow:0 1px 2px rgba(20,30,50,.08)}
/* the dark tokens are for the screen: on paper the page is always light, from a browser in either scheme */
@media screen and (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#14181f;--card:#1c222c;--ink:#e8ecf2;--soft:#aab4c3;
--line:#34404f;--accent:#7db7e6;--accent-ink:#0f1722;--warn-bg:#2d2610;--warn-line:#c9a227;--ok:#7fd49a;--bad:#ff9d9d;--shadow:none}}
@media screen{:root[data-theme="dark"]{--bg:#14181f;--card:#1c222c;--ink:#e8ecf2;--soft:#aab4c3;--line:#34404f;--accent:#7db7e6;
--accent-ink:#0f1722;--warn-bg:#2d2610;--warn-line:#c9a227;--ok:#7fd49a;--bad:#ff9d9d;--shadow:none}}
"""

BASE_CSS = """
*{box-sizing:border-box}html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--ink);font:17px/1.6 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
a{color:var(--accent);text-underline-offset:3px}a:focus-visible,.skip:focus,.scroll:focus-visible{outline:3px solid var(--accent);outline-offset:3px}
.skip{position:absolute;left:-999px;top:8px;background:var(--card);padding:8px 14px;border-radius:6px;z-index:5}
.skip:focus{left:12px}
.wrap{max-width:1080px;margin:0 auto;padding:0 28px}
header.top{padding:44px 0 8px}
.eyebrow{margin:0 0 6px;color:var(--soft);font-size:15px;letter-spacing:.06em;text-transform:uppercase}
h1{margin:0 0 10px;font-size:42px;line-height:1.12;letter-spacing:-.01em}
.lede{margin:0;max-width:38em;font-size:20px;color:var(--soft)}
h2{margin:0 0 12px;font-size:26px;line-height:1.25}
h3{margin:22px 0 6px;font-size:19px;line-height:1.3}
section{margin:38px 0}
.prose{max-width:44em}.prose p{margin:0 0 10px}
.box{background:var(--warn-bg);border:1px solid var(--warn-line);border-left-width:6px;border-radius:10px;padding:16px 22px}
.box h2{font-size:21px;margin-bottom:8px}.box ul{margin:0;padding-left:1.2em}.box li{margin:4px 0}
.scroll{overflow-x:auto;border:1px solid var(--line);border-radius:10px;background:var(--card)}
table{border-collapse:collapse;width:100%;font-size:15.5px;line-height:1.45}
caption{caption-side:top;text-align:left;padding:10px 14px 4px;color:var(--soft);font-size:15px}
th,td{padding:8px 12px;border-top:1px solid var(--line);text-align:left;vertical-align:top}
thead th{border-top:0;background:var(--bg);font-weight:650}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}td.n{white-space:nowrap}
.chip{display:inline-block;padding:1px 9px;border:1.5px solid var(--line);border-radius:999px;font-size:14px;font-weight:650;white-space:nowrap}
.chip.pass{border-color:var(--ok);color:var(--ok)}.chip.miss{border-color:var(--bad);color:var(--bad);border-style:dashed}
.chip.consistent{border-color:var(--accent);color:var(--accent)}
.note{color:var(--soft);font-size:15px;margin:8px 0 0}
dl.facts{display:grid;grid-template-columns:max-content 1fr;gap:6px 24px;margin:8px 0 0}
dl.facts dt{font-weight:650}dl.facts dd{margin:0}
ul.plain{margin:0;padding-left:1.2em;max-width:46em}ul.plain li{margin:6px 0}
footer{margin:44px 0 52px;padding-top:16px;border-top:1px solid var(--line);color:var(--soft);font-size:15px}
@media (max-width:640px){body{font-size:16px}h1{font-size:34px}.lede{font-size:18px}.wrap{padding:0 16px}dl.facts{grid-template-columns:1fr;gap:2px}dl.facts dd{margin-bottom:8px}}
@media print{:root{--bg:#fff;--card:#fff;--ink:#000;--soft:#222;--line:#999;--warn-bg:#fff;--ok:#000;--bad:#000;--shadow:none}
body{font-size:11pt}.skip{display:none}.wrap{max-width:none;padding:0}section{margin:16px 0}a{color:#000}
.scroll{overflow:visible;border-color:#999}table{font-size:9.5pt}tr,.box{break-inside:avoid}th,td{overflow-wrap:break-word}.chip{border-color:#000;color:#000}}
"""


def shell(*, title: str, eyebrow: str, lede: str, skip_to: str, skip_text: str, body: str, footer: str, extra_css: str = "") -> str:
    """The whole document. `body` is the page's sections (each a `<section aria-labelledby=...>` with its own `h2`); `footer` is already escaped HTML."""
    esc = html.escape
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)}</title>
<style>{TOKENS_CSS}{BASE_CSS}{extra_css}</style>
</head>
<body>
<a class="skip" href="#{esc(skip_to)}">{esc(skip_text)}</a>
<div class="wrap">
<header class="top">
<p class="eyebrow">{esc(eyebrow)}</p>
<h1>{esc(title)}</h1>
<p class="lede">{esc(lede)}</p>
</header>
<main>
{body}
</main>
<footer>{footer}</footer>
</div>
</body>
</html>
"""
