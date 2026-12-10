# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The page `tools/run/web.py` serves: one HTML document with its style and script inline, and nothing from elsewhere.

It is kept as a Python string because the repository ignores every `*.html` file (run outputs are HTML). The server
fills in two values per response: the session key the script sends with each change, and the nonce that the page's
Content-Security-Policy requires of its one style block and its one script block. All text the page shows from a
run (file names, log lines) is set with `textContent`, never parsed as HTML.

The form is built from the server's schema (one field per parser option). What the page adds is presentation only:
a short hint per field (the parser's full help is one click away), units, friendlier names for choices and report
pages, and a status line that reads the run's log.
"""
from __future__ import annotations

import html

_PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="genomelens-key" content="__KEY__">
<title>GenomeLens · Local run</title>
<link rel="icon" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='8' fill='%232f6fdc'/%3E%3Cpath d='M11 6.5c0 5.5 10 5.5 10 9.5s-10 4-10 9.5M21 6.5c0 5.5-10 5.5-10 9.5s10 4 10 9.5' fill='none' stroke='white' stroke-width='2.4' stroke-linecap='round'/%3E%3C/svg%3E">
<style nonce="__NONCE__">
:root {
  --bg: #f4f6fa; --surface: #fff; --surface-2: #f8fafc; --ink: #172033; --ink-2: #3a4558; --muted: #667085;
  --line: #e3e8ef; --line-strong: #cbd3df; --accent: #2f6fdc; --accent-hover: #2560c9; --accent-ink: #fff;
  --accent-soft: #e9f0fd; --ok: #11805a; --ok-soft: #e6f5ee; --warn: #9a5b05; --warn-soft: #fdf3e1; --bad: #c0362c;
  --bad-soft: #fdecea; --chip: #eef2f7; --shadow: 0 1px 2px rgba(16, 24, 40, .04), 0 4px 14px rgba(16, 24, 40, .05);
  --mono: ui-monospace, SFMono-Regular, Menlo, monospace; --radius: 14px; color-scheme: light;
}
@media (prefers-color-scheme: dark) {
  :root { --bg: #0d1117; --surface: #151b24; --surface-2: #1a212b; --ink: #e6ecf3; --ink-2: #c3cdd9; --muted: #93a0b1;
    --line: #252f3d; --line-strong: #364253; --accent: #6aa1ff; --accent-hover: #86b3ff; --accent-ink: #0b1220;
    --accent-soft: #1a2944; --ok: #4cc690; --ok-soft: #10281d; --warn: #f0b552; --warn-soft: #2c2310; --bad: #ff8073;
    --bad-soft: #331a18; --chip: #1e2632; --shadow: none; color-scheme: dark; }
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--bg); color: var(--ink); padding-bottom: 96px; -webkit-font-smoothing: antialiased;
  font: 14px/1.5 -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; }
.wrap { max-width: 1440px; margin: 0 auto; padding: 18px 28px 8px; }
.hidden { display: none !important; }
a { color: var(--accent); text-decoration: none; }
a:hover { text-decoration: underline; }
.ic { width: 18px; height: 18px; fill: none; stroke: currentColor; stroke-width: 2; stroke-linecap: round;
  stroke-linejoin: round; flex: none; }
.muted { color: var(--muted); }
.small { font-size: 12.5px; }

/* header */
header.top { display: flex; align-items: center; justify-content: space-between; gap: 16px; margin-bottom: 18px; }
.brand { display: flex; align-items: center; gap: 12px; }
.logo { width: 36px; height: 36px; flex: none; }
.brand-name { font-size: 18px; font-weight: 700; letter-spacing: -.01em; line-height: 1.2; }
.brand-sub { color: var(--muted); font-size: 12.5px; }
.privacy { position: relative; }
.privacy > summary { list-style: none; display: inline-flex; align-items: center; gap: 7px; padding: 7px 13px;
  border-radius: 999px; background: var(--ok-soft); color: var(--ok); font-weight: 650; font-size: 13px; cursor: pointer;
  user-select: none; }
.privacy > summary::-webkit-details-marker { display: none; }
.privacy > summary .ic { width: 15px; height: 15px; }
.privacy-pop { position: absolute; right: 0; top: calc(100% + 8px); width: 390px; z-index: 30; background: var(--surface);
  border: 1px solid var(--line); border-radius: 12px; box-shadow: 0 14px 34px rgba(16, 24, 40, .16); padding: 14px 16px;
  font-size: 13px; color: var(--ink-2); }
.privacy-pop p { margin: 0 0 8px; }
.privacy-pop p:last-child { margin: 0; }
.privacy-pop code { font-family: var(--mono); font-size: 12px; background: var(--chip); padding: 1px 6px; border-radius: 5px;
  overflow-wrap: anywhere; }

/* layout and cards */
.layout { display: grid; grid-template-columns: minmax(0, 10fr) minmax(0, 12fr); gap: 20px; align-items: start; }
@media (max-width: 1080px) {           /* one column, in step order: files, details, run */
  .layout { display: flex; flex-direction: column; }
  .layout > div { display: contents; }
  #files-card { order: 1; } #opts-card { order: 2; } #run-card { order: 3; }
}
.card { background: var(--surface); border: 1px solid var(--line); border-radius: var(--radius); box-shadow: var(--shadow);
  padding: 18px 20px 20px; margin-bottom: 20px; }
.card-h { display: flex; align-items: center; gap: 10px; margin-bottom: 14px; flex-wrap: wrap; }
.card-h h2 { font-size: 16px; font-weight: 650; margin: 0; letter-spacing: -.005em; }
.card-note { color: var(--muted); font-size: 12.5px; margin-left: auto; }
.step { display: inline-grid; place-items: center; width: 24px; height: 24px; border-radius: 50%; background: var(--accent-soft);
  color: var(--accent); font-size: 12.5px; font-weight: 700; }
.hint { color: var(--muted); font-size: 12.5px; margin: 6px 0 0; }
.lead { margin: -6px 0 4px; }

/* files */
.drop { border: 1.5px dashed var(--line-strong); border-radius: 12px; background: var(--surface-2); padding: 22px 18px 18px;
  text-align: center; cursor: pointer; transition: border-color .15s, background .15s; }
.drop:hover { border-color: var(--accent); }
.drop.over { border-color: var(--accent); background: var(--accent-soft); }
.drop > .ic { width: 30px; height: 30px; color: var(--accent); stroke-width: 1.8; }
.drop-title { font-size: 16px; font-weight: 650; margin-top: 4px; }
.drop-sub { color: var(--muted); margin-top: 2px; }
.like-link { color: var(--accent); font-weight: 600; }
.kinds { list-style: none; padding: 0; margin: 14px 0 0; display: grid; gap: 6px; text-align: left; }
.kinds li { font-size: 12.5px; color: var(--muted); background: var(--surface); border: 1px solid var(--line); border-radius: 8px;
  padding: 6px 10px; }
.kinds b { color: var(--ink-2); font-weight: 650; margin-right: 6px; }
.path-box { margin-top: 12px; }
.compare-row { margin-top: 16px; padding-top: 14px; border-top: 1px solid var(--line); display: grid; gap: 6px; }
.compare-row > label { font-size: 13px; font-weight: 600; color: var(--ink-2); }
.compare-row .hint { margin: 0; }
.path-box > summary { cursor: pointer; color: var(--ink-2); font-size: 13px; font-weight: 600; }
.row { display: flex; gap: 8px; margin-top: 8px; }
.msg { margin: 12px 0 0; padding: 8px 12px; border-radius: 9px; font-size: 13px; }
.msg.bad { background: var(--bad-soft); color: var(--bad); }
.msg.warn { background: var(--warn-soft); color: var(--warn); }
.msg.ok { background: var(--ok-soft); color: var(--ok); }
.empty { color: var(--muted); font-size: 13px; margin: 14px 0 0; text-align: center; }
.file-list { list-style: none; padding: 0; margin: 14px 0 0; display: grid; gap: 8px; }
.file { display: grid; grid-template-columns: auto minmax(0, 1fr) minmax(160px, 220px) auto; align-items: center; gap: 12px;
  padding: 10px 8px 10px 10px; border: 1px solid var(--line); border-radius: 11px; background: var(--surface); }
.file.needs-role { border-color: color-mix(in srgb, var(--warn) 45%, var(--line)); background: var(--warn-soft); }
.file.invalid { border-color: var(--bad); }
.ftag { display: inline-grid; place-items: center; min-width: 40px; height: 40px; padding: 0 6px; border-radius: 10px;
  font-size: 11px; font-weight: 800; letter-spacing: .04em; }
.t-blue { background: #e8f0fe; color: #2459c4; } .t-red { background: #fde8ea; color: #b4233a; }
.t-violet { background: #f1eafd; color: #6b3fc4; } .t-teal { background: #e3f5f3; color: #0f766e; }
.t-amber { background: #fdf1dc; color: #9a5b05; } .t-gray { background: var(--chip); color: var(--muted); }
@media (prefers-color-scheme: dark) {
  .t-blue { background: #1b2a44; color: #8fb6ff; } .t-red { background: #3a1b22; color: #ff8fa0; }
  .t-violet { background: #2a2140; color: #c3a5ff; } .t-teal { background: #12302d; color: #5fd4c4; }
  .t-amber { background: #33270f; color: #f0b552; }
}
.fmain { min-width: 0; }
.fname { font-weight: 600; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
.fmeta { color: var(--muted); font-size: 12.5px; }
.frole { display: grid; gap: 4px; justify-items: start; min-width: 0; }
.upl { display: flex; align-items: center; gap: 8px; margin-top: 4px; }
progress { -webkit-appearance: none; appearance: none; width: 150px; height: 6px; border: 0; border-radius: 999px;
  background: var(--chip); overflow: hidden; }
progress::-webkit-progress-bar { background: var(--chip); border-radius: 999px; }
progress::-webkit-progress-value { background: var(--accent); border-radius: 999px; }
progress::-moz-progress-bar { background: var(--accent); }
.note { color: var(--warn); font-size: 12px; margin: 4px 0 0; }

/* controls */
input[type=text], select { font: inherit; color: var(--ink); background-color: var(--surface); border: 1px solid var(--line-strong);
  border-radius: 9px; padding: 8px 10px; width: 100%; min-width: 0; transition: border-color .12s, box-shadow .12s; }
input[type=text]::placeholder { color: var(--muted); opacity: .7; }
input[type=text]:focus, select:focus { outline: none; border-color: var(--accent);
  box-shadow: 0 0 0 3px color-mix(in srgb, var(--accent) 22%, transparent); }
select { -webkit-appearance: none; appearance: none; padding-right: 32px; background-repeat: no-repeat;
  background-position: right 10px center; background-size: 16px;
  background-image: url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 20 20' fill='none' stroke='%23808a9a' stroke-width='1.8' stroke-linecap='round' stroke-linejoin='round'%3E%3Cpath d='M6 8l4 4 4-4'/%3E%3C/svg%3E"); }
input:disabled, select:disabled { opacity: .55; cursor: not-allowed; }
.btn { font: inherit; font-weight: 600; display: inline-flex; align-items: center; justify-content: center; gap: 7px;
  border: 1px solid var(--line-strong); background: var(--surface); color: var(--ink); border-radius: 9px; padding: 8px 14px;
  cursor: pointer; white-space: nowrap; transition: background .12s, border-color .12s; }
.btn:hover { background: var(--surface-2); text-decoration: none; }
.btn.primary { background: var(--accent); border-color: var(--accent); color: var(--accent-ink); }
.btn.primary:hover { background: var(--accent-hover); border-color: var(--accent-hover); }
.btn:disabled { opacity: .45; cursor: not-allowed; }
.btn.big { width: 100%; padding: 11px 18px; font-size: 15px; }
.btn.small { padding: 5px 10px; font-size: 12.5px; }
.btn.ghost { background: transparent; border-color: transparent; color: var(--accent); }
.btn .ic { width: 16px; height: 16px; }
.link { font: inherit; border: 0; background: none; color: var(--accent); padding: 0; cursor: pointer; font-weight: 600; }
.link:hover { text-decoration: underline; }
.icon-btn { border: 0; background: none; color: var(--muted); width: 32px; height: 32px; border-radius: 8px;
  display: inline-grid; place-items: center; cursor: pointer; }
.icon-btn:hover { background: var(--bad-soft); color: var(--bad); }
.icon-btn:disabled { opacity: .35; cursor: not-allowed; background: none; color: var(--muted); }
.btn:focus-visible, .icon-btn:focus-visible, summary:focus-visible, .link:focus-visible, .switch:focus-visible,
.more:focus-visible, .drop:focus-visible, .tile:focus-visible { outline: 3px solid color-mix(in srgb, var(--accent) 35%, transparent);
  outline-offset: 2px; }
code.flag { font-family: var(--mono); font-size: 11px; color: var(--muted); background: var(--chip); padding: 2px 6px;
  border-radius: 5px; white-space: nowrap; font-weight: 400; }

/* the form */
details.section { border-top: 1px solid var(--line); }
details.section:first-of-type { border-top: 0; }
details.section > summary { list-style: none; display: flex; align-items: center; gap: 10px; padding: 13px 2px; cursor: pointer;
  user-select: none; }
details.section > summary::-webkit-details-marker { display: none; }
details.section > summary::before { content: ""; width: 7px; height: 7px; border-right: 2px solid var(--muted);
  border-bottom: 2px solid var(--muted); transform: rotate(-45deg); transition: transform .15s; margin: 0 4px 0 3px; }
details.section[open] > summary::before { transform: rotate(45deg); }
.sec-title { font-weight: 650; font-size: 14.5px; }
.sec-note { color: var(--muted); font-size: 12.5px; }
.sec-count { margin-left: auto; font-size: 11.5px; font-weight: 700; color: var(--accent); background: var(--accent-soft);
  padding: 2px 9px; border-radius: 999px; }
.fields { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 16px 22px; padding: 2px 2px 18px; }
.field.wide { grid-column: 1 / -1; }
.label-row { display: flex; justify-content: space-between; align-items: baseline; gap: 8px; margin-bottom: 6px; }
.label-row label, .check-row label { font-weight: 600; font-size: 13.5px; }
.unit-wrap { position: relative; }
.unit-wrap input { padding-right: 56px; }
.unit { position: absolute; right: 11px; top: 50%; transform: translateY(-50%); color: var(--muted); font-size: 12.5px;
  pointer-events: none; }
.check-row { display: flex; align-items: center; gap: 10px; min-height: 22px; }
.check-row label { cursor: pointer; }
.check-row .flag { margin-left: auto; }
.field.dim { opacity: .55; }
.more { font: inherit; font-size: 12px; border: 0; background: none; color: var(--accent); padding: 0; cursor: pointer;
  font-weight: 600; white-space: nowrap; }
.fullhelp { font-size: 12.5px; color: var(--ink-2); background: var(--surface-2); border: 1px solid var(--line);
  border-radius: 8px; padding: 8px 10px; margin: 6px 0 0; }
.field-err { color: var(--bad); font-size: 12.5px; font-weight: 600; margin: 6px 0 0; }
.field.invalid input[type=text], .field.invalid select { border-color: var(--bad);
  box-shadow: 0 0 0 3px color-mix(in srgb, var(--bad) 16%, transparent); }
.switch { -webkit-appearance: none; appearance: none; width: 36px; height: 22px; border-radius: 999px; margin: 0;
  background: var(--line-strong); position: relative; cursor: pointer; flex: none; transition: background .15s; }
.switch::after { content: ""; position: absolute; top: 3px; left: 3px; width: 16px; height: 16px; border-radius: 50%;
  background: #fff; box-shadow: 0 1px 2px rgba(0, 0, 0, .25); transition: transform .15s; }
.switch:checked { background: var(--accent); }
.switch:checked::after { transform: translateX(14px); }
.switch:disabled { cursor: not-allowed; }

/* run */
.st { display: flex; gap: 12px; align-items: flex-start; min-width: 0; }
.st.big { padding: 14px 16px; border-radius: 12px; background: var(--surface-2); border: 1px solid var(--line); }
.st.big.st-ok { background: var(--ok-soft); border-color: transparent; }
.st.big.st-warn { background: var(--warn-soft); border-color: transparent; }
.st.big.st-bad { background: var(--bad-soft); border-color: transparent; }
.st-ic { display: inline-grid; place-items: center; width: 26px; height: 26px; flex: none; }
.st-ic .ic { width: 22px; height: 22px; }
.st-text { min-width: 0; }
.st-title { font-weight: 650; }
.st.big .st-title { font-size: 15.5px; }
.st-sub { color: var(--muted); font-size: 13px; overflow-wrap: anywhere; }
.st-idle .st-ic, .st-muted .st-ic { color: var(--muted); }
.st-ready .st-ic, .st-ok .st-ic { color: var(--ok); }
.st-warn .st-ic { color: var(--warn); }
.st-bad .st-ic { color: var(--bad); }
.st-busy .st-ic { color: var(--accent); }
.spinner { width: 20px; height: 20px; border-radius: 50%; border: 2.5px solid color-mix(in srgb, var(--accent) 25%, transparent);
  border-top-color: var(--accent); animation: spin .8s linear infinite; }
@keyframes spin { to { transform: rotate(360deg); } }
@media (prefers-reduced-motion: reduce) { .spinner { animation-duration: 2.4s; } * { transition: none !important; } }
.chips { list-style: none; padding: 0; margin: 12px 0 0; display: flex; flex-wrap: wrap; gap: 6px; }
.chip { display: inline-flex; gap: 6px; align-items: baseline; font-size: 12.5px; background: var(--chip); border-radius: 999px;
  padding: 3px 10px; max-width: 100%; }
.chip-k { color: var(--muted); }
.chip-v { font-weight: 600; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
#reports { margin-top: 16px; }
.rgroup { margin-top: 16px; }
.rgroup h3 { font-size: 11.5px; letter-spacing: .06em; text-transform: uppercase; color: var(--muted); margin: 0 0 8px;
  font-weight: 700; }
.tiles { display: grid; grid-template-columns: repeat(auto-fill, minmax(165px, 1fr)); gap: 8px; }
.tile { display: grid; gap: 1px; padding: 9px 11px; border: 1px solid var(--line); border-radius: 10px; background: var(--surface);
  color: var(--ink); transition: border-color .12s, background .12s; min-width: 0; }
.tile:hover { border-color: var(--accent); background: var(--accent-soft); text-decoration: none; }
.tile-name { font-weight: 600; font-size: 13.5px; }
.tile-file { color: var(--muted); font-size: 11px; font-family: var(--mono); overflow: hidden; text-overflow: ellipsis;
  white-space: nowrap; }
.datafiles { display: flex; flex-wrap: wrap; gap: 6px 16px; }
.datafile { font-family: var(--mono); font-size: 12px; }
details.box { margin-top: 14px; border: 1px solid var(--line); border-radius: 10px; background: var(--surface-2); }
details.box > summary { cursor: pointer; padding: 9px 12px; font-size: 13px; font-weight: 600; color: var(--ink-2); }
details.box[open] > summary { border-bottom: 1px solid var(--line); }
pre { font-family: var(--mono); font-size: 11.5px; line-height: 1.55; margin: 0; padding: 10px 12px; white-space: pre-wrap;
  overflow-wrap: anywhere; color: var(--ink-2); }
#log { max-height: 320px; overflow: auto; }
.cmd-wrap { position: relative; }
.cmd-wrap pre { padding-right: 96px; }
.cmd-wrap .btn { position: absolute; top: 8px; right: 8px; }

/* earlier runs */
.runs table { width: 100%; border-collapse: collapse; }
.runs th { text-align: left; font-size: 11.5px; letter-spacing: .05em; text-transform: uppercase; color: var(--muted);
  font-weight: 700; padding: 8px 10px; border-bottom: 1px solid var(--line); }
.runs td { padding: 10px; border-bottom: 1px solid var(--line); font-size: 13.5px; }
.runs tr:last-child td { border-bottom: 0; }
.runs tr.current td { background: var(--accent-soft); }
.runs td.name { font-weight: 600; overflow-wrap: anywhere; }
.runs th.right, .runs td.right { text-align: right; }
.runs td.right { white-space: nowrap; }
.runs td.right > * + * { margin-left: 6px; }
.pill { display: inline-block; font-size: 12px; font-weight: 700; padding: 2px 9px; border-radius: 999px; background: var(--chip);
  color: var(--muted); }
.p-succeeded { background: var(--ok-soft); color: var(--ok); }
.p-failed, .p-interrupted { background: var(--bad-soft); color: var(--bad); }
.p-running, .p-queued { background: var(--accent-soft); color: var(--accent); }

/* the bar that stays at the bottom */
.actionbar { position: fixed; left: 0; right: 0; bottom: 0; z-index: 20; border-top: 1px solid var(--line);
  background: color-mix(in srgb, var(--bg) 84%, transparent); -webkit-backdrop-filter: saturate(1.4) blur(12px);
  backdrop-filter: saturate(1.4) blur(12px); }
.ab-inner { max-width: 1440px; margin: 0 auto; padding: 12px 28px; display: flex; align-items: center; gap: 16px; }
.ab-status { flex: 1; min-width: 0; }
.ab-status .st-sub { white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
.ab-actions { display: flex; gap: 8px; flex: none; }
#run { padding: 10px 22px; font-size: 14.5px; }
@media (max-width: 640px) {
  .wrap { padding: 14px 16px 8px; } .ab-inner { padding: 10px 16px; } .fields { grid-template-columns: minmax(0, 1fr); }
  .file { grid-template-columns: auto minmax(0, 1fr) auto; } .frole { grid-column: 2 / -1; grid-row: 2; }
  .privacy-pop { width: min(390px, calc(100vw - 32px)); } .brand-sub { display: none; }
}
/* first-run reference data (C10, 2026-11-24) */
.data-card { margin: 0 0 18px; border-color: color-mix(in srgb, var(--warn) 40%, var(--line)); }
.data-card p { margin: 0 0 10px; max-width: 78ch; }
.data-list { list-style: none; padding: 0; margin: 0 0 12px; display: grid; gap: 6px; }
.data-list li { display: flex; align-items: baseline; gap: 10px; padding: 7px 11px; border: 1px solid var(--line); border-radius: 9px;
  background: var(--surface-2); font-size: 13.5px; }
.data-list .dot { width: 9px; height: 9px; border-radius: 50%; flex: none; background: var(--warn); transform: translateY(0); }
.data-list li.have .dot { background: var(--ok); }
.data-list .what { font-weight: 600; }
.data-list .cost { color: var(--muted); margin-left: auto; font-size: 12.5px; text-align: right; }
.data-ask { padding: 12px 14px; border: 1px solid var(--line); border-radius: 10px; background: var(--surface-2); margin: 0 0 10px; }
.data-ask ul { margin: 6px 0 10px; padding-left: 20px; }
.data-actions { display: flex; gap: 8px; flex-wrap: wrap; align-items: center; }
.data-have { margin: 0 0 12px; border: 1px solid var(--line); border-radius: 10px; background: var(--surface-2); }
.data-have > summary { cursor: pointer; padding: 9px 12px; font-size: 13px; font-weight: 600; color: var(--ink-2); }
.data-have[open] > summary { border-bottom: 1px solid var(--line); }
.data-have .inner { padding: 12px 14px; }
.data-have .inner > p { margin: 0 0 10px; }
.data-have input[type=text] { flex: 1 1 340px; min-width: 0; }
.data-have .data-ask { background: var(--surface); margin: 12px 0 0; }
/* ClinVar freshness (2026-11-24): one line when the reference data is all here */
.data-fresh { margin: -6px 0 16px; color: var(--ink-2); font-size: 13.5px; }
.data-fresh.old { color: var(--warn); }
/* start here (C10, 2026-11-24): a short guide for a first visit */
.top-actions { display: flex; align-items: center; gap: 10px; }
dialog.start { width: min(640px, calc(100vw - 32px)); max-height: calc(100vh - 48px); overflow: auto; border: 1px solid var(--line-strong);
  border-radius: 14px; background: var(--surface); color: var(--ink); padding: 22px 26px; box-shadow: 0 24px 60px rgba(0, 0, 0, .28); }
dialog.start::backdrop { background: rgba(15, 23, 42, .45); }
dialog.start h2 { margin: 0 0 6px; font-size: 20px; letter-spacing: -.01em; }
dialog.start .lead { color: var(--ink-2); margin: 0 0 14px; }
dialog.start ol { margin: 0 0 14px; padding-left: 22px; display: grid; gap: 9px; }
dialog.start .good { border-top: 1px solid var(--line); padding-top: 12px; margin: 0 0 16px; display: grid; gap: 8px; }
dialog.start .good p { margin: 0; }
/* choose two runs and compare them; run one again (2026-11-28): plain structure, to be styled with the rest of the page */
.runs th.sel, .runs td.sel { width: 34px; text-align: center; }
.compare-bar { display: flex; align-items: center; gap: 12px; flex-wrap: wrap; padding: 12px 10px 0; border-top: 1px solid var(--line); }
.compare-bar .hint { margin: 0; flex: 1; min-width: 200px; }
.cmp h3 { margin: 20px 0 6px; font-size: 15px; }
.cmp ul { margin: 6px 0; padding-left: 20px; }
.cmp details { margin: 8px 0; }
.cmp summary { cursor: pointer; font-weight: 600; }
.cmp td.num, .cmp th.num { text-align: right; white-space: nowrap; }
dialog.start label { display: block; margin: 12px 0 4px; font-weight: 600; }
dialog.start select { width: 100%; }
dialog.start .again-compare { display: flex; align-items: center; gap: 8px; font-weight: 400; margin-top: 14px; }
#data-log { max-height: 180px; overflow: auto; font-size: 12px; margin: 10px 0 0; padding: 10px 12px; border-radius: 9px; background: var(--chip);
  white-space: pre-wrap; }
</style>
</head>
<body>
<div class="wrap">
<header class="top">
  <div class="brand">
    <svg class="logo" viewBox="0 0 32 32" aria-hidden="true"><defs><linearGradient id="glg" x1="0" y1="0" x2="1" y2="1">
      <stop offset="0" stop-color="#4b8cf5"/><stop offset="1" stop-color="#2052c9"/></linearGradient></defs>
      <rect width="32" height="32" rx="9" fill="url(#glg)"/>
      <path d="M11 6.5c0 5.5 10 5.5 10 9.5s-10 4-10 9.5M21 6.5c0 5.5-10 5.5-10 9.5s10 4 10 9.5" fill="none" stroke="#fff"
        stroke-width="2.2" stroke-linecap="round"/>
      <path d="M13 8h6M12.6 16h6.8M13 24h6" stroke="#fff" stroke-opacity=".7" stroke-width="1.8" stroke-linecap="round"/></svg>
    <div><div class="brand-name">GenomeLens</div><div class="brand-sub">Local analysis on this Mac</div></div>
  </div>
  <div class="top-actions">
    <button type="button" class="btn" id="start-open">Quick guide</button>
    <details class="privacy" id="privacy">
      <summary><span data-icon="lock"></span>Private · runs on this Mac</summary>
      <div class="privacy-pop">
        <p><strong>This page stays on this Mac.</strong> It is served only at 127.0.0.1 and loads nothing from the internet.</p>
        <p>Your files, settings and reports are saved, readable only by you, in <code id="runs-root">…</code></p>
        <p>AI, if you choose a model, runs in Ollama on this Mac.</p>
      </div>
    </details>
  </div>
</header>
<dialog class="start" id="start-dialog" aria-labelledby="start-h">
  <h2 id="start-h">Quick guide</h2>
  <p class="lead">GenomeLens reads a raw DNA file on this Mac and writes reports about it. Nothing is uploaded, and there is no account.</p>
  <ol>
    <li><strong>Get the reference data, once.</strong> The analysis compares your DNA with public reference data (the human genome, ClinVar and a few more).
      The Reference data card at the top shows what is missing and how large it is, and downloads only after you say yes. If you already have the data on
      this Mac, tell the card where.</li>
    <li><strong>Add your file.</strong> Drop your raw DNA file (from 23andMe or AncestryDNA, for example) on Your files. No file yet? Use the synthetic test
      genome: it is made up, and it shows what a report looks like.</li>
    <li><strong>Check the details, if you like.</strong> Age, sex, height and weight make some results more specific. Leave a field empty to keep the default.</li>
    <li><strong>Run the analysis.</strong> The Run button is in the bar at the bottom. A run takes about a quarter of a minute for the test genome and much
      longer for a whole genome. The page shows the stage it has reached, so you can leave it open and use your Mac as usual.</li>
    <li><strong>Read the reports.</strong> When the run finishes, its reports are listed by group. Open the main report first. The reports say how sure they
      are and what they could not check.</li>
  </ol>
  <div class="good">
    <p><strong>This is not medical advice.</strong> GenomeLens is for education and research. Do not change a medicine or a health decision because of it;
      talk with a doctor or a genetic counselor about anything that matters to you.</p>
    <p><strong>Your results stay here.</strong> They are saved only on this Mac, in the folder named under Private at the top. To remove a run, delete its
      folder there.</p>
    <p><strong>To quit</strong> the desktop app, choose Quit from its icon in the Dock. (If you started GenomeLens from Terminal, press Control-C there.)</p>
  </div>
  <div class="data-actions"><button type="button" class="btn primary" id="start-close">Got it</button></div>
</dialog>
<dialog class="start" id="again-dialog" aria-labelledby="again-h">
  <h2 id="again-h">Run again</h2>
  <p class="lead">A new run with the same files and options. Nothing is copied. It opens as a draft, so you can change anything before it starts.</p>
  <label for="again-mode">Report</label>
  <select id="again-mode">
    <option value="">As before</option>
    <option value="summary">Summary: the findings, the coverage and what to do</option>
    <option value="professional">Professional: the clinical evidence and the economics</option>
    <option value="comprehensive">Comprehensive: every section</option>
  </select>
  <p class="hint">A run writes one main report, so a different length is a new run. No number, verdict or evidence grade depends on it.</p>
  <label class="again-compare" for="again-compare"><input type="checkbox" id="again-compare" checked>
    Compare the new run with this one when it finishes</label>
  <p id="again-msg" class="msg hidden" role="status"></p>
  <div class="data-actions"><button type="button" class="btn" id="again-cancel">Cancel</button>
    <button type="button" class="btn primary" id="again-go">Make the new run</button></div>
</dialog>
<p class="data-fresh hidden" id="data-fresh" role="status"><span id="data-fresh-text"></span>
  <button type="button" class="link" id="data-fresh-check">Check for a newer ClinVar…</button></p>
<section class="card data-card hidden" id="data-card" aria-labelledby="data-h">
  <div class="card-h"><h2 id="data-h">Reference data</h2><span class="card-note" id="data-note"></span></div>
  <p id="data-lead"></p>
  <ul class="data-list" id="data-list"></ul>
  <div class="data-ask hidden" id="data-ask" role="group" aria-labelledby="data-ask-h">
    <strong id="data-ask-h">This downloads, from their public sources:</strong>
    <ul id="data-ask-list"></ul>
    <p class="muted" id="data-ask-where"></p>
    <div class="data-actions">
      <button type="button" class="btn primary" id="data-yes">Yes, download</button>
      <button type="button" class="btn" id="data-no">Not now</button>
    </div>
  </div>
  <div class="data-actions">
    <button type="button" class="btn primary" id="data-download">Download what is missing…</button>
    <button type="button" class="btn hidden" id="data-cancel">Stop the download</button>
    <button type="button" class="btn hidden" id="data-unlink">Stop using this folder</button>
  </div>
  <details class="data-have hidden" id="data-have">
    <summary>I already have this data on this Mac</summary>
    <div class="inner">
      <p>Give GenomeLens the folder that holds it: the one named <code>reference</code>, or the one that contains it. GenomeLens only reads from
        that folder. Nothing is copied, moved or changed in it.</p>
      <div class="data-actions">
        <input type="text" id="data-folder" placeholder="/full/path/to/the/folder" aria-label="Full path of the folder that holds the reference data"
          autocomplete="off" spellcheck="false">
        <button type="button" class="btn" id="data-link">Use this folder…</button>
      </div>
      <div class="data-ask hidden" id="data-link-ask" role="group" aria-labelledby="data-link-ask-h">
        <strong id="data-link-ask-h">GenomeLens will read the reference data from:</strong>
        <p id="data-link-where"></p>
        <p class="muted">It makes one link, in the folder where GenomeLens keeps its own data, that points there. Your folder is not written to, and
          downloads stay off while it is used.</p>
        <div class="data-actions">
          <button type="button" class="btn primary" id="data-link-yes">Yes, use this folder</button>
          <button type="button" class="btn" id="data-link-no">Not now</button>
        </div>
      </div>
    </div>
  </details>
  <p id="data-msg" class="msg hidden" role="status"></p>
  <pre id="data-log" class="hidden" aria-label="Download progress"></pre>
</section>
<main class="layout">
  <div>
    <section class="card" aria-labelledby="files-h" id="files-card">
      <div class="card-h"><span class="step">1</span><h2 id="files-h">Your files</h2>
        <span class="card-note">A genome file is required; the rest is optional</span></div>
      <div id="drop" class="drop" tabindex="0" role="button" aria-describedby="drop-kinds">
        <span data-icon="upload"></span>
        <div class="drop-title">Drop files here</div>
        <div class="drop-sub">or <span class="like-link">choose files</span> from this Mac</div>
        <ul class="kinds" id="drop-kinds">
          <li><b>Genome</b>23andMe, AncestryDNA or similar (.txt, .csv, .zip) · VCF / gVCF · FASTQ, or a BAM / CRAM alone</li>
          <li><b>Bloodwork</b>JSON · lab PDF · health-record XML</li>
          <li><b>Sequencing</b>BAM / CRAM with its index · the provider's CNV, SV and SMN files</li>
        </ul>
        <input type="file" id="file-input" multiple class="hidden">
      </div>
      <details class="path-box" id="path-box">
        <summary>Use a large file where it is, without copying it</summary>
        <div class="row">
          <input type="text" id="path-input" placeholder="Full path, e.g. ~/genomes/sample.bam" aria-label="Full path of a file on this Mac"
            spellcheck="false" autocomplete="off">
          <button id="path-add" type="button" class="btn">Add</button>
        </div>
        <p class="hint">A dropped file is copied into this run's private folder. A path is read where it is and never copied,
          which suits a large BAM or FASTQ.</p>
      </details>
      <p id="files-msg" class="msg hidden" role="status"></p>
      <ul id="file-list" class="file-list"></ul>
      <p id="files-empty" class="empty">No files yet. <button type="button" class="link" id="use-test">Try it with the synthetic
        test genome</button></p>
      <div id="compare-row" class="compare-row hidden">
        <label for="compare-run">Compare with an earlier run</label>
        <select id="compare-run"><option value="">None</option></select>
        <p class="hint">What changed since that run, and which changes are ClinVar's own reclassifications. Its results
          are read where they are, never copied.</p>
        <p id="compare-note" class="note hidden" role="status"></p>
      </div>
    </section>
    <section class="card" aria-labelledby="run-h" id="run-card">
      <div class="card-h"><span class="step">3</span><h2 id="run-h">Run</h2></div>
      <div id="status" role="status" aria-live="polite"></div>
      <ul id="summary" class="chips" aria-label="What this run will use"></ul>
      <div id="reports" class="hidden">
        <a id="open-main" class="btn primary big" target="_blank" rel="noopener"><span data-icon="external"></span>Open the main
          report</a>
        <button type="button" class="btn hidden" id="cmp-since">What changed since the earlier run</button>
        <div id="report-groups"></div>
      </div>
      <details class="box hidden" id="cmd-box"><summary>Command</summary>
        <div class="cmd-wrap"><pre id="command"></pre>
          <button type="button" class="btn small" id="copy-cmd"><span data-icon="copy"></span><span>Copy</span></button></div>
      </details>
      <details class="box hidden" id="log-box"><summary>Run log</summary><pre id="log"></pre></details>
    </section>
  </div>
  <section class="card" aria-labelledby="opts-h" id="opts-card">
    <div class="card-h"><span class="step">2</span><h2 id="opts-h">Details and options</h2><span class="card-note">All optional</span></div>
    <p class="hint lead">Each field sets one option of the analysis, shown on its right. Leave anything blank to keep the default.</p>
    <form id="options" autocomplete="off"></form>
  </section>
</main>
<section class="card runs" aria-labelledby="runs-h">
  <div class="card-h"><h2 id="runs-h">Earlier runs</h2></div>
  <table><thead><tr><th class="sel"><span class="muted small">Compare</span></th><th>When</th><th>Genome</th><th>Status</th><th class="right">Open</th></tr></thead><tbody id="runs"></tbody></table>
  <div class="compare-bar">
    <p class="hint" id="cmp-hint">Pick two finished runs to see what changed between them.</p>
    <button type="button" class="btn" id="cmp-go" disabled>Compare the two selected runs</button>
  </div>
</section>
<section class="card runs cmp hidden" id="cmp-card" aria-labelledby="cmp-h">
  <div class="card-h"><h2 id="cmp-h">What changed between two runs</h2><button type="button" class="btn small ghost" id="cmp-close">Close</button></div>
  <div id="cmp-body" aria-live="polite"></div>
</section>
</div>
<div class="actionbar">
  <div class="ab-inner">
    <div class="ab-status" id="ab-status" aria-hidden="true"></div>
    <div class="ab-actions">
      <button type="button" class="btn hidden" id="cancel">Cancel run</button>
      <button type="button" class="btn hidden" id="new-run">Start a new run</button>
      <a class="btn primary hidden" id="ab-open" target="_blank" rel="noopener">Open the main report</a>
      <button type="button" class="btn primary" id="run" disabled>Run analysis</button>
    </div>
  </div>
</div>
<script nonce="__NONCE__">
"use strict";
const KEY = document.querySelector('meta[name="genomelens-key"]').content;
const S = { opts: null, runId: null, run: null, inputs: {}, errors: [], command: "", poll: null, timer: null, tick: null,
  busy: 0, logOpened: false, earlier: [], compareRun: "", warnings: [], picked: [], againOf: "" };
const $ = (id) => document.getElementById(id);
const DONE = ["succeeded", "failed", "canceled", "interrupted"];
const SVG = "http://www.w3.org/2000/svg";
const CIRCLE = "M12 3a9 9 0 1 0 0 18 9 9 0 0 0 0-18z";
const ICONS = {
  upload: ["M12 16V4", "M7 9l5-5 5 5", "M4 16v2a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2v-2"],
  lock: ["M6 11h12a1 1 0 0 1 1 1v8a1 1 0 0 1-1 1H6a1 1 0 0 1-1-1v-8a1 1 0 0 1 1-1z", "M8 11V8a4 4 0 0 1 8 0v3"],
  ok: [CIRCLE, "M8.5 12.5l2.5 2.5 4.5-5"],
  warn: ["M12 4L2.8 20h18.4L12 4z", "M12 10v4", "M12 17.2v.1"],
  bad: [CIRCLE, "M9 9l6 6", "M15 9l-6 6"],
  info: [CIRCLE, "M12 11v5", "M12 7.8v.1"],
  external: ["M14 4h6v6", "M20 4l-8.5 8.5", "M18 14v4a2 2 0 0 1-2 2H6a2 2 0 0 1-2-2V8a2 2 0 0 1 2-2h4"],
  copy: ["M9 9h10a1 1 0 0 1 1 1v10a1 1 0 0 1-1 1H9a1 1 0 0 1-1-1V10a1 1 0 0 1 1-1z",
         "M16 9V5a1 1 0 0 0-1-1H5a1 1 0 0 0-1 1v10a1 1 0 0 0 1 1h3"],
  x: ["M6 6l12 12", "M18 6L6 18"],
};
const UNITS = { age: "years", weight_kg: "kg", height_cm: "cm", latitude: "°" };
const WIDE = ["ancestry", "medications", "current_drugs", "planned_drugs", "already_known", "model", "work_dir", "age_source", "sex_source"];
// A short line per field; the pipeline's own help text is one click away ("Details").
const HINTS = {
  age: "Used for the life-stage playbook, biological age from labs, and the economics.",
  sex: "Only used if your file has no X or Y data; a sex read from the DNA always wins.",
  weight_kg: "With height, gives your BMI, which sets the vitamin D dose when your measured 25(OH)D is low.",
  height_cm: "With weight, gives your BMI.",
  latitude: "Tunes vitamin D seasonality, e.g. 43 for Michigan, 51 for London.",
  ancestry: "Only says whether each allergy finding was studied in your group; it changes no result.",
  medications: "Adds a Medication Review for these drugs. Separate names with commas.",
  current_drugs: "Drugs you already take, separated by commas.",
  planned_drugs: "Drugs you are about to start, or “general anesthesia”, separated by commas.",
  already_known: "Genes, or a name like Lynch, HBOC, FH or hemochromatosis, for findings you already know about, separated by commas. The genome's share of those findings' value is then zero; the value of acting on them is unchanged.",
  model: "Writes the plain-language interpretation with a model in Ollama on this Mac. No AI is fastest.",
  no_module_ai: "Faster: skips the AI note for each module; the summary still runs.",
  narrative: "Adds a plain-language narrative report written by the local model.",
  pdf: "Also saves PDFs of the main report, the emergency card and, when made, the carrier and narrative reports.",
  carrier_report: "Adds a standalone carrier status and family planning report.",
  emergency_card: "A one-page card of clinically actionable findings for emergency clinicians.",
  fhir: "Exports clinically validated findings as an HL7 FHIR file for health records.",
  assay_scope: "What your VCF covers, as stated by whoever made it. Unknown means a missing variant is not read as absent.",
  assume_build: "Only needed if detection fails, for example a VCF without rsIDs.",
  sample: "Only for a VCF that holds several people: the one to analyze.",
  callable_regions_assembly: "The genome build the BED file is on.",
  callable_regions_source: "Where the BED file came from, recorded in the report.",
  callable_regions_vouch_indels: "Only if the BED's publisher says it covers indels too.",
  genes_only: "Minutes instead of hours: calls only the screened genes.",
  threads: "Default: all cores but one.",
  sample_name: "Default: taken from the file name.",
  work_dir: "Where alignment files go. Default: ~/fastq-work.nosync/<sample>.",
  licensed_sources: "On adds data licensed only for personal, non-commercial use (such as the Top Drugs screen).",
  commercial_safe: "Uses only commercially licensed predictors (AlphaMissense, gnomAD).",
  seed: "Fixes which random draws the uncertainty analysis takes. Blank keeps the default.",
  impute: "Fills in untyped variants with Beagle. Needs one-time setup; the first run adds 30 to 90 minutes.",
  impute_min_r2: "Quality cutoff for imputed variants.",
  age_source: "For public samples: marks the age as an assumption and says why.",
  sex_source: "For public samples: a link to the published sex, such as a PGP profile.",
};
// Display names for choice values; the values sent are the parser's.
const CHOICES = {
  sex: { "": "Not set", male: "Male", female: "Female" },
  assay_scope: { "": "Not stated (UNKNOWN)", WGS: "Whole genome (WGS)", WES: "Exome (WES)", PANEL: "Gene panel",
    VCF_EXCERPT: "Part of a VCF", ARRAY: "A genotyping array exported as VCF" },
  assume_build: { "": "Detect automatically", grch37: "GRCh37 (hg19)", grch38: "GRCh38 (hg38)" },
  licensed_sources: { "": "Not set (off)", on: "On: personal, non-commercial use", off: "Off" },
};
const SECTION_NOTES = {
  "About you": ["Leave anything blank", true], "Medicines": ["Names, separated by commas", true],
  "AI interpretation": ["Runs in Ollama on this Mac", true], "Reports": ["The main report is always written", true],
  "About your files": ["For some VCF and BED files", false], "Sequencing reads (FASTQ, or a BAM alone)": ["Only for a run from reads", false],
  "Advanced": ["Rarely needed", false],
};
const ROLE_TAGS = { dna_file: ["DNA", "t-blue"], compare_genome: ["DNA", "t-blue"], bloodwork: ["LAB", "t-red"],
  bam: ["BAM", "t-violet"], reference: ["REF", "t-violet"], fastq_r2: ["FQ", "t-violet"], cnv_vcf: ["CNV", "t-teal"],
  sv_vcf: ["SV", "t-teal"], smn_calls: ["SMN", "t-teal"], hla_typing: ["HLA", "t-amber"], copy_number: ["CN", "t-amber"],
  callable_regions: ["BED", "t-amber"], compare: ["OLD", "t-gray"], companion: ["IDX", "t-gray"] };
const REPORT_GROUPS = [
  ["Your health", [["start_here.html", "Start here"], ["personalized_plan.html", "Personalized plan"], ["bloodwork.html", "Bloodwork"],
    ["supplements.html", "Supplements"], ["nutrition.html", "Nutrition"], ["exercise.html", "Exercise"],
    ["longevity.html", "Longevity"], ["emergency_card.html", "Emergency card"], ["carrier_report.html", "Carrier report"],
    ["narrative_report.html", "Narrative report"]]],
  ["Ancestry and family", [["ancient_dna.html", "Ancient DNA"], ["genome_comparison.html", "Genome comparison"]]],
  ["Economics", [["economics.html", "Health economics"], ["economic_analysis.html", "Economic-impact analysis"],
    ["economics-findings-first.html", "Findings first"], ["economic_report.html", "Economic report"],
    ["economic_payer_brief.html", "Payer brief"], ["economic_heor_dossier.html", "HEOR dossier"],
    ["economic_genomics_summary.html", "Genomics partner summary"], ["economics-public.html", "Public summary"],
    ["uncertainty.html", "Uncertainty"]]],
];
const STATE_NAMES = { succeeded: "Done", failed: "Failed", canceled: "Canceled", interrupted: "Interrupted",
  running: "Running", queued: "Waiting", draft: "Not started" };

function el(tag, props, ...kids) {
  const n = document.createElement(tag);
  for (const [k, v] of Object.entries(props || {})) {
    if (v === false || v == null) continue;
    if (k === "class") n.className = v;
    else if (k === "text") n.textContent = v;
    else if (k.startsWith("on")) n.addEventListener(k.slice(2), v);
    else n.setAttribute(k, v === true ? "" : v);
  }
  for (const kid of kids) if (kid != null && kid !== false) n.append(kid);
  return n;
}
function icon(name) {
  const s = document.createElementNS(SVG, "svg");
  s.setAttribute("viewBox", "0 0 24 24"); s.setAttribute("class", "ic"); s.setAttribute("aria-hidden", "true");
  for (const d of ICONS[name] || []) { const p = document.createElementNS(SVG, "path"); p.setAttribute("d", d); s.append(p); }
  return s;
}
function hydrateIcons() { for (const n of document.querySelectorAll("[data-icon]")) n.replaceWith(icon(n.dataset.icon)); }
function size(n) {
  const u = ["B", "KB", "MB", "GB", "TB"]; let i = 0;
  while (n >= 1000 && i < u.length - 1) { n /= 1000; i++; }
  return (i ? n.toFixed(n < 10 ? 1 : 0) : n) + " " + u[i];
}
function homeShort(text) {
  const h = S.opts && S.opts.home;
  return h ? String(text).split(h + "/").join("~/") : String(text);
}
function clock(ms) {
  const s = Math.max(0, Math.floor(ms / 1000)), h = Math.floor(s / 3600), m = Math.floor((s % 3600) / 60);
  return (h ? h + ":" + String(m).padStart(2, "0") : m) + ":" + String(s % 60).padStart(2, "0");
}
function spoken(ms) {
  const s = Math.max(0, Math.round(ms / 1000));
  if (s < 60) return s + " s";
  const m = Math.floor(s / 60);
  return m < 60 ? m + " min " + (s % 60) + " s" : Math.floor(m / 60) + " h " + (m % 60) + " min";
}
function when(iso) {
  const d = new Date(iso);
  if (isNaN(d)) return iso || "";
  const t = d.toLocaleTimeString([], { hour: "numeric", minute: "2-digit" }), now = new Date(), y = new Date();
  y.setDate(now.getDate() - 1);
  if (d.toDateString() === now.toDateString()) return "Today, " + t;
  if (d.toDateString() === y.toDateString()) return "Yesterday, " + t;
  return d.toLocaleDateString([], { month: "short", day: "numeric",
    year: d.getFullYear() === now.getFullYear() ? undefined : "numeric" }) + ", " + t;
}
async function api(method, url, body) {
  const r = await fetch(url, { method, cache: "no-store", credentials: "same-origin",
    headers: { "X-GenomeLens-Token": KEY, "Content-Type": "application/json" },
    body: body === undefined ? undefined : JSON.stringify(body) });
  const data = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(data.error || (r.status === 401 ? "This page lost its key: reload it from the address in the terminal."
    : r.status + " " + r.statusText));
  return data;
}
function say(text, kind) {
  const m = $("files-msg");
  m.textContent = text || ""; m.className = "msg " + (kind || "warn"); m.classList.toggle("hidden", !text);
}

/* ── the form, built from the pipeline's parser ── */
function fieldBox(f) {
  const id = "f-" + f.dest;
  const flagText = f.kind === "toggle" ? "off: " + f.flag : f.kind === "model" ? "--model / --no-ai" : f.flag;
  const flag = el("code", { class: "flag", text: flagText, title: "The analysis option this field sets" });
  const full = el("p", { class: "fullhelp hidden", id: id + "-help", text: f.help });
  const more = f.help ? el("button", { type: "button", class: "more", text: "Details", "aria-expanded": "false",
    "aria-controls": id + "-help" }) : null;
  if (more) more.addEventListener("click", () => {
    const shown = !full.classList.toggle("hidden");
    more.textContent = shown ? "Hide" : "Details"; more.setAttribute("aria-expanded", String(shown));
  });
  const hint = el("p", { class: "hint" }, (HINTS[f.dest] || "") + " ", more);
  const err = el("p", { class: "field-err hidden", id: id + "-err" });
  let extra = null;
  if (f.dest === "model" && S.opts.models_note) extra = el("p", { class: "note", text: S.opts.models_note });
  if (f.dest === "impute" && !S.opts.imputation.available)
    extra = el("p", { class: "note", text: "Not available here: " + S.opts.imputation.reason });
  if (f.kind === "flag" || f.kind === "toggle") {
    const sw = el("input", { type: "checkbox", class: "switch", id, name: f.dest, role: "switch", "aria-describedby": id + "-err" });
    if (f.kind === "toggle") sw.checked = f.default !== false;
    return el("div", { class: "field", "data-dest": f.dest, "data-flag": f.flag },
      el("div", { class: "check-row" }, sw, el("label", { for: id, text: f.label }), flag), hint, full, extra, err);
  }
  let control;
  if (f.kind === "model" || f.kind === "choice") control = selectFor(f, id);
  else control = el("input", { type: "text", id, name: f.dest, inputmode: f.kind === "number" ? "decimal" : false,
    placeholder: f.default == null || f.default === "" ? "" : f.default + " (default)", spellcheck: "false",
    autocomplete: "off", "aria-describedby": id + "-err" });
  const unit = UNITS[f.dest];
  return el("div", { class: "field" + (WIDE.includes(f.dest) ? " wide" : ""), "data-dest": f.dest, "data-flag": f.flag },
    el("div", { class: "label-row" }, el("label", { for: id, text: f.label }), flag),
    unit ? el("div", { class: "unit-wrap" }, control, el("span", { class: "unit", text: unit })) : control,
    hint, full, extra, err);
}
function selectFor(f, id) {
  const sel = el("select", { id, name: f.dest, "aria-describedby": id + "-err" });
  if (f.kind === "model") {
    sel.append(el("option", { value: "", text: "No AI (fastest)" }));
    for (const m of S.opts.models) {
      sel.append(el("option", { value: m.model, text: m.model + (m.size ? "  ·  " + (m.size / 1e9).toFixed(1) + " GB" : "") }));
    }
    return sel;
  }
  const names = CHOICES[f.dest] || {};
  sel.append(el("option", { value: "", text: names[""] || (f.default == null ? "Not set" : "Default (" + f.default + ")") }));
  for (const c of f.choices) if (c !== f.default) sel.append(el("option", { value: c, text: names[c] || c }));
  return sel;
}
function renderForm() {
  const form = $("options");
  for (const sec of S.opts.sections) {
    const [note, open] = SECTION_NOTES[sec.title] || ["", true];
    form.append(el("details", { class: "section", open },
      el("summary", {}, el("span", { class: "sec-title", text: sec.title }), el("span", { class: "sec-note", text: note }),
        el("span", { class: "sec-count hidden" })),
      el("div", { class: "fields" }, ...sec.fields.map(fieldBox))));
  }
  if (!S.opts.imputation.available) for (const d of ["impute", "impute_min_r2"]) form.elements[d].disabled = true;
  form.addEventListener("input", onFormChange);
  form.addEventListener("change", onFormChange);
  onFormChange();
}
function onFormChange() {
  const form = $("options"), noAi = !form.elements.model.value;
  for (const d of ["no_module_ai", "narrative"]) {
    form.elements[d].disabled = noAi;
    form.elements[d].closest(".field").classList.toggle("dim", noAi);
  }
  const set = readOptions();
  for (const det of form.querySelectorAll("details.section")) {
    const n = [...det.querySelectorAll(".field")].filter((f) => f.dataset.dest in set).length;
    const c = det.querySelector(".sec-count");
    c.textContent = n + " set"; c.classList.toggle("hidden", !n);
  }
  renderSummary();
  schedulePreview();
}
function readOptions() {
  const out = {};
  for (const sec of S.opts.sections) for (const f of sec.fields) {
    const c = $("options").elements[f.dest];
    if (f.kind === "flag") { if (c.checked && !c.disabled) out[f.dest] = true; }
    else if (f.kind === "toggle") { if (!c.checked) out[f.dest] = false; }
    else if (c.value.trim() !== "" && !c.disabled) out[f.dest] = c.value.trim();
  }
  return out;
}
function parserError(msg) {
  const m = String(msg).match(/^argument (--[a-z0-9-]+)[^:]*:\s*(.*)$/i);
  if (!m) return null;
  const field = document.querySelector('.field[data-flag="' + m[1] + '"]');
  const rest = m[2].replace(new RegExp("^" + m[1] + "\\s+"), "");
  return { field, text: rest.charAt(0).toUpperCase() + rest.slice(1) };
}
function markErrors(errors) {
  for (const n of document.querySelectorAll(".field.invalid")) {
    n.classList.remove("invalid");
    const e = n.querySelector(".field-err"); e.textContent = ""; e.classList.add("hidden");
  }
  for (const n of document.querySelectorAll(".file.invalid")) n.classList.remove("invalid");
  for (const msg of errors) {
    const p = parserError(msg);
    if (p && p.field) {
      const e = p.field.querySelector(".field-err");
      e.textContent = p.text; e.classList.remove("hidden"); p.field.classList.add("invalid");
      const det = p.field.closest("details"); if (det) det.open = true;
      continue;
    }
    const name = Object.keys(S.inputs).find((n) => String(msg).startsWith(n + ":"));
    const row = name && document.querySelector('.file[data-name="' + CSS.escape(name) + '"]');
    if (row) row.classList.add("invalid");
  }
}
function friendly(msg) {
  const p = parserError(msg);
  if (!p) return msg;
  const label = p.field && p.field.querySelector("label");
  return (label ? label.textContent + ": " : "") + p.text;
}

/* ── files ── */
function roleOf(role) { return S.opts.roles.find((r) => r.role === role) || { role, label: role, flag: "" }; }
function flagOf(name, it) {       // an alignment alone is the main input, not --bam
  return !it.role ? "" : it.role === "bam" && genomeName() === name ? "(the main input)" : roleOf(it.role).flag;
}
function refreshFlags() {
  for (const li of $("file-list").querySelectorAll("li.file[data-name]")) {
    const it = S.inputs[li.dataset.name], flag = li.querySelector("code.flag");
    if (it && flag) { flag.textContent = flagOf(li.dataset.name, it); flag.classList.toggle("hidden", !it.role); }
  }
}
function fileRow(name, it) {
  const locked = !!S.run && S.run.state !== "draft";
  const [tagText, tint] = ROLE_TAGS[it.role] || ["?", "t-gray"];
  const tag = el("span", { class: "ftag " + tint, text: tagText });
  const flag = el("code", { class: "flag" + (it.role ? "" : " hidden"), text: flagOf(name, it) });
  const sel = el("select", { "aria-label": "What " + name + " is" }, el("option", { value: "", text: "Choose what this is…" }),
    ...S.opts.roles.map((r) => el("option", { value: r.role, text: r.label })));
  sel.value = it.role || ""; sel.disabled = locked;
  const meta = it.source === "earlier run" ? "an earlier run's results, used where they are"
    : size(it.size) + " · " + (it.source === "path" ? "used where it is" : "copied into this run");
  const rm = el("button", { type: "button", class: "icon-btn", title: "Remove " + name, "aria-label": "Remove " + name,
    onclick: () => removeInput(name) }, icon("x"));
  rm.disabled = locked;
  const li = el("li", { class: "file" + (it.role ? "" : " needs-role"), "data-name": name }, tag,
    el("div", { class: "fmain" }, el("div", { class: "fname", text: name, title: homeShort(it.path || name) }),
      el("div", { class: "fmeta", text: meta }), ...(it.notes || []).map((t) => el("div", { class: "note", text: t }))),
    el("div", { class: "frole" }, sel, flag), rm);
  sel.addEventListener("change", () => {
    it.role = sel.value;
    const [t, c] = ROLE_TAGS[it.role] || ["?", "t-gray"];
    tag.textContent = t; tag.className = "ftag " + c;
    refreshFlags();
    li.classList.toggle("needs-role", !it.role);
    renderSummary(); schedulePreview();
  });
  return li;
}
function renderFiles(pending) {
  const list = $("file-list");
  list.replaceChildren(...Object.entries(S.inputs).map(([n, it]) => fileRow(n, it)), ...(pending || []));
  $("files-empty").classList.toggle("hidden", list.children.length > 0);
}
function pendingRow(f) {
  const bar = el("progress", { max: "1", value: "0" }), pct = el("span", { class: "fmeta", text: "Copying… 0%" });
  const li = el("li", { class: "file" }, el("span", { class: "ftag t-gray", text: "…" }),
    el("div", { class: "fmain" }, el("div", { class: "fname", text: f.name }), el("div", { class: "upl" }, bar, pct)),
    el("div"), el("div"));
  return { f, bar, pct, li, done: false };
}
function upload(row) {
  return new Promise((resolve, reject) => {
    const x = new XMLHttpRequest();
    x.open("PUT", "/api/runs/" + S.runId + "/inputs?name=" + encodeURIComponent(row.f.name));
    x.setRequestHeader("X-GenomeLens-Token", KEY);
    x.upload.addEventListener("progress", (e) => {
      if (!e.lengthComputable) return;
      row.bar.value = e.loaded / e.total;
      row.pct.textContent = "Copying… " + Math.round(100 * e.loaded / e.total) + "% of " + size(e.total);
    });
    x.addEventListener("load", () => {
      let data = {}; try { data = JSON.parse(x.responseText); } catch (e) { /* a plain-text refusal */ }
      if (x.status === 200) resolve(data); else reject(new Error(data.error || x.responseText || "The copy failed (" + x.status + ")."));
    });
    x.addEventListener("error", () => reject(new Error("The copy of " + row.f.name + " was interrupted.")));
    x.send(row.f);
  });
}
async function ensureRun() {
  if (S.runId && S.run && S.run.state === "draft") return;
  newRun();
  const run = await api("POST", "/api/runs", {});
  S.runId = run.id; S.run = run; S.inputs = {};
}
async function addFiles(files) {
  say("");
  if (!files || !files.length) return;
  try { await ensureRun(); } catch (e) { return say(e.message, "bad"); }
  const rows = [...files].map(pendingRow);
  S.busy++; render();
  for (const r of rows) {
    renderFiles(rows.filter((x) => !x.done).map((x) => x.li));
    try { const item = await upload(r); S.inputs[item.name] = item; } catch (e) { say(e.message, "bad"); }
    r.done = true;
  }
  S.busy--; renderFiles(); renderSummary(); render(); schedulePreview();
}
async function addPath(path) {
  say("");
  if (!String(path || "").trim()) return say("Type the file's full path first.", "warn");
  try {
    await ensureRun();
    const item = await api("POST", "/api/runs/" + S.runId + "/paths", { path });
    S.inputs[item.name] = item; $("path-input").value = "";
  } catch (e) { say(e.message, "bad"); }
  renderFiles(); renderSummary(); render(); schedulePreview();
}
async function removeInput(name) {
  try { await api("DELETE", "/api/runs/" + S.runId + "/inputs?name=" + encodeURIComponent(name)); delete S.inputs[name]; }
  catch (e) { say(e.message, "bad"); }
  renderFiles(); renderSummary(); render(); schedulePreview();
}

/* ── preview, start, follow ── */
function payload() {
  const roles = {};
  for (const [n, it] of Object.entries(S.inputs)) if (it.source !== "earlier run") roles[n] = it.role || "";
  return { roles, options: readOptions(), compare_run: S.compareRun || null };
}
function schedulePreview() { clearTimeout(S.timer); S.timer = setTimeout(preview, 250); }
async function preview() {
  if (!S.runId || !S.run || S.run.state !== "draft") { markErrors([]); render(); return; }
  try {
    const p = await api("POST", "/api/runs/" + S.runId + "/preview", payload());
    S.command = p.command; S.errors = p.errors; S.warnings = p.warnings || [];
  } catch (e) { S.errors = [e.message]; }
  markErrors(S.errors); render();
}
async function start() {
  $("run").disabled = true;
  try {
    const p = await api("POST", "/api/runs/" + S.runId + "/start", payload());
    S.errors = p.errors; markErrors(p.errors);
    if (p.started) { S.logOpened = false; await follow(); loadRuns(); } else render();
  } catch (e) { S.errors = [e.message]; render(); }
}
async function follow() {
  clearTimeout(S.poll); clearInterval(S.tick);
  try { S.run = await api("GET", "/api/runs/" + S.runId); } catch (e) { say(e.message, "bad"); return; }
  if (S.run.state !== "draft") S.inputs = S.run.inputs || {};
  renderFiles(); render();
  if (["queued", "running"].includes(S.run.state)) { S.poll = setTimeout(follow, 1500); S.tick = setInterval(render, 1000); }
  else loadRuns();
}
async function cancelRun() {
  try { S.run = await api("POST", "/api/runs/" + S.runId + "/cancel", {}); } catch (e) { say(e.message, "bad"); }
  follow();
}
function newRun() {
  clearTimeout(S.poll); clearInterval(S.tick);
  Object.assign(S, { runId: null, run: null, inputs: {}, errors: [], command: "", logOpened: false, compareRun: "", warnings: [] });
  $("log").textContent = ""; $("log-box").open = false; say("");
  markErrors([]); renderFiles(); render(); loadRuns();
}
async function openRun(id) {
  clearTimeout(S.poll); clearInterval(S.tick);
  let run;
  try { run = await api("GET", "/api/runs/" + id); } catch (e) { return say(e.message, "bad"); }
  Object.assign(S, { runId: id, run, inputs: run.inputs || {}, errors: [], command: run.command || "", logOpened: false,
    compareRun: run.compare_run || "", warnings: [] });
  if (run.state === "draft" && run.again_of) {                       // the options of a run again are the earlier run's: put them in the form
    applyOptions(run.options || {});
    say("This is a new run with the files and options of an earlier one. Change anything you like, then run it.", "ok");
  }
  renderFiles(); render(); loadRuns();
  if (run.state === "draft") schedulePreview(); else follow();
  $("run-card").scrollIntoView({ behavior: "smooth", block: "start" });
}
function applyOptions(options) {                                      // the form's fields from a run's saved options (the reverse of readOptions)
  const form = $("options");
  for (const sec of S.opts.sections) for (const f of sec.fields) {
    const c = form.elements[f.dest], v = options[f.dest];
    if (!c || c.disabled && f.dest !== "no_module_ai" && f.dest !== "narrative") continue;
    if (f.kind === "flag") c.checked = v === true || v === "true";
    else if (f.kind === "toggle") c.checked = v !== false;
    else c.value = v == null ? "" : String(v);
  }
  onFormChange();
}

/* ── what the run card and the bottom bar say ── */
function genomeName() {      // the main input; an alignment alone is one (the server calls variants from it first)
  const of = (role) => Object.entries(S.inputs).find(([, it]) => it.role === role);
  const e = of("dna_file") || of("bam");
  return e ? e[0] : "";
}
function logLines(log) {
  return String(log || "").split("\n").map((l) => l.replace(/^\[\d\d:\d\d:\d\d\]\s*/, "").trim())
    .filter((l) => l && !l.startsWith("$ ") && !/^=+$/.test(l));
}
function currentStep(log) {
  const lines = logLines(log), last = lines[lines.length - 1] || "Starting…";
  return last.length > 140 ? last.slice(0, 137) + "…" : last;
}
function lastError(log) {
  const hit = logLines(log).reverse().find((l) => /\bERROR\b|Error:|Traceback|MISMATCH/.test(l));
  return hit ? (hit.length > 200 ? hit.slice(0, 197) + "…" : hit) : "";
}
function statusModel() {
  const r = S.run;
  if (!r || r.state === "draft") {
    if (S.busy) return { kind: "busy", title: "Copying your files", sub: "Large files take a moment." };
    if (!genomeName()) return { kind: "idle", title: "Add your genome file", sub: "Drop it on the left, or try the synthetic test genome." };
    const errs = S.errors.filter((m) => !String(m).startsWith("Add a genome file"));
    if (errs.length) return { kind: "warn", title: errs.length === 1 ? "One thing to fix" : errs.length + " things to fix", sub: friendly(errs[0]) };
    const n = Object.values(S.inputs).filter((i) => i.role && i.role !== "companion").length;
    const model = $("options").elements.model.value;
    return { kind: "ok", ready: true, title: "Ready to run",
      sub: [genomeName(), n > 1 ? "+" + (n - 1) + " more file" + (n > 2 ? "s" : "") : "", model ? "AI: " + model : "No AI"].filter(Boolean).join(" · ") };
  }
  if (r.state === "queued") return { kind: "busy", title: "Waiting to start", sub: "Another run is finishing first." };
  if (r.state === "running") return { kind: "busy", title: "Running · " + clock(Date.now() - Date.parse(r.started)),
    sub: r.progress ? "Stage " + r.progress.stage + " of " + r.progress.of + ": " + r.progress.title : currentStep(r.log) };
  if (r.state === "succeeded") {
    const pages = (r.outputs || []).filter((o) => /\.(html|pdf)$/.test(o.name)).length;
    return { kind: "ok", title: "Finished in " + spoken(Date.parse(r.finished) - Date.parse(r.started)), sub: pages + " reports are ready." };
  }
  if (r.state === "failed") return { kind: "bad", title: "The run stopped"
    + (r.progress ? " at stage " + r.progress.stage + " of " + r.progress.of : "")
    + (r.exit_code != null ? " (exit code " + r.exit_code + ")" : ""),
    sub: lastError(r.log) || "The run log below says why." };
  if (r.state === "canceled") return { kind: "muted", title: "Canceled", sub: "Start a new run when you are ready." };
  return { kind: "bad", title: "Interrupted", sub: "The server stopped while this run was going." };
}
function statusNode(m, big) {
  const mark = m.kind === "busy" ? el("span", { class: "spinner" })
    : icon(m.kind === "ok" ? "ok" : m.kind === "warn" ? "warn" : m.kind === "bad" ? "bad" : "info");
  return el("div", { class: "st st-" + m.kind + (big ? " big" : "") }, el("span", { class: "st-ic" }, mark),
    el("div", { class: "st-text" }, el("div", { class: "st-title", text: m.title }), m.sub ? el("div", { class: "st-sub", text: m.sub }) : null));
}
function render() {
  if (!S.opts) return;
  const m = statusModel(), r = S.run || {}, draft = !S.run || r.state === "draft";
  $("status").replaceChildren(statusNode(m, true));
  $("ab-status").replaceChildren(statusNode(m, false));
  $("run").classList.toggle("hidden", !draft);
  $("run").disabled = !(draft && m.ready);
  $("cancel").classList.toggle("hidden", !["queued", "running"].includes(r.state));
  $("new-run").classList.toggle("hidden", !DONE.includes(r.state));
  const main = (r.outputs || []).find((o) => o.name === "report.html");
  for (const id of ["ab-open", "open-main"]) {
    $(id).classList.toggle("hidden", !main);
    if (main) $(id).setAttribute("href", main.url);
  }
  const cmd = draft ? S.command : r.command;
  $("cmd-box").classList.toggle("hidden", !cmd || (draft && !genomeName()));
  $("command").textContent = homeShort(cmd || "");
  $("log-box").classList.toggle("hidden", draft);
  if (!draft) {
    const log = $("log"), atEnd = log.scrollTop + log.clientHeight >= log.scrollHeight - 4;
    log.textContent = r.log || "(nothing yet)";
    if (atEnd) log.scrollTop = log.scrollHeight;
    if (r.state === "failed" && !S.logOpened) { $("log-box").open = true; S.logOpened = true; }
  }
  renderSummary();
  renderReports();
  renderCompare();
  renderSince();
}
function renderSince() {                                                // a finished run that was compared with an earlier one offers the comparison in one click
  const r = S.run || {};
  $("cmp-since").classList.toggle("hidden", !(r.state === "succeeded" && r.compare_run && S.earlier.some((x) => x.id === r.compare_run) && S.earlier.some((x) => x.id === r.id)));
}
function renderCompare() {
  const sel = $("compare-run"), draft = !S.run || S.run.state === "draft";
  const pick = S.earlier.filter((r) => r.id !== S.runId);
  const keep = S.compareRun && !pick.some((r) => r.id === S.compareRun) ? [{ id: S.compareRun, created: "", genome: "" }] : [];
  sel.replaceChildren(el("option", { value: "", text: "None" }),
    ...pick.concat(keep).map((r) => el("option", { value: r.id, text: [when(r.created), r.genome].filter(Boolean).join(" · ") || r.id })));
  sel.value = S.compareRun || "";
  sel.disabled = !draft;
  $("compare-row").classList.toggle("hidden", !pick.length && !S.compareRun);
  const note = draft ? S.warnings.join(" ") : "";
  $("compare-note").textContent = note;
  $("compare-note").classList.toggle("hidden", !note);
}
function summaryChips(inputs, options) {
  const chips = [], fields = {};
  for (const sec of S.opts.sections) for (const f of sec.fields) fields[f.dest] = f;
  for (const [n, it] of Object.entries(inputs || {})) if (it.role && it.role !== "companion") chips.push([roleOf(it.role).label, n]);
  for (const [d, v] of Object.entries(options || {})) {
    const f = fields[d], unit = UNITS[d];
    if (!f) continue;
    if (f.kind === "flag") chips.push([f.label, ""]);
    else if (f.kind === "toggle") chips.push(["No " + f.label.toLowerCase(), ""]);
    else if (f.kind === "model") chips.push(["AI", v]);
    else if (f.kind === "choice") chips.push([f.label, (CHOICES[d] || {})[v] || v]);
    else chips.push([f.label, unit === "°" ? v + "°" : unit ? v + " " + unit : v]);
  }
  if (!("model" in (options || {}))) chips.push(["AI", "off"]);
  return chips;
}
function renderSummary() {
  const r = S.run || {}, draft = !S.run || r.state === "draft";
  const show = draft ? !!genomeName() : true;
  const chips = !show ? [] : draft ? summaryChips(S.inputs, readOptions()) : summaryChips(r.inputs, r.options);
  $("summary").replaceChildren(...chips.map(([k, v]) => el("li", { class: "chip" }, el("span", { class: v ? "chip-k" : "chip-v", text: k }),
    v ? el("span", { class: "chip-v", text: v }) : null)));
}
function tile(o, label) {
  return el("a", { class: "tile", href: o.url, target: "_blank", rel: "noopener", title: o.name + " · " + size(o.size) },
    el("span", { class: "tile-name", text: label }), el("span", { class: "tile-file", text: o.name }));
}
function humanize(name) {
  const b = name.replace(/\.[a-z]+$/i, "").replace(/[_-]+/g, " ");
  return b.charAt(0).toUpperCase() + b.slice(1);
}
function renderReports() {
  const r = S.run || {}, outs = r.outputs || [];
  $("reports").classList.toggle("hidden", !outs.length || r.state === "draft");
  const byName = Object.fromEntries(outs.map((o) => [o.name, o])), used = new Set(["report.html"]), groups = [];
  for (const [title, items] of REPORT_GROUPS) {
    const tiles = items.filter(([f]) => byName[f]).map(([f, label]) => { used.add(f); return tile(byName[f], label); });
    if (tiles.length) groups.push([title, tiles]);
  }
  const pdfs = outs.filter((o) => o.name.endsWith(".pdf"));
  pdfs.forEach((o) => used.add(o.name));
  if (pdfs.length) groups.push(["PDF copies", pdfs.map((o) => tile(o, humanize(o.name)))]);
  const more = outs.filter((o) => o.name.endsWith(".html") && !used.has(o.name));
  more.forEach((o) => used.add(o.name));
  if (more.length) groups.push(["More pages", more.map((o) => tile(o, humanize(o.name)))]);
  const data = outs.filter((o) => !used.has(o.name)).map((o) => el("a", { class: "datafile", href: o.url, target: "_blank",
    rel: "noopener" }, o.name, el("span", { class: "muted", text: " " + size(o.size) })));
  $("report-groups").replaceChildren(
    ...groups.map(([t, tiles]) => el("div", { class: "rgroup" }, el("h3", { text: t }), el("div", { class: "tiles" }, ...tiles))),
    data.length ? el("div", { class: "rgroup" }, el("h3", { text: "Data files and log" }), el("div", { class: "datafiles" }, ...data)) : "");
}

/* ── earlier runs ── */
async function loadRuns() {
  let runs = [];
  try { runs = (await api("GET", "/api/runs")).runs; } catch (e) { return; }
  S.earlier = runs.filter((r) => r.state === "succeeded" && r.has_results);
  runs = runs.filter((r) => r.state !== "draft" || r.genome);           // a draft with no genome has nothing to show
  S.picked = S.picked.filter((id) => S.earlier.some((r) => r.id === id));
  $("runs").replaceChildren(...(runs.length ? runs.map((r) => el("tr", { class: r.id === S.runId ? "current" : false },
    el("td", { class: "sel" }, r.state === "succeeded" && r.has_results
      ? el("input", { type: "checkbox", "data-id": r.id, "aria-label": "Select this run to compare it with another",
        checked: S.picked.includes(r.id), onchange: (e) => pickRun(r.id, e.target.checked) }) : null),
    el("td", { text: when(r.created) }),
    el("td", { class: "name" }, r.genome || "—", r.again_of ? el("span", { class: "muted small", text: "  (run again)" }) : null),
    el("td", {}, el("span", { class: "pill p-" + r.state, text: STATE_NAMES[r.state] || r.state }),
      r.state === "succeeded" && r.started && r.finished
        ? el("span", { class: "muted small", text: "  in " + spoken(Date.parse(r.finished) - Date.parse(r.started)) }) : null),
    el("td", { class: "right" },
      r.state === "succeeded" ? el("a", { class: "btn small", href: "/runs/" + r.id + "/report.html", target: "_blank", rel: "noopener",
        text: "Main report" }) : null,
      DONE.includes(r.state) ? el("button", { type: "button", class: "btn small ghost", text: "Run again", onclick: () => openAgain(r.id) }) : null,
      el("button", { type: "button", class: "btn small ghost", text: r.state === "draft" ? "Continue" : "Details",
        onclick: () => openRun(r.id) }))))
    : [el("tr", {}, el("td", { colspan: "5", class: "muted", text: "No runs yet. Each run you start is listed here." }))]));
  renderPicked();
  if (S.opts) { renderCompare(); renderSince(); }
}

/* ── first-run reference data: the page shows what is missing and downloads only what the person names, after asking ── */
const D = { status: null, timer: null };
function clinvarText(cv) {
  if (!cv || !cv.release) return "";
  const when = new Date(cv.release + "T12:00:00").toLocaleDateString(undefined, { day: "numeric", month: "long", year: "numeric" });
  return "ClinVar release of " + when + " (" + (cv.age_days === 0 ? "today" : cv.age_days + (cv.age_days === 1 ? " day" : " days") + " old") + ").";
}
function dataMsg(text, kind) {
  const m = $("data-msg");
  m.textContent = text || ""; m.className = "msg " + (kind || "warn"); m.classList.toggle("hidden", !text);
}
function dataOffered() { return (D.status && D.status.assets || []).filter((a) => !a.present && D.status.missing.includes(a.option)); }
function renderData() {
  const st = D.status, job = st.job || {}, running = job.state === "running";
  const linked = st.linked_folder || "";
  const missing = dataOffered(), others = (st.assets || []).filter((a) => !a.present && !st.missing.includes(a.option));
  const cardHidden = st.complete && !running && !D.showDone && !linked && !D.refreshing;
  $("data-card").classList.toggle("hidden", cardHidden);
  const cv = st.clinvar || {};
  $("data-fresh").classList.toggle("hidden", !(cardHidden && cv.release));
  if (cv.release) {
    $("data-fresh-text").textContent = "Reference data is on this Mac. " + clinvarText(cv);
    $("data-fresh").classList.toggle("old", cv.age_days > 35);
  }
  $("data-note").textContent = D.refreshing ? "ClinVar" : linked ? "using your folder" : (st.complete ? "all present" : missing.length + " to download");
  $("data-list").classList.toggle("hidden", !!D.refreshing);
  $("data-yes").textContent = D.refreshing ? "Yes, check ClinVar" : "Yes, download";
  $("data-lead").textContent = D.refreshing ? "ClinVar publishes a new release about once a week. " + clinvarText(cv) : linked
    ? (st.complete ? "GenomeLens is using the reference data in " + homeShort(linked) + ". It only reads from that folder. " + clinvarText(st.clinvar)
      : "GenomeLens is using the folder " + homeShort(linked) + ", which does not have every piece. It only reads from it, so it downloads nothing there: "
        + "to add pieces, run genomelens setup yourself in a terminal, or stop using the folder.")
    : st.complete
    ? "The reference data is on this Mac. Nothing more to download."
    : "The analysis reads public reference data (the human genome, ClinVar and the rest) that is not on this Mac yet. Nothing is downloaded "
      + "until you say so; each piece is public, and is kept in " + homeShort(st.reference_dir) + ".";
  $("data-list").replaceChildren(...(st.assets || []).map((a) => el("li", { class: a.present ? "have" : "" },
    el("span", { class: "dot", "aria-hidden": "true" }),
    el("span", { class: "what", text: a.name }),
    el("span", { class: "cost", text: a.present ? "present" : (linked ? "not in that folder"
      : (st.missing.includes(a.option) ? a.size : "from a terminal: genomelens setup")) }))));
  $("data-download").classList.toggle("hidden", running || !missing.length || !!linked);
  $("data-cancel").classList.toggle("hidden", !running);
  $("data-unlink").classList.toggle("hidden", !linked || running);
  $("data-have").classList.toggle("hidden", !!linked || running || !!D.refreshing);
  $("data-download").disabled = running;
  const log = $("data-log");
  log.classList.toggle("hidden", !(job.output && job.output.length));
  log.textContent = (job.output || []).slice(-30).join("\n");
  log.scrollTop = log.scrollHeight;
  const names = (job.options || []).map((o) => ((st.assets || []).find((a) => a.option === o) || { name: o }).name);
  if (running) dataMsg("Downloading " + names.join(", ") + "…", "warn");
  else if (job.state === "succeeded") dataMsg("Done. The reference data is on this Mac.", "ok");
  else if (job.state === "failed") dataMsg("The download stopped with an error (see below). Nothing partial is used; press Download to try again.", "bad");
  else if (job.state === "canceled") dataMsg("The download was stopped.", "warn");
  else dataMsg("");
  return running;
}
async function loadData() {
  try { D.status = await api("GET", "/api/setup"); } catch (e) { return; }              // a page without this route says nothing
  const running = renderData();
  clearTimeout(D.timer);
  if (running) { D.sawRunning = true; D.timer = setTimeout(loadData, 2000); }
  else if (D.sawRunning && D.status.job && D.status.job.state === "succeeded") { D.showDone = true; renderData(); }   // said once, not on every reload
}
function askDownload() {
  const missing = dataOffered();
  if (!missing.length) return;
  D.pending = missing.map((a) => a.option);
  $("data-ask-list").replaceChildren(...missing.map((a) => el("li", { text: a.name + ": " + a.size })));
  $("data-ask-where").textContent = "They go to " + homeShort(D.status.reference_dir) + " on this Mac. You can stop the download at any time.";
  $("data-ask").classList.remove("hidden"); $("data-download").classList.add("hidden");
  $("data-yes").focus();
}
function askRefresh() {
  D.pending = ["--clinvar-refresh"]; D.refreshing = true;
  renderData();
  $("data-ask-list").replaceChildren(el("li", { text: "ClinVar: about 380 MB, only if ClinVar has published a newer release than yours" }));
  $("data-ask-where").textContent = "It asks ClinVar's public server (NCBI) for the date of its latest release; nothing is downloaded when yours is current. "
    + "What it fetches goes to " + homeShort(D.status.reference_dir) + ". You can stop it at any time.";
  $("data-ask").classList.remove("hidden"); $("data-download").classList.add("hidden");
  $("data-yes").focus();
}
function closeAsk() { D.pending = null; D.refreshing = false; $("data-ask").classList.add("hidden"); renderData(); }
async function confirmDownload() {
  const options = D.pending || dataOffered().map((a) => a.option);
  D.pending = null; D.refreshing = false;
  $("data-ask").classList.add("hidden");
  try { await api("POST", "/api/setup/start", { options, confirm: true }); }
  catch (e) { dataMsg(e.message, "bad"); return renderData(); }
  loadData();
}
function askLink() {
  const folder = $("data-folder").value.trim();
  if (!folder) { dataMsg("Type the full path of the folder first.", "warn"); return; }
  dataMsg("");
  $("data-link-where").textContent = folder;
  $("data-link-ask").classList.remove("hidden"); $("data-link").classList.add("hidden");
  $("data-link-yes").focus();
}
function closeLinkAsk() { $("data-link-ask").classList.add("hidden"); $("data-link").classList.remove("hidden"); }
async function confirmLink() {
  const folder = $("data-folder").value.trim();
  closeLinkAsk();
  try { await api("POST", "/api/setup/link", { folder, confirm: true }); }
  catch (e) { dataMsg(e.message, "bad"); return; }
  $("data-folder").value = ""; dataMsg("");
  loadData();
}
async function unlinkFolder() {
  try { await api("POST", "/api/setup/unlink", {}); } catch (e) { dataMsg(e.message, "bad"); }
  loadData();
}
/* ── choose two runs and compare them: what differs, and what about the two runs can explain it (GET /api/compare/<run>/<run>) ── */
function pickRun(id, on) {
  S.picked = S.picked.filter((x) => x !== id);
  if (on) S.picked.push(id);
  if (S.picked.length > 2) S.picked = S.picked.slice(-2);              // the two chosen last
  renderPicked();
}
function renderPicked() {
  for (const box of document.querySelectorAll("#runs input[type=checkbox]")) box.checked = S.picked.includes(box.dataset.id);
  $("cmp-go").disabled = S.picked.length !== 2;
  $("cmp-hint").textContent = S.picked.length === 2 ? "The earlier of the two is compared with the later."
    : S.picked.length === 1 ? "Pick one more finished run." : "Pick two finished runs to see what changed between them.";
}
const KIND_WORDS = { added: "new", removed: "gone", changed: "changed" };
function shown(v, kind) {
  if (v == null || v === "") return "—";
  if (kind === "money" && typeof v === "number") return (v < 0 ? "-$" : "$") + Math.abs(Math.round(v)).toLocaleString();
  return typeof v === "number" ? v.toLocaleString() : String(v);
}
function movement(a, b, kind, delta) {
  if (a === b || delta == null) return a === b ? "" : "changed";
  return (delta > 0 ? "+" : "-") + shown(Math.abs(delta), kind);
}
function table(headers, rows, numeric) {
  return el("table", {}, el("thead", {}, el("tr", {}, ...headers.map((h, i) => el("th", { class: (numeric || []).includes(i) ? "num" : false, text: h })))),
    el("tbody", {}, ...rows.map((cells) => el("tr", {}, ...cells.map((c, i) => el("td", { class: (numeric || []).includes(i) ? "num" : false, text: c }))))));
}
function runLabel(d) { return [when(d.created), d.genome].filter(Boolean).join(" · "); }
function renderComparison(res) {
  const body = $("cmp-body"), nodes = [];
  nodes.push(el("p", {}, el("strong", { text: "Earlier: " }), runLabel(res.a), el("br"), el("strong", { text: "Later: " }), runLabel(res.b)));
  nodes.push(el("ul", {}, ...res.summary.map((line) => el("li", { text: line }))));
  nodes.push(el("h3", { text: "What can explain a difference" }));
  nodes.push(res.why.length
    ? table(["What", "Earlier run", "Later run", "What it can change"], res.why.map((w) => [w.label, shown(w.a), shown(w.b), w.effect || ""]))
    : el("p", { class: "muted", text: "Nothing recorded about the two runs differs: the genome file, the program, the reference data and the options are the same." }));
  if (res.headline.length) {
    nodes.push(el("h3", { text: "Headline figures" }));
    nodes.push(table(["", "Earlier run", "Later run", "Change"], res.headline.map((h) => [h.label, shown(h.a, h.kind), shown(h.b, h.kind), movement(h.a, h.b, h.kind, h.delta)]), [1, 2, 3]));
    nodes.push(el("p", { class: "hint", text: "Dollar figures are the model's estimates, as the main report states them; they are not clinical claims." }));
  }
  const f = res.findings, n = f.counts;
  nodes.push(el("h3", { text: "Findings" }));
  if (!n.added && !n.removed && !n.changed) nodes.push(el("p", { class: "muted", text: "No finding is new, gone or changed." }));
  const card = (x) => el("li", { text: [x.name, x.gene && x.gene !== x.name ? "(" + x.gene + ")" : "", x.value != null ? "value " + shown(x.value, "money") : "", x.confidence ? "evidence: " + x.confidence : ""].filter(Boolean).join(" · ") });
  for (const [key, title, items] of [["added", "New in the later run", f.added], ["removed", "Gone from the later run", f.removed]]) {
    if (n[key]) nodes.push(el("details", { open: n[key] <= 5 }, el("summary", { text: title + " (" + n[key] + ")" }), el("ul", {}, ...items.map(card)),
      n[key] > items.length ? el("p", { class: "hint", text: (n[key] - items.length) + " more are not listed." }) : null));
  }
  if (n.changed) {
    nodes.push(el("details", { open: n.changed <= 5 }, el("summary", { text: "Changed (" + n.changed + ")" }),
      el("ul", {}, ...f.changed.map((x) => el("li", {}, el("strong", { text: x.name }),
        el("ul", {}, ...x.changes.map((c) => el("li", { text: c.label + ": " + shown(c.a, c.kind) + " → " + shown(c.b, c.kind) })),
          x.other_fields ? el("li", { class: "muted", text: x.other_fields + " other field" + (x.other_fields === 1 ? "" : "s") + " changed" }) : null)))),
      n.changed > f.changed.length ? el("p", { class: "hint", text: (n.changed - f.changed.length) + " more are not listed." }) : null));
  }
  const g = res.other.groups;
  if (g.length) {
    nodes.push(el("details", {}, el("summary", { text: "Everything else that differs (" + res.other.total.toLocaleString() + (res.other.total === 1 ? " field" : " fields") + " in "
      + (g.length + res.other.more_groups) + ((g.length + res.other.more_groups) === 1 ? " group)" : " groups)") }),
      table(["Where", "Field", "What", "How many", "Example (earlier → later)"], g.map((x) => [x.file, x.field, KIND_WORDS[x.kind] || x.kind, x.count.toLocaleString(),
        x.examples.length ? shown(x.examples[0].a) + " → " + shown(x.examples[0].b) : ""]), [3]),
      res.other.more_groups ? el("p", { class: "hint", text: "The " + g.length + " biggest groups are listed; " + res.other.more_groups + " smaller ones are not." }) : null));
  }
  if (res.notes.length) nodes.push(el("ul", { class: "muted" }, ...res.notes.map((t) => el("li", { text: t }))));
  body.replaceChildren(...nodes);
}
async function compareRuns() {
  if (S.picked.length !== 2) return;
  const [a, b] = [...S.picked].sort();                                    // a run's id starts with its time: the earlier run first
  $("cmp-card").classList.remove("hidden");
  $("cmp-body").replaceChildren(el("p", { class: "muted", text: "Comparing…" }));
  $("cmp-go").disabled = true;
  try { renderComparison(await api("GET", "/api/compare/" + a + "/" + b)); }
  catch (e) { $("cmp-body").replaceChildren(el("p", { class: "msg bad", text: e.message })); }
  $("cmp-go").disabled = S.picked.length !== 2;
  $("cmp-card").scrollIntoView({ behavior: "smooth", block: "start" });
}

/* ── run again: a new draft with an earlier run's files and options (POST /api/runs/<run>/again); nothing is copied ── */
function openAgain(id) {
  S.againOf = id;
  $("again-mode").value = ""; $("again-compare").checked = true;
  $("again-msg").classList.add("hidden");
  const d = $("again-dialog"); if (d.showModal && !d.open) d.showModal();
}
async function runAgain() {
  const msg = $("again-msg");
  $("again-go").disabled = true;
  try {
    const run = await api("POST", "/api/runs/" + S.againOf + "/again", { report_mode: $("again-mode").value, compare: $("again-compare").checked });
    $("again-dialog").close();
    await openRun(run.id);
    if (run.skipped && run.skipped.length) say("These files of the earlier run are no longer where they were, so they are not in the new run: " + run.skipped.join(", ") + ".", "warn");
  } catch (e) { msg.textContent = e.message; msg.className = "msg bad"; }
  $("again-go").disabled = false;
}

/* ── start here: a short guide, opened by its button and once by itself on a first visit ── */
function startSeen() { try { return localStorage.getItem("genomelens.start-seen") === "1"; } catch (e) { return false; } }
function startMark() { try { localStorage.setItem("genomelens.start-seen", "1"); } catch (e) { /* a private window: it is offered again next time */ } }
function openStart() { const d = $("start-dialog"); if (d.showModal && !d.open) { d.showModal(); d.scrollTop = 0; } }   // a narrow window scrolls to the button; start at the top
function closeStart() { const d = $("start-dialog"); if (d.open) d.close(); startMark(); }
async function cancelDownload() {
  try { await api("POST", "/api/setup/cancel", {}); } catch (e) { dataMsg(e.message, "bad"); }
  loadData();
}

/* ── wiring ── */
function wire() {
  $("data-download").addEventListener("click", askDownload);
  $("data-fresh-check").addEventListener("click", askRefresh);
  $("data-no").addEventListener("click", closeAsk);
  $("data-yes").addEventListener("click", confirmDownload);
  $("data-cancel").addEventListener("click", cancelDownload);
  $("start-open").addEventListener("click", openStart);
  $("start-close").addEventListener("click", closeStart);
  $("start-dialog").addEventListener("close", startMark);
  $("data-link").addEventListener("click", askLink);
  $("data-link-no").addEventListener("click", closeLinkAsk);
  $("data-link-yes").addEventListener("click", confirmLink);
  $("data-unlink").addEventListener("click", unlinkFolder);
  $("data-folder").addEventListener("keydown", (e) => { if (e.key === "Enter") { e.preventDefault(); askLink(); } });
  const drop = $("drop"), pick = $("file-input");
  drop.addEventListener("click", () => pick.click());
  drop.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick.click(); } });
  pick.addEventListener("change", () => { addFiles(pick.files); pick.value = ""; });
  $("compare-run").addEventListener("change", () => { S.compareRun = $("compare-run").value; render(); schedulePreview(); });
  for (const ev of ["dragenter", "dragover"]) drop.addEventListener(ev, (e) => { e.preventDefault(); drop.classList.add("over"); });
  drop.addEventListener("dragleave", () => drop.classList.remove("over"));
  drop.addEventListener("drop", (e) => {
    e.preventDefault(); drop.classList.remove("over");
    const items = [...(e.dataTransfer.items || [])];
    if (items.some((i) => i.webkitGetAsEntry && i.webkitGetAsEntry() && i.webkitGetAsEntry().isDirectory)) {
      return say("Drop the files themselves, not a folder.", "warn");
    }
    addFiles(e.dataTransfer.files);
  });
  for (const ev of ["dragover", "drop"]) window.addEventListener(ev, (e) => e.preventDefault());
  $("path-add").addEventListener("click", () => addPath($("path-input").value));
  $("path-input").addEventListener("keydown", (e) => { if (e.key === "Enter") addPath($("path-input").value); });
  $("use-test").addEventListener("click", () => S.opts && S.opts.test_genome ? addPath(S.opts.test_genome)
    : say("The test genome is not in this checkout.", "warn"));
  $("run").addEventListener("click", start);
  $("cmp-go").addEventListener("click", compareRuns);
  $("cmp-since").addEventListener("click", () => { S.picked = [S.run.compare_run, S.runId]; renderPicked(); compareRuns(); });
  $("cmp-close").addEventListener("click", () => $("cmp-card").classList.add("hidden"));
  $("again-go").addEventListener("click", runAgain);
  $("again-cancel").addEventListener("click", () => $("again-dialog").close());
  $("cancel").addEventListener("click", cancelRun);
  $("new-run").addEventListener("click", newRun);
  $("copy-cmd").addEventListener("click", async () => {
    const text = (S.run && S.run.state !== "draft" ? S.run.command : S.command) || "";
    const label = $("copy-cmd").lastElementChild;
    try { await navigator.clipboard.writeText(text); label.textContent = "Copied"; setTimeout(() => { label.textContent = "Copy"; }, 1400); }
    catch (e) { say("Copying did not work here; select the command and copy it instead.", "warn"); }
  });
  document.addEventListener("click", (e) => { if (!$("privacy").contains(e.target)) $("privacy").open = false; });
  document.addEventListener("keydown", (e) => { if (e.key === "Escape") $("privacy").open = false; });
}
async function init() {
  if (location.search) history.replaceState(null, "", "/");
  hydrateIcons(); wire();
  try { S.opts = await api("GET", "/api/options"); } catch (e) { return say("The server did not answer: " + e.message, "bad"); }
  $("runs-root").textContent = homeShort(S.opts.runs_root);
  renderForm(); renderFiles(); render(); loadRuns(); loadData();
  if (!startSeen()) openStart();
}
init();
</script>
</body>
</html>
"""


def render_page(*, nonce: str, token: str) -> str:
    """The page with this response's nonce and the session key filled in (both are URL-safe base64 already)."""
    return _PAGE.replace("__NONCE__", html.escape(nonce, quote=True)).replace("__KEY__", html.escape(token, quote=True))
