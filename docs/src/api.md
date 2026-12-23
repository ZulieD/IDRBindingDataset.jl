/* Table explorer of the "Manipulation" page (docs/src/assets/explorer.js).
   Colours follow the light and dark themes of Documenter. */
#idr-explorer {
  --idr-line: rgba(127, 127, 127, 0.35);
  --idr-soft: rgba(127, 127, 127, 0.08);
  --idr-accent: #2e63b8;
  --idr-on-accent: #fff;
  margin: 1.5rem 0;
}
html.theme--documenter-dark #idr-explorer { --idr-accent: #6aa3ff; --idr-on-accent: #10141a; }

#idr-explorer .idr-section {
  border: 1px solid var(--idr-line); border-radius: 6px;
  padding: 0.6rem 1rem 0.9rem; margin: 0 0 1rem;
}
#idr-explorer legend { font-weight: 600; padding: 0 0.4rem; }
#idr-explorer h4 { margin: 0.6rem 0 0.3rem; font-size: 0.95rem; }
#idr-explorer label { cursor: pointer; }
#idr-explorer .idr-choice { display: flex; gap: 0.5rem; align-items: baseline; margin: 0.25rem 0; }
#idr-explorer .idr-check { display: inline-flex; gap: 0.35rem; align-items: center; margin: 0.15rem 1rem 0.15rem 0; }
#idr-explorer .idr-source .idr-check { display: flex; }
#idr-explorer small { opacity: 0.75; }
#idr-explorer .idr-inline { display: flex; flex-wrap: wrap; gap: 0.5rem 0.8rem; align-items: center; margin: 0.4rem 0; }
#idr-explorer .idr-label { font-weight: 600; min-width: 9.5rem; }
#idr-explorer textarea { flex: 1 1 20rem; font: inherit; font-size: 0.9rem; }
#idr-explorer input[type=date], #idr-explorer input[type=search], #idr-explorer textarea {
  padding: 0.25rem 0.5rem; border: 1px solid var(--idr-line); border-radius: 4px;
  background: transparent; color: inherit;
}
#idr-explorer .idr-search { flex: 1 1 14rem; }
#idr-explorer button {
  font: inherit; font-size: 0.9rem; padding: 0.3rem 0.8rem; border-radius: 4px; cursor: pointer;
  border: 1px solid var(--idr-line); background: var(--idr-soft); color: inherit;
}
#idr-explorer button:disabled { opacity: 0.4; cursor: default; }
#idr-explorer button.idr-primary { background: var(--idr-accent); border-color: var(--idr-accent); color: var(--idr-on-accent); }
#idr-explorer .idr-coltable { border-top: 1px solid var(--idr-line); padding: 0.4rem 0; }
#idr-explorer .idr-coltable summary { cursor: pointer; }
#idr-explorer .idr-coltable summary button { padding: 0 0.5rem; margin-left: 0.5rem; font-size: 0.8rem; }
#idr-explorer .idr-colgrid { display: flex; flex-wrap: wrap; padding: 0.3rem 0 0 1rem; }
#idr-explorer .idr-colgrid code, #idr-explorer .idr-source code { font-size: 0.82rem; }
#idr-explorer .idr-actions { display: flex; gap: 1rem; align-items: center; margin: 0 0 1rem; }
#idr-explorer .idr-status { font-size: 0.9rem; }
#idr-explorer .idr-error { color: #c0392b; }
#idr-explorer .idr-scroll { overflow-x: auto; border: 1px solid var(--idr-line); border-radius: 6px; margin: 0.5rem 0; }
#idr-explorer table.idr-table { margin: 0; font-size: 0.82rem; border-collapse: collapse; width: 100%; display: table; }
#idr-explorer .idr-table th, #idr-explorer .idr-table td {
  padding: 0.3rem 0.6rem; white-space: nowrap; border: 0; border-bottom: 1px solid var(--idr-line); text-align: left;
}
#idr-explorer .idr-table th button { border: 0; background: none; padding: 0; font-weight: 600; }
#idr-explorer .idr-table th[aria-sort=ascending] button::after { content: " ▲"; }
#idr-explorer .idr-table th[aria-sort=descending] button::after { content: " ▼"; }
#idr-explorer .idr-num { text-align: right !important; font-variant-numeric: tabular-nums; }
#idr-explorer .idr-pager span { margin-right: auto; font-size: 0.9rem; }
