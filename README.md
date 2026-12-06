# Interactive CENP-A deep mutational scanning browser

- Interactive map of every CENP-A missense, nonsense and synonymous variant measured by pooled deep mutational scanning in HEK293T landing-pad cells, in a wild-type background (`hsAS126`) and a polyclonal CENP-B knockout background (`hsMT073`).
- Scores are mapped onto four structures, selectable from the dataset menu in the viewer: `7PII`, `3R45`, `6BUZ` and `6MUP`.
- Rendered by [dms-viz](https://dms-viz.github.io), the Bloom laboratory viewer. This repository holds the data and the specification; the viewer itself is hosted.
- Supports the CENP-A deep mutational scanning manuscript.

## View it

- Open <https://malik-lab-fredhutch.github.io/dms-cenpa-2026>. This is the address the manuscript cites.
- That address is [index.html](./index.html), a redirect to the hosted viewer loading [cenpa_dms.json](./cenpa_dms.json) from the same site. It exists so the manuscript carries one short, stable URL; if the viewer's own URL ever changes, that file is the only thing to update, and printed copies of the paper stay correct.
- The link only works because this repository is **public** and **GitHub Pages is enabled** on `main` at the repository root. The viewer fetches the specification from the reader's browser, so a private repository would return 404 to everyone, authors included. Do not make this repository private again without first moving the specification somewhere else public.
- The viewer's `data` parameter must point at a raw, public, CORS-accessible URL. A `github.com/.../blob/...` page URL does not work. The raw URL `https://raw.githubusercontent.com/malik-lab-fredhutch/dms-cenpa-2026/main/cenpa_dms.json` also works and is the fallback if Pages is not enabled; it is longer and tied to the branch name.

## What is here

| Path | Contents |
| --- | --- |
| [cenpa_dms.json](./cenpa_dms.json) | The dms-viz specification, 5.6 MB, four datasets. This is the only file the viewer reads. |
| [index.html](./index.html) | The redirect the manuscript links to. Served by GitHub Pages. |
| [description.md](./description.md) | The description panel shown inside the viewer. Joined into the specification. |
| [data/](./data) | The five Rosace score tables the specification is built from. |
| [scripts/make_dms_viz.py](./scripts/make_dms_viz.py) | Builds the specification from those tables. |
| [tables/dms_viz_input.csv](./tables/dms_viz_input.csv) | Mutation-level input, 5,725 rows: 2 backgrounds by 2,864 scored variants. Shared by all four datasets. |
| [tables/dms_viz_sitemap_7pii.csv](./tables/dms_viz_sitemap_7pii.csv) and siblings | One sitemap per structure, sites 1 to 140. Reference, sequential and structure numbering all agree; only the chain list differs. |

- Everything the script reads is in this repository. Nothing is read from outside it.

## Regenerate

- Install the builder, which is not a dependency of the viewer: `pip install configure-dms-viz==1.7.0`. Python 3.12.8 and `pandas` were used.
- Run from the root of this repository: `python scripts/make_dms_viz.py`.
- Needs network access: `--check-pdb True` downloads all four entries from RCSB.
- Every choice is a hardcoded variable at the top of the script. There are no command-line arguments.

## Provenance

- The five tables in [data/](./data) are copies of the outputs of `analysis/maria/deepseq/2025-10-31_i067_dms_barcodes` in the `rasilab/cenpa` repository, which is where the scores are produced. Regenerate them there, then copy them here; this repository does not recompute fitness scores.
- Scores come from `Rosace`. Variants are classified from its `label` column, which derives from the `test.neg` and `test.pos` posterior tests.

## Choices worth knowing

- **Structures.** All four are the structures the manuscript uses. Each becomes its own dataset, carrying the same 5,725 mutation rows, which is why the specification is four times the size of a single-structure one.

  | PDB | Complex | CENP-A chains | Resolved | Sites absent |
  | --- | --- | --- | --- | --- |
  | `7PII` | CCAN-CENP-A alpha-satellite complex | A, E | 41-139, 46-139 | 40 of 139 |
  | `3R45` | CENP-A-H4-HJURP | A | 59-140 | 57 of 139 |
  | `6BUZ` | CENP-A nucleosome with CENP-N | A, E | 45-135 | 48 of 139 |
  | `6MUP` | CENP-A nucleosome with CENP-C and CENP-N | A, E | 38-139, 39-139 | 37 of 139 |

  - 100% of wildtype residues match the structure in every case. The absent sites are the unresolved N-terminal tail.
  - DNA chains `I` and `J` are excluded wherever present; `3R45` has none. Other histone, CENP-C, CENP-N and HJURP chains stay as grey context.
  - In all four entries the CENP-A author residue numbering is UniProt `P49450` numbering directly, so no offset is applied. `3R45` chain A continues past residue 140 with a C-terminal extension that carries no data and is ignored.
- **Dataset order.** `configure-dms-viz join` sorts datasets by name, so the names are written to group the three nucleosome structures together and to put `7PII` first, which is the dataset the viewer opens on.
- **Line plot.** The per-site summary is the dms-viz `mean` over the heatmap alphabet, with stop codons excluded. It is **not** the Rosace position-level estimate phi, which is a shrunk posterior that differs from a plain mean by up to 1.12 although the two correlate at r = 0.99. phi is carried as a tooltip instead.
- **Filter.** dms-viz filters are lower bounds, and the Rosace local false sign rate never exceeds 0.5, so the filter uses a derived `confidence = 1 - lfsr` running from 0.5002 to 1. The floor `0.5002` is taken from the data and would need updating if the scores are regenerated.
- **Colours.** Wild type is blue `#0072B2` and the knockout vermillion `#D55E00`, both Okabe-Ito. `configure-dms-viz` assigns colours in sorted condition order, so the list is written knockout first.
- **Dropped rows.** Eleven rows per background carry no position and cannot be placed on the protein, among them the `M1I` initiator variant and the pooled wild-type entry.

## Verification

- All 5,725 wildtype residues in the input and in each of the four datasets of the written specification were checked against UniProt P49450, fetched from the REST API on 2026-12-06. The script raises if any disagree.
- Chain assignments, author residue numbering and DNA chain identity for all four entries were confirmed against the RCSB data API and the deposited mmCIF coordinates on 2026-12-06, not recalled.
- The single-structure specification was loaded end to end against the hosted viewer (dms-viz v0.8.6): both backgrounds appear in the legend, and the heatmap, line plots and structure panel all render.
- The published specification was fetched back from GitHub Pages on 2026-12-06 and is byte for byte identical to the local file. It is served as `application/json` with `access-control-allow-origin: *`, which is what the viewer needs, and is 5.6 MB uncompressed but 432 KB over the wire because Pages gzips it.
- The four-structure specification was opened in the hosted viewer on 2026-12-06 and confirmed to render.
- Rebuilding from this repository alone reproduces the specification byte for byte.

## Changelog

- 2026-12-06: confirmed the four-structure browser renders in the hosted viewer, and removed the old single-structure sitemap, which four per-structure sitemaps replace.
- 2026-12-06: made the repository public and enabled GitHub Pages, so the link in the manuscript resolves.
- 2026-12-06: added [index.html](./index.html) so the manuscript cites one short, stable URL, and added the link to the Data and Code Availability section of `manuscripts/dms` in the `rasilab/cenpa` repository.
- 2026-12-06: added `3R45`, `6BUZ` and `6MUP` alongside `7PII` as selectable datasets, moved the viewer description into [description.md](./description.md), and wrote one sitemap per structure.
- 2026-12-06: first version. Built in `rasilab/cenpa` as `analysis/maria/deepseq/2026-12-06_i067_dms_viz`, then moved here with its five input tables so this repository stands alone.
