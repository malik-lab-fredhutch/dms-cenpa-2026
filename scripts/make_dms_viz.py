"""Build the interactive dms-viz specification for the CENP-A deep mutational scanning data.

One dataset is written per structure and the datasets are joined into a single
specification, so the viewer offers a structure dropdown. Run from the root of
this repository with `configure-dms-viz` on PATH (see the README). Every input
is in this repository; nothing is read from outside it.
"""

import json
import os
import subprocess
import tempfile

import pandas as pd

# ---------------------------------------------------------------------------
# Inputs (repository-relative)
# ---------------------------------------------------------------------------
SOURCE_DIR = "data"
SCORES_WT = f"{SOURCE_DIR}/rosace_scores_wt.csv"
SCORES_KO = f"{SOURCE_DIR}/rosace_scores_cenpb_ko.csv"
POSITION_WT = f"{SOURCE_DIR}/rosace_position_scores_wt.csv"
POSITION_KO = f"{SOURCE_DIR}/rosace_position_scores_cenpb_ko.csv"
POSITION_DELTA = f"{SOURCE_DIR}/rosace_position_scores_delta.csv"
GLOBAL_DESCRIPTION_MD = "description.md"

# ---------------------------------------------------------------------------
# Outputs (repository-relative)
# ---------------------------------------------------------------------------
OUTPUT_DIR = "tables"
INPUT_CSV = f"{OUTPUT_DIR}/dms_viz_input.csv"
SITEMAP_CSV = f"{OUTPUT_DIR}/dms_viz_sitemap_{{pdb}}.csv"
# The spec sits at the repository root so the raw URL the viewer loads stays short.
SPEC_JSON = "cenpa_dms.json"

# ---------------------------------------------------------------------------
# Protein and numbering
# ---------------------------------------------------------------------------
UNIPROT_ACCESSION = "P49450"
PROTEIN_LENGTH = 140
# Human CENP-A, UniProt P49450 (sequence version 1), checked against the
# UniProt REST API on 2026-12-06.
CENPA_SEQUENCE = (
    "MGPRRRSRKPEAPRRRSPSPTPTPGPSRRGPSLGASSHQHSRRRQGWLKEIRKLQKSTHL"
    "LIRKLPFSRLAREICVKFTRGVDFNWQAQALLALQEAAEAFLVHLFEDAYLLTLHAGRVT"
    "LFPKDVQLARRIRGLEEGLG"
)

# ---------------------------------------------------------------------------
# Structures
# ---------------------------------------------------------------------------
# Author chain identifiers, author residue numbering and DNA chains were read
# from the RCSB data API and the deposited mmCIF coordinates on 2026-12-06, not
# recalled. In all four entries the CENP-A author numbering is UniProt P49450
# numbering directly, so no offset is applied. `resolved` is the author residue
# range of the CENP-A chains, used only in the per-dataset description.
# The first entry is the one the viewer opens on.
STRUCTURES = [
    {
        "pdb": "7PII",
        "name": "CENP-A nucleosome, CCAN (7PII)",
        "chains": "A E",
        "excluded_chains": "I J",
        "resolved": "41-139 (chain A) and 46-139 (chain E)",
        "complex": (
            "the human CCAN-CENP-A alpha-satellite complex, in which CENP-A "
            "occupies chains A and E alongside histones H2A, H2B and H4 and "
            "two copies of CENP-C"
        ),
    },
    {
        "pdb": "3R45",
        "name": "CENP-A-H4-HJURP (3R45)",
        "chains": "A",
        "excluded_chains": "none",
        "resolved": "59-140 (chain A)",
        "complex": (
            "the CENP-A-histone H4 heterodimer bound to its chaperone HJURP, "
            "in which CENP-A is chain A, H4 chain B and HJURP chain C"
        ),
    },
    {
        "pdb": "6BUZ",
        "name": "CENP-A nucleosome, CENP-N (6BUZ)",
        "chains": "A E",
        "excluded_chains": "I J",
        "resolved": "45-135 (chains A and E)",
        "complex": (
            "the CENP-A nucleosome bound to CENP-N, in which CENP-A occupies "
            "chains A and E and CENP-N is present as a maltose-binding protein "
            "chimera in chain N"
        ),
    },
    {
        "pdb": "6MUP",
        "name": "CENP-A nucleosome, CENP-C and CENP-N (6MUP)",
        "chains": "A E",
        "excluded_chains": "I J",
        "resolved": "38-139 (chain A) and 39-139 (chain E)",
        "complex": (
            "the CENP-A nucleosome bound by two copies each of CENP-C and "
            "CENP-N, in which CENP-A occupies chains A and E"
        ),
    },
]

# ---------------------------------------------------------------------------
# Experiment naming and display
# ---------------------------------------------------------------------------
PLOT_TITLE = "CENP-A deep mutational scanning"
METRIC_COLUMN = "score"
METRIC_DISPLAY_NAME = "Fitness score"
CONDITION_COLUMN = "background"
CONDITION_DISPLAY_NAME = "Background"
CONDITION_WT = "Wild type"
CONDITION_KO = "CENP-B knockout"
DESCRIPTION_TEMPLATE = (
    "Rosace fitness scores for missense, nonsense and synonymous CENP-A "
    "variants from a pooled landing-pad deep mutational scan in HEK293T cells, "
    "measured in a wild-type background (hsAS126) and in a polyclonal CENP-B "
    "knockout background (hsMT073). Negative scores mark depleting, deleterious "
    "variants. Scores are mapped onto PDB {pdb}, {complex}. CENP-A residues "
    "{resolved} are resolved in this structure; sites outside that range, "
    "including most of the N-terminal tail, appear in the heatmap and line plot "
    "but have no position on the structure."
)

# ---------------------------------------------------------------------------
# Colour and scale choices
# ---------------------------------------------------------------------------
# Okabe-Ito colourblind-safe vermillion and blue. configure-dms-viz assigns
# colours to conditions in sorted order, so "CENP-B knockout" takes the first
# colour and "Wild type" the second.
CONDITION_COLORS = "#D55E00,#0072B2"
HEATMAP_LIMITS = "-3,0,1"
SUMMARY_STAT = "mean"
FLOOR_METRIC = "False"
# Grouped by side-chain property, stop codon last.
ALPHABET = "RKHDEQNSTYWFAILMVGPC*"
# Stop codons are excluded from the per-site summary statistic.
EXCLUDE_FROM_SUMMARY = "*"
# Keys the dms-viz JSON schema requires for each dataset.
REQUIRED_SPEC_KEYS = [
    "mut_metric_df",
    "sitemap",
    "metric_col",
    "conditions",
    "condition_colors",
    "alphabet",
    "pdb",
    "dataChains",
    "excludeChains",
]

# Filters are lower bounds in the dms-viz web tool, so local false sign rate is
# turned into a confidence so that sliding right keeps the confident variants.
FILTER_COLS = "{'confidence': 'Confidence (1 - LFSR)'}"
# Rosace reports a two-sided local false sign rate, so confidence never falls
# below 0.5; the slider therefore starts at the observed floor and shows all
# variants until it is moved.
FILTER_LIMITS = "{'confidence': [0.5002, 0.5002, 1]}"
TOOLTIP_COLS = (
    "{'mutation_type': 'Mutation type', 'classification': 'Classification', "
    "'score_sd': 'Score SD', 'phi': 'Position phi', 'delta_phi': 'Delta phi'}"
)

# ---------------------------------------------------------------------------
# Assemble the mutation-level input table
# ---------------------------------------------------------------------------
frames = []
for scores_path, position_path, condition in [
    (SCORES_WT, POSITION_WT, CONDITION_WT),
    (SCORES_KO, POSITION_KO, CONDITION_KO),
]:
    scores = pd.read_csv(scores_path)
    # Variants without a position (the M1I initiator variant, the pooled
    # wild-type entry and a handful of unassigned synonymous entries) cannot be
    # placed on the protein.
    scores = scores.dropna(subset=["position"]).copy()
    scores["site"] = scores["position"].astype(int)
    # Nonsense variants carry no `mutation` value; their stop codon is the last
    # character of the variant string.
    scores["mutant"] = scores["mutation"].where(
        scores["type"] != "nonsense", scores["variants"].str[-1]
    )
    scores = scores.dropna(subset=["mutant"]).copy()
    scores["confidence"] = 1 - scores["lfsr"]

    positions = pd.read_csv(position_path).rename(
        columns={"pos": "site", "phi_mean": "phi"}
    )
    positions = positions.dropna(subset=["site"]).copy()
    positions["site"] = positions["site"].astype(int)
    scores = scores.merge(positions[["site", "phi"]], on="site", how="left")

    frames.append(
        pd.DataFrame(
            {
                "site": scores["site"],
                "wildtype": scores["wildtype"],
                "mutant": scores["mutant"],
                CONDITION_COLUMN: condition,
                METRIC_COLUMN: scores["mean"].round(4),
                "score_sd": scores["sd"].round(4),
                "confidence": scores["confidence"].round(4),
                "mutation_type": scores["type"],
                "classification": scores["label"],
                "phi": scores["phi"].round(4),
            }
        )
    )

mutations = pd.concat(frames, ignore_index=True)

# Delta phi is a single between-background contrast per position, so the same
# value is attached to both backgrounds.
delta = pd.read_csv(POSITION_DELTA).rename(
    columns={"position": "site", "delta_score": "delta_phi"}
)
delta["site"] = delta["site"].astype(int)
mutations = mutations.merge(delta[["site", "delta_phi"]], on="site", how="left")

# ---------------------------------------------------------------------------
# Check the wildtype residues against the UniProt sequence before writing
# ---------------------------------------------------------------------------
expected = mutations["site"].map(lambda s: CENPA_SEQUENCE[s - 1])
mismatched = mutations[mutations["wildtype"] != expected]
if len(mismatched):
    raise ValueError(
        f"{len(mismatched)} rows disagree with UniProt {UNIPROT_ACCESSION}: "
        f"{mismatched[['site', 'wildtype']].drop_duplicates().head().to_dict('records')}"
    )
synonymous = mutations[mutations["mutation_type"] == "sense"]
if not (synonymous["mutant"] == synonymous["wildtype"]).all():
    raise ValueError("Synonymous variants do not all have mutant equal to wildtype.")

mutations.to_csv(INPUT_CSV, index=False)

# ---------------------------------------------------------------------------
# One dataset per structure, then join them into a single specification
# ---------------------------------------------------------------------------
with tempfile.TemporaryDirectory() as workdir:
    per_structure_specs = []
    for structure in STRUCTURES:
        # Reference, sequential and structure numbering all agree for CENP-A in
        # every one of these entries; only the chain list differs.
        sitemap_csv = SITEMAP_CSV.format(pdb=structure["pdb"].lower())
        sitemap = pd.DataFrame({"reference_site": range(1, PROTEIN_LENGTH + 1)})
        sitemap["sequential_site"] = sitemap["reference_site"]
        sitemap["protein_site"] = sitemap["reference_site"]
        sitemap["chains"] = structure["chains"]
        sitemap.to_csv(sitemap_csv, index=False)

        spec_path = f"{workdir}/{structure['pdb'].lower()}.json"
        command = [
            "configure-dms-viz",
            "format",
            "--name", structure["name"],
            "--input", INPUT_CSV,
            "--sitemap", sitemap_csv,
            "--metric", METRIC_COLUMN,
            "--metric-name", METRIC_DISPLAY_NAME,
            "--condition", CONDITION_COLUMN,
            "--condition-name", CONDITION_DISPLAY_NAME,
            "--structure", structure["pdb"],
            "--included-chains", structure["chains"],
            "--excluded-chains", structure["excluded_chains"],
            "--alphabet", ALPHABET,
            "--colors", CONDITION_COLORS,
            "--heatmap-limits", HEATMAP_LIMITS,
            "--summary-stat", SUMMARY_STAT,
            "--floor", FLOOR_METRIC,
            "--exclude-amino-acids", EXCLUDE_FROM_SUMMARY,
            "--tooltip-cols", TOOLTIP_COLS,
            "--filter-cols", FILTER_COLS,
            "--filter-limits", FILTER_LIMITS,
            "--title", PLOT_TITLE,
            "--description", DESCRIPTION_TEMPLATE.format(**structure),
            "--check-pdb", "True",
            "--output", spec_path,
        ]
        print(" ".join(command))
        subprocess.run(command, check=True)
        per_structure_specs.append(spec_path)

    join_command = [
        "configure-dms-viz",
        "join",
        "--input", ", ".join(per_structure_specs),
        "--output", SPEC_JSON,
    ]
    if os.path.exists(GLOBAL_DESCRIPTION_MD):
        join_command += ["--description", GLOBAL_DESCRIPTION_MD]
    print(" ".join(join_command))
    subprocess.run(join_command, check=True)

# ---------------------------------------------------------------------------
# Read the specification back and check it against the schema and the sequence
# ---------------------------------------------------------------------------
spec = json.load(open(SPEC_JSON))
for structure in STRUCTURES:
    dataset = spec[structure["name"]]
    missing_keys = set(REQUIRED_SPEC_KEYS) - set(dataset)
    if missing_keys:
        raise ValueError(
            f"{structure['name']} is missing required keys: {sorted(missing_keys)}"
        )
    if dataset["pdb"].strip().upper()[:4] != structure["pdb"]:
        raise ValueError(f"{structure['name']} does not carry structure {structure['pdb']}.")
    if sorted(dataset["conditions"]) != sorted([CONDITION_WT, CONDITION_KO]):
        raise ValueError(f"Unexpected conditions in {structure['name']}: {dataset['conditions']}")
    written = pd.DataFrame(dataset["mut_metric_df"])
    expected = written["reference_site"].map(lambda s: CENPA_SEQUENCE[s - 1])
    if not (written["wildtype"] == expected).all():
        raise ValueError(
            f"Wildtype residues in {structure['name']} disagree with UniProt {UNIPROT_ACCESSION}."
        )
    print(f"Checked {len(written)} rows in {structure['name']} against UniProt {UNIPROT_ACCESSION}")

print(f"Wrote {len(mutations)} mutation rows to {INPUT_CSV}")
print(f"Wrote {len(STRUCTURES)} datasets to {SPEC_JSON}")
