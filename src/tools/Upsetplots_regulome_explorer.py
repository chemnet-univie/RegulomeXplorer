# -*- coding: utf-8 -*-
"""
UpSet plot from RegulomeXplorer regulome_terms.tsv output files.

Point INPUT_FOLDER at a folder containing one or more
*_regulome_terms.tsv files (one per cell line / condition).
The cell line label shown in the plot is extracted from the filename:
  <date>_<CellLine>_<rest>_regulome_terms.tsv  →  CellLine

TERM is matched as a case-insensitive substring against the GO term
name column; all proteins from all matching terms are collected per file.
"""

import os
import re
from upsetplot import UpSet, from_contents
import matplotlib.pyplot as plt

# ── Parameters ────────────────────────────────────────────────────────────────
# ── Dox ──
#INPUT_FOLDER = r"./data/upset_plot_terms/dox"
#TERM         = "chromatin remodeling"
# ── Tax ──
INPUT_FOLDER = r"./data/upset_plot_terms/tax"
TERM         = "microtubule cytoskeleton organization" 

SAVE_PLOT    = True
# ──────────────────────────────────────────────────────────────────────────────

plt.rcParams.update({'font.size': 14, 'axes.labelsize': 14, 'xtick.labelsize': 14})


def extract_cell_line(filename: str) -> str:
    """Extract the cell line label from a regulome_terms TSV filename.

    Expected pattern (colons or underscores as time separators both accepted):
      2022-08-02 00:00:00_BT474_Con_vs_Ext_Dox_GOTERM_BP_DIRECT_regulome_terms.tsv
      2022-08-02 00_00_00_BT474_Con_vs_Ext_Dox_GOTERM_BP_DIRECT_regulome_terms.tsv
    Returns 'BT474' for the examples above.
    """
    name = os.path.basename(filename)
    match = re.match(r'\d{4}-\d{2}-\d{2}[\s_]\d{2}[:_]\d{2}[:_]\d{2}_(.+?)_', name)
    if match:
        return match.group(1)
    return os.path.splitext(name)[0]  # fallback: full stem


def get_proteins_for_term(filepath: str, term: str) -> list:
    """Return unique UniProt IDs for the GO term whose name exactly matches `term` (case-insensitive)."""
    proteins = []
    current_match = False
    with open(filepath, encoding='utf-8') as f:
        next(f)  # skip header line
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if not parts:
                continue
            row_type = parts[0]
            if row_type == 'Term':
                term_name = parts[7] if len(parts) > 7 else ''
                current_match = term.lower() == term_name.lower()
            elif row_type == 'Prot' and current_match:
                if len(parts) > 1 and parts[1]:
                    proteins.append(parts[1])
    return list(dict.fromkeys(proteins))  # deduplicate, preserve order


def build_upset_plot(input_folder: str, term: str, save: bool = False):
    """Build and display an UpSet plot of proteins associated with a GO term across cell lines.

    Scans all *_regulome_terms.tsv files in input_folder, extracts proteins matching
    the given term for each file, and renders an UpSet plot showing set intersections
    across cell lines. Optionally saves the plot as a PNG file.

    Args:
        input_folder: Path to the folder containing *_regulome_terms.tsv files.
        term: GO term name to match (case-insensitive substring match).
        save: If True, saves the plot as a PNG in input_folder.
    """
    tsv_files = sorted([
        f for f in os.listdir(input_folder)
        if f.endswith('_regulome_terms.tsv')
    ])
    if not tsv_files:
        print(f"No *_regulome_terms.tsv files found in: {input_folder}")
        return

    contents = {}
    for fname in tsv_files:
        cell_line = extract_cell_line(fname)
        proteins = get_proteins_for_term(os.path.join(input_folder, fname), term)
        contents[cell_line] = proteins
        if not proteins:
            print(f"  [{cell_line}] No proteins found for term '{term}' — included with 0.")

    if len(contents) < 2:
        print(f"Need at least 2 cell lines with data. Found: {list(contents.keys())}")
        return

    print(f"\nBuilding UpSet plot for term: '{term}'")
    for cell_line, proteins in contents.items():
        print(f"  {cell_line}: {len(proteins)} proteins")

    boolean_presence_df = from_contents(contents)

    upset = UpSet(boolean_presence_df,
                  subset_size='count',
                  show_counts=True,
                  sort_by='cardinality',
                  sort_categories_by='cardinality',
                  with_lines=True)

    fig = plt.figure(figsize=(12, 7))
    ax_dict = upset.plot(fig)

    ax_dict['intersections'].set_ylabel("Nr. shared proteins")
    ax_dict['totals'].set_xlabel("Proteins per cell line", loc='left')
    plt.suptitle(f"Proteins associated with {term}", fontsize=14)

    if save:
        save_path = os.path.join(input_folder, f"upsetplot_{term.replace(' ', '_')}.png")
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Plot saved to: {save_path}")

    plt.show()


build_upset_plot(INPUT_FOLDER, TERM, SAVE_PLOT)


