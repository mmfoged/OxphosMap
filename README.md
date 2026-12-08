# OxphosMap

Python tool for mapping differential expression data onto OXPHOS complex 3D structures using PyMOL. Subunits are colored on a blue–white–red gradient according to their Log2 fold-change: downregulated subunits are blue, upregulated are red, and subunits absent from the dataset are gray.

# Setup

## Conda (recommended)

    conda env create -f environment.yml
    conda activate oxphosmap_env

To update an existing environment after changes to `environment.yml`:

    conda env update -f environment.yml --prune

## Manual (if PyMOL is already installed via Homebrew)

Get the path of the Python interpreter used by PyMOL. Open PyMOL and type:

    import sys
    print(sys.executable)

Then install dependencies into that interpreter (replace the path with the one returned above):

    /opt/homebrew/Cellar/pymol/3.1.0_1/libexec/bin/python -m pip install pandas matplotlib

# Usage

The script is run through PyMOL, not directly with Python. The `--` separator is required to distinguish OxphosMap's arguments from PyMOL's own arguments:

    pymol OxphosMap.py -- -p <path_to_DE_data> -s <path_to_structure_info> -l <log2fc_limit> -c <complex>

## Arguments

    -p: Path to the differential expression CSV. Must contain columns: GeneID (NCBI numeric gene IDs) and Log2FC.
    -s: Path to the structure metadata CSV. Must contain columns: GeneID, pdb, chain, complex.
        The bundled Data/All_complexes.csv covers all five OXPHOS complexes and can be used directly.
    -l: Log2FC clipping limit (absolute value). Values beyond this limit are clamped to it, preventing
        outliers from compressing the color scale. For example, a limit of 2 clamps all values to [-2, 2].
    -c: The OXPHOS complex to visualize. One of: CI, CII, CIII, CIV, CV.

## Example

    pymol OxphosMap.py -- -l 0.5 -p ./Data/data_example.csv -s ./Data/All_complexes.csv -c CI

## Output

- A `*_processed.csv` file is saved in the same directory as the input `-p` file. It contains the merged
  structure metadata, Log2FC values, and hex color codes for each subunit.
- PyMOL opens interactively with the complex structure colored by expression.

# Input data format

The `-p` file must use **NCBI numeric gene IDs** in the `GeneID` column — not gene symbols (e.g. use `4694`, not `NDUFA1`). The `GeneID` column must match the IDs used in `All_complexes.csv`.
