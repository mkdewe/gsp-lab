# GSP: global/local quality scores of 3D structures of biological molecules within the context of the reference structure

The proposed tool (Geometric Spherical Precision) allows users to compute two measures, describing the accuracy of 3D predictions within the context of the native structure from both global and local perspectives, represented by the following equations:

![scores](src/gsp/doc/score-equations.png)

It supports 3D structures of nucleic acids, proteins, and their complexes. Tertiary structures can be introduced in both PDB and PDBx/mmCIF formats. The resultant scores are normalized in the range <0.0; 100.0>. The higher the score the better quality (i.e., the higher compatibility to the native).

> The core implementation ([`src/gsp/compute.py`](src/gsp/compute.py)) is based on Prof. Maciej Antczak's original tool: [github.com/mantczak/gsp](https://github.com/mantczak/gsp).

## Installation

The installation of the tool is straightforward and can be easily accomplished with the following ways:

### With Conda via creating a custom environment

**First Conda must be installed:** [official Conda installation guide](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html).

After successful installation of conda, the following commands must be executed:

```bash
conda create -n gsp-env python=3.8
conda activate gsp-env
pip install -r requirements.txt
```

### Without Conda

```bash
python3 -m pip install -r requirements.txt
```

## Quick start

```bash
# one model
python run_gsp.py -t target.pdb -m model.pdb -o results

# a folder of models, or a comma-separated list of models
python run_gsp.py -t target.cif -m models/ -o results
python run_gsp.py -t target.pdb -m m1.pdb,m2.pdb -o results -d 2,4,5,8 -j 4

# the same with heatmaps of the results
python run_gsp.py -t target.pdb -m models/ -o results -p
```

Example on the data shipped with the repository:

```bash
python run_gsp.py -t examples/RNA/R1107_D_1292119758_model-annotate_P1human.pdb \
                  -m examples/RNA/models -o results
```

### Options

```
 -t, --target <arg>          reference structure (PDB or PDBx/mmCIF file).
 -m, --models <arg>          3D model file, directory with models, or a comma-separated
                             list of model files.
 -o, --output <arg>          output root directory [default=gsp_output].
 -a, --central_atoms <arg>   residue central atom names (separated by ',') [default="CA,C1'"].
 -r, --sphere_radii <arg>    sphere radii considered (separated by ',')
                             [default: as in compute.py, 2.0-40.0].
 -d, --thresholds <arg>      RMSD-based cut-off(s) (separated by ',') [default=5.0].
 --keep_constant_radii       do not trim trailing radii with constant per-residue RMSD.
 --radii_tolerance <arg>     max-min difference below which a radius row is constant
                             [default=1e-6].
 -s, --save_structures       save all sphere substructures into independent PDB files.
 -j, --jobs <arg>            number of models processed in parallel [default=1].
 -p, --plots                 also draw heatmaps of the results.
 -q, --quiet                 suppress progress output.
```

### Trimming of constant radii

For large radii the sphere around every residue covers the whole molecule, so the local RMSD becomes identical for all residues and carries no local information. By default, such trailing radii are removed before the scores are computed:

- **single model** – the cut-off is determined from this model only,
- **set of models** (directory or comma-separated list) – one common cut-off is used for the whole set: the largest radius at which the per-residue RMSD still varies in *any* model.

Spheres are built on the reference structure, so the cut-off is determined mainly by the size of the target: it is the first radius at which the sphere around every residue covers the whole molecule. The set-wide rule guarantees that all models of a set are scored on the same radii. The cut-off used is stored in `gsp_run.json`. Use `--keep_constant_radii` to keep all radii.

### Plots

With `-p` / `--plots` the wrapper, after computing the scores, calls [`plot_gsp.py`](plot_gsp.py), which draws two kinds of heatmaps:

- **local RMSD of a model** (`<model>/<target>_<model>_<atom>-details_heatmap.png`) – sphere radii (rows) × residues, colour = local RMSD: blue below the RMSD threshold, gray at the threshold, red above it.
  - The title is the model name.
  - The global RMSD of the model is computed on all matched atoms after optimal superposition, without outlier rejection – the same value as PyMOL `align` with `cycles=0`; the values for all models are also saved in `<target>_global_RMSD.csv`.
  - The row below the map gives the gGSP (for every threshold), the global RMSD and the cut-off of constant radii.
- **rGSP of all models** (`<target>_<atom>_rGSP_heatmap.png`, one per threshold) – models (rows, sorted by gGSP, best on top) × residues, colour = rGSP (0–100); the title gives the cut-off of constant radii.

Example – local RMSD of model R1190TS035_1o of the RNA–protein complex 7YR6 (C1', `examples/RNAP`):

![Local RMSD heatmap](doc/heatmap-example.png)

To redraw them from existing results without recomputing, run the script directly:

```bash
python plot_gsp.py results/CR1117                 # PNG
python plot_gsp.py results/CR1117 --format pdf    # PDF / SVG
```

### Use from Python

```python
from run_gsp import run_gsp

res = run_gsp("target.pdb", "models/", output_dir="results", thresholds=[2.0, 5.0], plots=True)
res["ggsp"]["C1'"][5.0]   # {model: gGSP}
```

## Examples

All examples come from CASP15 and RNA-Puzzles.

| Example | Molecule | Format | Command |
|---|---|---|---|
| [`examples/RNA`](examples/RNA) | RNA (CASP15 R1107) | PDB | `python run_gsp.py -t examples/RNA/R1107_D_1292119758_model-annotate_P1human.pdb -m examples/RNA/models` |
| [`examples/protein`](examples/protein) | protein (CASP15 T1104) | PDB | `python run_gsp.py -t examples/protein/T1104-D1.pdb -m examples/protein/models -a CA -d 2.0` |
| [`examples/RNAP`](examples/RNAP) | RNA–protein complex (CASP15 R1190, PDB 7YR6) | PDB | `python run_gsp.py -t examples/RNAP/7yr6.pdb -m examples/RNAP/models` |
| [`examples/mmCIF`](examples/mmCIF) | RNA–protein complex (as above) | PDBx/mmCIF | `python run_gsp.py -t examples/mmCIF/7yr6.cif -m examples/mmCIF/models` |
| [`examples/trimming/CR1117`](examples/trimming/CR1117) | small RNA (CASP15 R1117), 5 models | PDB | `python run_gsp.py -t examples/trimming/CR1117/CR1117.pdb -m examples/trimming/CR1117/models` |
| [`examples/trimming/PZ21`](examples/trimming/PZ21) | RNA (RNA-Puzzles 21), 3 models | PDB | `python run_gsp.py -t examples/trimming/PZ21/PZ21.pdb -m examples/trimming/PZ21/models` |

The two `trimming` targets differ in size: for the small CR1117 the spheres of 38 and 40 Å cover the whole molecule around every residue, so both radii are removed (cut-off 36 Å); for the larger PZ21 every radius still carries local information and nothing is removed. Effect on gGSP (C1', 5 Å) for CR1117:

| Model | gGSP (trimmed, default) | gGSP (`--keep_constant_radii`) |
|---|---|---|
| CR1117_TS232_1 | 100.000 | 100.000 |
| CR1117_TS035_1 | 82.845 | 85.423 |
| CR1117_TS235_1 | 43.365 | 36.848 |
| CR1117_TS392_2 | 18.555 | 15.766 |
| CR1117_TS091_2 | 3.136 | 2.664 |

## Output

The resultant CSV files are generated for every reference 3D structure and each 3D model considered, in the following layout:

```
<output>/<target>/
├── <target>_<atom>_gGSP.csv          global ranking of all models
├── <target>_<atom>_rGSP.csv          per-residue neighborhood ranking of all models
├── <target>_<atom>_rGSP_heatmap.png  (with -p)
├── <target>_global_RMSD.csv          whole-molecule RMSD of every model
├── gsp_run.json                      parameters, trimming cut-off, per-model status
└── <model>/
    ├── <target>_<model>_<atom>-gGSP.csv
    ├── <target>_<model>_<atom>-rGSP.csv
    ├── <target>_<model>_<atom>-details.csv
    ├── <target>_<model>_<atom>-details_heatmap.png   (with -p)
    └── compute.log
```

For each native 3D structure and residue central atom used:
- a global ranking of 3D models considered is prepared (e.g., `R1107_D_1292119758_model-annotate_P1human_C1'_gGSP.csv`).
- a per-residue neighborhood ranking of 3D models considered is prepared (e.g., `R1107_D_1292119758_model-annotate_P1human_C1'_rGSP.csv`).

For every pair of (3D model, native 3D structure) and residue central atom used:
- a global (whole molecule) score is stored (e.g., `R1107_D_1292119758_model-annotate_P1human_R1107TS029_1_C1'-gGSP.csv`).
- a per-residue neighborhood scores are stored (e.g., `R1107_D_1292119758_model-annotate_P1human_R1107TS029_1_C1'-rGSP.csv`).
- a detailed matrix based on which the aforementioned scores were computed that includes local RMSD scores computed for every pair (residue along the chain, sphere radius) considered (e.g., `R1107_D_1292119758_model-annotate_P1human_R1107TS029_1_C1'-details.csv`). Moreover, for every sphere radius and every residue along the chain independently mean and standard deviation are also computed.

For thresholds other than 5.0 Å, file names are prefixed with the threshold (e.g., `2A_`, `2_5A_`).

Optionally on demand of the user, all sphere substructures considered can be also saved into independent files in the PDB format (`spheres/` subdirectories).

## Reference implementation

This tool is a fork of Prof. Maciej Antczak's original GSP implementation: [github.com/mantczak/gsp](https://github.com/mantczak/gsp).

## Citation

If you use GSP, please cite:

> Dziel D.A., Fidelis K., Westhof E., Antczak M., Szachniuk M. (2026)
> GSP: a multi-scale metric for evaluation of 3D RNA structure predictions.
> *Bioinformatics*, btag854 (advance access, published 23 November 2026).
> https://doi.org/10.1093/bioinformatics/btag854

```bibtex
@article{10.1093/bioinformatics/btag854,
    author = {Dziel, Dariusz Aleksander and Fidelis, Krzysztof and Westhof, Eric and Antczak, Maciej and Szachniuk, Marta},
    title = {GSP: a multi-scale metric for evaluation of 3D RNA structure predictions},
    journal = {Bioinformatics},
    pages = {btag854},
    year = {2026},
    month = {11},
    issn = {1367-4811},
    doi = {10.1093/bioinformatics/btag854},
    url = {https://doi.org/10.1093/bioinformatics/btag854},
}
```

### Reproducing the paper

The complete material used in the paper (benchmark of 4,599 models for 61 RNA-Puzzles and CASP15 targets, computed metrics and analysis scripts) is archived on Zenodo: [10.5281/zenodo.19608328](https://doi.org/10.5281/zenodo.19608328). The same snapshot is available in this repository under tag [`v1.0.0`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0) and branch [`paper/bioinformatics-2026`](https://github.com/mkdewe/gsp-lab/tree/paper/bioinformatics-2026):

| Path | Contents |
|---|---|
| [`data/finished/`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0/data/finished) | Reference structures and models for all targets |
| [`results/gsp/`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0/results/gsp) | gGSP, rGSP and details matrices for every model |
| [`results/lDDT/`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0/results/lDDT), [`results/INF_all/`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0/results/INF_all), [`results/other-metrics/`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0/results/other-metrics) | Reference metrics (lDDT, INF_all, RMSD, TM-score) |
| [`results/correlations/`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0/results/correlations) | Correlation analysis (Pearson, Spearman, Kendall) |
| [`gsp_compute.py`](https://github.com/mkdewe/gsp-lab/blob/v1.0.0/gsp_compute.py) | Batch GSP computation for the benchmark |
| [`gsp_correlation.py`](https://github.com/mkdewe/gsp-lab/blob/v1.0.0/gsp_correlation.py) | Correlation analysis and plots |
| [`src/utils/`](https://github.com/mkdewe/gsp-lab/tree/v1.0.0/src/utils) | Scripts computing reference metrics (INF via MC-Annotate, lDDT via OpenStructure, TM-score) |

## Acknowledgements

We thank Prof. Eric Westhof and Prof. Krzysztof Fidelis for sharing ideas and discussions.

## License

Copyright (c) 2017 PUT Bioinformatics Group, licensed under [MIT license](http://opensource.org/licenses/mit-license.php). See [`src/gsp/LICENSE`](src/gsp/LICENSE).
