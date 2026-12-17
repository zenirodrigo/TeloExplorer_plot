# TeloExplorer_plot

**Publication-style telomere plots from quarTeT TeloExplorer output.**

![Python](https://img.shields.io/badge/Python-3.10%2B-8FC7A3) ![License](https://img.shields.io/badge/license-MIT-83B5D2)

TeloExplorer_plot reads the `.telo.info` table written by the TeloExplorer module of [quarTeT](https://github.com/aaranyue/quarTeT) and draws every chromosome or scaffold to scale, showing which ends carry a telomeric signal.

![Example plot](assets/example.png)

*Example drawn from the bundled synthetic table. No biological data are included.*

## Installation

```bash
git clone https://github.com/zenirodrigo/TeloExplorer_plot.git
cd TeloExplorer_plot
python -m pip install -r requirements.txt
```

It needs only numpy, pandas and matplotlib, and runs on servers without a graphical desktop.

## Quick start

Try the bundled example:

```bash
python teloexplorer_plot.py -i examples/synthetic.telo.info -o results/example
```

With your own data, use the `{prefix}.telo.info` file from quarTeT:

```bash
# First 27 sequences, in file order
python teloexplorer_plot.py -i quarTeT.telo.info -n 27 -o hap2_telomeres

# 30 longest sequences
python teloexplorer_plot.py -i quarTeT.telo.info -n 30 --sort length -o longest30
```

For fragmented assemblies, set `-n`: the figure grows taller with each sequence plotted.

## Options

| Option | Description | Default |
|---|---|---|
| `-i`, `--input` | TeloExplorer `.telo.info` file | `quarTeT.telo.info` |
| `-o`, `--output` | Output prefix, without extension | `telomere_landscape` |
| `-n`, `--number` | Plot only the first N sequences, after sorting (`0` = all) | `0` |
| `--sort` | `input` (file order), `length` (longest first) or `length-asc` | `input` |
| `--title` | Figure title | `Telomere landscape` |
| `--subtitle` | Figure subtitle | `Terminal repeat signatures \| quarTeT TeloExplorer` |

Colors are defined at the top of `teloexplorer_plot.py`.

## Output

| File | Content |
|---|---|
| `{output}.pdf`, `{output}.svg` | Vector figures with editable text |
| `{output}.png` | 400 dpi image |
| `{output}.csv` | Plotted sequences with lengths, telomere status and original repeat counts |

## Reading the figure

- **Pink:** telomeric signal at both ends.
- **Green:** signal at one end only.
- **Empty circle (L/R columns):** no signal at that end.
- **L and R** are the left and right ends of the FASTA sequence, not the p and q arms.
- **Marker size is fixed.** It does not represent the length of the telomeric array. Repeat counts are in the CSV.

## Input format

Seven tab-separated columns, with `#` comment lines ignored:

```text
# Chrid  chrlen  status  leftnum  leftdirection  rightnum  rightdirection
```

`status` is `both`, `left`, `right` or `no`. Keep the original tabs: the direction column is empty when an end has no signal.

## Citation

If you use this script, please cite this repository (see `CITATION.cff`) and quarTeT:

> Lin Y, Ye C, Li X, et al. quarTeT: a telomere-to-telomere toolkit for gap-free genome assembly and centromeric repeat identification. *Horticulture Research* 2023;10:uhad127. https://doi.org/10.1093/hr/uhad127

This is an independent tool, not affiliated with the quarTeT authors.

## License

[MIT](LICENSE)
