# FastSpec HDF5 file formats

FastSpec documentation: [README](README.md) · [Input keywords](README_INPUT.md) · [HDF5 formats](README_HDF5.md) · [Changelog](CHANGELOG.md)

FastSpec reads line lists and NLTE departure coefficients from HDF5 files.
This page describes their content. How these files are given to the code is described under `LINES` in [README_INPUT.md](README_INPUT.md#lines).

| File | Written by | Group | Recognised by |
|---|---|---|---|
| Atomic line list (`.h5`) | `vald2hdf.py` | `/Lines` | `EL` dataset |
| Magnetic atomic line list (`.zh5`) | `vald2hdf.py --zeeman` | `/Lines` | `EL` and `JLO`, `JUP`, `GLO`, `GUP` datasets |
| Molecular line list (`.h5`) | `mol2hdf.py` | `/Lines` | no `EL` dataset |
| NLTE departure coefficients | `write_nlte.py` | `/NLTE` | position after an atomic line list in a `LINES` entry |

The file type is recognised from the content; the file name extension is not used.

## Conventions

- Each file holds one group. Every column of a table is a separate one-dimensional dataset, and all columns of a table have the same length.
- Dataset and attribute names are upper case.
- Strings, in attributes and in datasets, must be fixed-length ASCII; the converters write attribute strings null-terminated. FastSpec stops with an error on a variable-length string.
- Each dataset carries a `UNIT` attribute describing its content. FastSpec does not read it.
- The converters store `W` of a line list contiguous and uncompressed, and the other columns in chunks of 262144 rows with the shuffle filter and gzip level 4. FastSpec reads any storage layout.

## Line lists

### Attributes of `/Lines`

| Attribute | Type | Lists | Content |
|---|---|---|---|
| `NAME` | string | all | `atom` (`atom Zeeman` in `.zh5` files) for atomic lists; for molecular lists the molecule name of the FastSpec EOS, e.g. `CO`, `TiO`, `H2O` |
| `ID` | string | molecular | Species code in the Turbospectrum convention, e.g. `0608.012016` for <sup>12</sup>C<sup>16</sup>O |
| `ION` | int16 | molecular | Ionization stage of the molecule, 1 = neutral |
| `HFLAG` | int16 | atomic | 1 for a hydrogen line list, 0 otherwise |
| `WL_VAC` | int16 | all | 1 = vacuum wavelengths, 0 = air |
| `WMIN`, `WMAX` | float64 | all | First and last wavelength of the list (&Aring;) |
| `NL` | int32 | all | Number of lines |
| `FILE`, `PROVENANCE`, `DATE` | string | all | Input file name, source of the data, creation date |
| `FORMAT_VERSION` | string | all | `a-1.0` (atomic), `z-1.0` (magnetic), `m-1.1` (molecular) |

`NL`, `FILE`, `PROVENANCE`, `DATE` and `FORMAT_VERSION` are not read by FastSpec.

### Datasets of `/Lines`

| Dataset | Type | Lists | Content |
|---|---|---|---|
| `W` | float64 | all | Wavelength (&Aring;), air or vacuum according to `WL_VAC`, in ascending order |
| `E` | float32 | all | Excitation energy of the lower level (eV) |
| `LGGF` | float32 | all | log *gf* |
| `GRAD` | float32 | all | Radiative damping constant: log &gamma;<sub>rad</sub> in atomic lists, &gamma;<sub>rad</sub> in molecular lists (s<sup>-1</sup>) |
| `EL` | string | atomic | Element symbol |
| `ION` | int16 | atomic | Ionization stage, 1 = neutral |
| `GQST` | float32 | atomic | Stark damping constant in the VALD convention, log(&gamma;<sub>4</sub>/*N*<sub>e</sub>) at 10<sup>4</sup> K |
| `GVDW` | float32 | atomic | van der Waals damping constant in the VALD convention, log(&gamma;<sub>6</sub>/*N*<sub>H</sub>) at 10<sup>4</sup> K, or the ABO parameters packed as &sigma;.&alpha; |
| `JLO`, `JUP` | float32 | magnetic | *J* of the lower and upper level |
| `GLO`, `GUP` | float32 | magnetic | Land&eacute; factor of the lower and upper level, 99 = unknown or forbidden line |
| `ISOT` | int16 | atomic, optional | Isotope mass number, 0 = not given |

### Reading

- A list whose range `WMIN`-`WMAX` lies outside the synthesis range is skipped without reading its columns. Otherwise only the lines inside the range are read.
- Vacuum wavelengths are converted to air.
- Atomic lines of ionization stages above 5 are ignored.
- Damping constants: a negative `GQST` or `GVDW` and an atomic `GRAD` between 0 and 20 are logarithms. Other positive values are the constants themselves, except `GVDW` above 10, which holds the ABO cross-section &sigma; (integer part, in units of *a*<sub>0</sub><sup>2</sup>) and velocity exponent &alpha; (fractional part). A zero value, or a non-positive `GRAD`, selects an approximation. Molecular lists carry radiative damping only (see `MOLBRD` and `VWMOL` in [README_INPUT.md](README_INPUT.md#h2brd-molbrd-vwmol)).
- A magnetic line with `GLO` or `GUP` equal to 99 is not split.
- The gf value of a line with a non-zero `ISOT` is multiplied by the fraction of that isotope (see [`LINES`](README_INPUT.md#lines) and [`ISOTOPE`](README_INPUT.md#isotope) in README_INPUT.md).
- A list with `HFLAG` = 1 must be the first `LINES` entry.

## NLTE departure coefficients

A file of departure coefficients belongs to one line list and one model atmosphere. All indices are 1-based.
Departure coefficients are prepare by the user from their own calculations or grids. We supply an example script `write_nlte.py` that illustrates writing departure coefficients.
An example is `examples/lines/VALD_all_500-600_nlte_Na.h5`, used by `examples/nlte-synthesis`, with Na I departure coefficients interpolated from the pySME NLTE grid.

The departure coefficients of an element are given either on a grid of abundance values (`NABU` > 1) or for a single abundance value (`NABU` = 1). FastSpec interpolates a grid to the abundance of the element in the synthesis. For a single abundance value no interpolation is done: the departure coefficients are used as they are.

### Attributes of `/NLTE`

| Attribute | Type | Content |
|---|---|---|
| `FORMAT_VERSION` | string | `nlte-1.0` |
| `NLINE`, `NLEV`, `NROW`, `NDEP`, `NELEM` | int32 | Numbers of lines, levels, rows of `B`, model layers and elements |
| `LINELIST` | string | Name of the line-list file, without directory |
| `LINELIST_NL` | int32 | Number of lines in the line-list file |
| `LINELIST_SIZE` | int64 | Size of the line-list file (bytes) |
| `AFE_MODEL` | float64 | Fe abundance of the model header, log(*N*<sub>Fe</sub>/*N*<sub>tot</sub>) |

### Datasets of `/NLTE`

| Dataset | Type | Length | Content |
|---|---|---|---|
| `LINE` | int32 | `NLINE` | Record number of the line in the line-list file, in ascending order |
| `W` | float64 | `NLINE` | Wavelength of the line (&Aring;), as in the line list |
| `LLO`, `LUP` | int32 | `NLINE` | Lower and upper level of the line (index of the level) |
| `EL` | string | `NLEV` | Element of the level |
| `ION` | int16 | `NLEV` | Ionization stage of the level, 1 = neutral |
| `IELEM` | int32 | `NLEV` | Element of the level (index into `ELEMENT`) |
| `IROW` | int32 | `NLEV` | First row of the level in `B` |
| `ELEMENT` | string | `NELEM` | Element symbol |
| `NABU` | int32 | `NELEM` | Number of abundance nodes of the element |
| `IABU` | int32 | `NELEM` | First node of the element in `ABU` |
| `ABUND_MODEL` | float64 | `NELEM` | Abundance of the element in the model header |
| `ABU` | float64 | sum of `NABU` | Abundance nodes, ascending for each element |
| `B` | float32 | `NROW` &times; `NDEP` | Departure coefficients *b* = *n*<sub>NLTE</sub>/*n*<sub>LTE</sub> > 0, layers from the top of the atmosphere; row `IROW(l)+a-1` holds level *l* at abundance node *a* |
| `TEMP`, `RHOX` | float64 | `NDEP` | Temperature (K) and column mass (g cm<sup>-2</sup>) of the model layers |

Abundances are log(*N*<sub>X</sub>/*N*<sub>tot</sub>), as in FastSpec. `B` has the shape (`NROW`, `NDEP`) as listed by h5py and h5dump, and is read as `B(NDEP, NROW)` in Fortran.

### Reading

- The run stops unless `LINELIST_NL` and `LINELIST_SIZE` match the line-list file. A different `LINELIST` name gives a warning.
- `NDEP` must equal the number of model layers, or exceed it by one when FastSpec drops the top layer of the model. `TEMP` and `RHOX` must agree with the model to 10<sup>-4</sup> (relative); `RHOX` is not checked with `HYDROSTAT=1`.
- The wavelength (to 10<sup>-3</sup> &Aring;) and the species of both levels must agree with the line in the list.
- A warning is printed if `AFE_MODEL` differs from the Fe abundance of the model by more than 0.01 dex.
- For two or more abundance nodes, log *b* is interpolated to the abundance of the element in the synthesis: not-a-knot cubic spline for four or more nodes, linear for two or three. Outside the nodes the end node is used, with a warning. With depth-dependent abundances, the model header abundance is used for departure coefficient interpolation.
- For a single abundance node, no interpolation is done and the departure coefficients are used as they are.
- Lines without an entry in `LINE` are computed in LTE.
- In a file for a hydrogen list, each level stands for all sublevels of one principal quantum number *n*, and each line is a whole *n*<sub>lo</sub> &rarr; *n*<sub>up</sub> transition. The departure coefficients change the line opacity and source function; the hydrogen bound-free opacity stays LTE.
