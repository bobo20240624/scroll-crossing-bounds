# How far would a mesh have to move to lose a crossing?

A read-only Python tool for the [Vesuvius Challenge](https://scrollprize.org/prizes).
It ranks places to inspect on a stored TIFXYZ grid. A positive record says
that a particular edge will still pierce a second cell if each vertex
coordinate changes by up to the reported bound. Both choices of diagonal
and a bilinear patch are covered. Changing the connectivity or masking a
vertex invalidates the premise.

[windcheck](https://github.com/joe-carr-data/windcheck) already detects
self-intersections and can produce repaired surfaces. The question here is
how much coordinate uncertainty a particular intersection provably survives.
A reviewer can prioritize a crossing that persists under half a voxel of
movement over one visible in just one triangle split. This tool neither
modifies the surface nor claims to recover the physical sheet.

![Certified regions and one grid map](review.png)

## Inspect the first result

Open [regions.csv](results/regions.csv). The first row points to PHerc1667
w041 on scan 20231117161658. Find the cell with top-left grid index
(row 183, column 255) and follow its right edge. It pierces the cell at
(row 187, column 256). The lower bound is **4063/4096 voxel per axis**.
An adjustment limited to half a voxel in each coordinate cannot remove
this crossing under the stated interpolation assumptions.

Rows and columns are zero-based stored-grid indices. The edge index runs
clockwise from the top, so 0 is top, 1 right, 2 bottom and 3 left. Every
JSON record names both cells and the edge. A region is a connected group
of records in which *both* cell positions are adjacent within one step
per axis, allowing the pair to swap order. Each CSV row shows its strongest
witness. Region counts are for planning review, not counts of physical defects.

## Reproduce on public data

Tested on Windows with CPython 3.13.3. In a fresh environment run the
following from this directory. The first benchmark fetches only the 24
files listed in [samples.json](samples.json), 8,695,197 bytes in total.
Every file is checked against a SHA-256 digest. Omit `--download` for an
offline rerun against that cache. Pick a new output directory each time.

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python benchmark.py --download --cache data --out run1
python benchmark.py --cache data --out run2
python audit.py data/PHerc1667 --verify results/PHerc1667.json
python stress.py data run1
```

For a local surface, use the directory containing `x.tif`, `y.tif`, `z.tif`
and `meta.json`. No network is used by these commands.

```sh
python audit.py path/to/surface.tifxyz --out my-report.json
python audit.py path/to/surface.tifxyz --verify my-report.json
python review.py my-report.json
```

To regenerate the figure, optionally install `matplotlib==3.11.2` and run
`python figure.py run1 my-review.png`. The figure uses only result metadata.

## Six public surfaces

| Sample | Valid cells | Either split | Both splits | Proved pairs | Review regions | Regions at 0.5 voxel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PHerc0009B | 58,177 | 0 | 0 | 0 | 0 | 0 |
| PHerc0139 | 108,313 | 16 | 13 | 13 | 1 | 0 |
| PHerc0172 | 385,047 | 0 | 0 | 0 | 0 | 0 |
| PHerc0211 | 21,957 | 0 | 0 | 0 | 0 | 0 |
| PHerc1447 | 78,330 | 4 | 4 | 4 | 1 | 0 |
| PHerc1667 | 129,858 | 638 | 559 | 552 | 66 | 23 |
| **Total** | **781,682** | **658** | **576** | **569** | **68** | **23** |

The control checks whether an open boundary segment intersects a closed
triangle, excluding parallel or coplanar cases. Both cells are tried as the
source. Both splits means each of the two global diagonal choices gave a
hit, possibly on different edges. These are our own controls on the same
candidate pairs. They are not results from windcheck or an official evaluator.

Of 11,977 nonincident pairs with overlapping boxes, 82 yielded a hit on just
one split. Seven more passed both split controls but did not get the stronger
certificate. An inconclusive result says nothing about whether those crossings
are real. The 569 certified pairs include **248** at a quarter voxel and
**83** at half a voxel. All half-voxel results came from one surface. These
six examples are a convenience sample. Do not extrapolate a failure rate.

Two complete local runs produced byte-identical JSON and CSV artifacts.
All nine tests passed. All positive records were replayed, including an
independent segment-triangle solve on each split. A fixed-seed stress run
checked 32 random sign perturbations at each reported bound, passing
18,208 cases on both splits. Those trials exercise the implementation.
[The proof](METHOD.md) gives the bound for the full continuous box.

## Applicability

* Uses 2-D float32 coordinate TIFFs in matching shapes. All three coordinates
  must be finite and nonnegative, following the [reference reader](https://github.com/ScrollPrize/villa/blob/f182f60bde294c50583515b7a1e97e44386af848/vc_reader/include/vc_reader/tifxyz.hpp).
  A 2-D `mask.tif` at integer scale is supported. Any zero in a block
  invalidates its vertex. PNG masks and multichannel masks are unsupported.
* Uses straight grid edges and a continuous fill inside each cell's convex
  hull. This includes the linear mode in [vc_reader](https://github.com/ScrollPrize/villa/blob/f182f60bde294c50583515b7a1e97e44386af848/vc_reader/src/vc_reader/tifxyz.py).
  A cubic or Hermite interpolant can overshoot. Do not transfer the guarantee
  to it. Changes to masks, clipping and resampling also need a new check.
* Only pairs of cells that share no grid vertex are considered. This is a
  sufficient test. It can miss tangencies, coincident faces, crossings inside
  both cells and contacts without a suitable separating direction. A report
  with no witnesses never certifies a clean mesh.
* The spatial index works in memory. Dense stacks and very large cells can
  produce many candidates. The verifier checks listed positive results only.
  Recompute the benchmark to validate counts or detect omissions.
* No CT signal was interpreted, no ink predictions were made, and no
  individual correction was validated by a papyrologist.

## Data and credit

[Public data portal and attribution](https://scrollprize.org/data#how-to-cite).
Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà,
Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson,
Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker,
W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*.
Vesuvius Challenge.

For legacy scans, data used in this analysis were obtained from
EduceLab-Scrolls. Parsons, S., Parker, C. S., Chapman, C., Hayashida, M.,
& Seales, W. B. (2023). [EduceLab-Scrolls, Verifiable Recovery of Text from
Herculaneum Papyri using X-ray CT](https://doi.org/10.48550/arXiv.2304.02084).

The input data remain subject to the [source terms](https://scrollprize.org/data#licenses),
including CC BY-NC 4.0 where applicable. No original TIFF or CT data are
included. OpenAI Codex prepared the implementation, analysis, tests and text.
No endorsement, upstream adoption or independent human validation is implied.

## License

The original code and accompanying documentation are available under the
[MIT license](LICENSE). The public input data retain their original terms.
See [samples.json](samples.json) for asset identifiers and checksums.
