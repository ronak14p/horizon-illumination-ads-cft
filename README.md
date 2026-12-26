# Horizon illumination and holographic bulk reconstruction in AdS/CFT

**Ronak Patel** · [ORCID 0009-0000-8632-162X](https://orcid.org/0009-0000-8632-162X) · Avon Labs · 2026-12-26

[Read the paper](horizon-illumination-holographic-bulk-reconstruction-ads-cft.pdf) · [LaTeX source](horizon-illumination-holographic-bulk-reconstruction-ads-cft.tex) · [Data index](extracted_datasets/DATASET_INDEX.json) · [Verification results](QA.txt)

Could illuminating a black hole replay information as a three-dimensional world? This paper compares optical diffraction, scalar fields in anti-de Sitter space and quantum erasure recovery. A disk of radius R has a geometric wedge depth of R in vacuum AdS. A known, noiseless source can still be identified beyond that depth in the classical fitting experiment. The distinction matters when interpreting what a holographic boundary can encode.

## Reading guide

- Pages 2–4 compare source transfer, normalizable modes and vacuum wedge geometry. The propagating threshold is a property of the exact angular spectrum. The formal Fresnel multiplier alone is unitary.
- Pages 5–7 and 11 distinguish arbitrary masks, band-limited fields and a known on-axis spot. The matched noiseless study evaluates one center at a time with known transverse coordinates. No spatially unrestricted tomography, noisy experiment or literal CFT decoding is claimed.
- The three-qutrit threshold is the Cleve–Gottesman–Lo example. Every erasure is tested on all logical matrix units. Its access structure is independent of depth. The disk indicator in Figure 3 is computed from geometry separately from the heatmaps.
- Pages 8–10 use a static isotropic point lamp, solar temperature and local luminosity. The comparison luminosity neglects greybody factors. The AU case for M87* is inside the model horizon. The Hubble row is a de Sitter comparison. Missing fields are inapplicable.
- The [dataset catalog](extracted_datasets/DATASET_INDEX.json) describes the ten CSV files and their checksums. The synthetic data include transfer spectra, singular value extrema, disk loss and peak error sweeps, separation and bias calculations, channel outputs, SI and Planck quantities and scaling curves.

## Reproduce the calculations

The reference build used Linux, CPython 3.14.8, Tectonic 0.17.0, qpdf 12.4.2 and Poppler 26.10.0. Run the commands from the repository root. For a fresh Python environment, install the pinned dependencies first.

```sh
python3 -m venv .build/env
. .build/env/bin/activate
python3 -m pip install -r requirements.txt
```

For offline installation, add `--no-index --find-links /path/to/wheels` to the pip command and supply a matching wheel cache. The TeX build uses Tectonic's cached bundle. If the cache is empty, first run `tectonic horizon-illumination-holographic-bulk-reconstruction-ads-cft.tex` with network access to populate it.

### Offline verification

```sh
set -eu
mkdir -p .build
sha256sum -c SHA256SUMS.txt
python3 -I -B scripts/verify.py > .build/plain
cmp expected.txt .build/plain
python3 -I -B -O scripts/verify.py > .build/optimized
cmp expected.txt .build/optimized
bash scripts/build.sh
sha256sum -c SHA256SUMS.txt
```

The [verification script](scripts/verify.py) recomputes 16 artifacts in memory, compares their bytes against the files on disk and checks its output against [expected.txt](expected.txt). Use `--write` only to replace the baseline when revising the model. The [build script](scripts/build.sh) compiles the paper, checks the log and runs qpdf. The manifest covers the distribution except for the manifest itself. Build caches and local dependencies stay in `.build/`.

The checksums describe the reference environment. Floating-point rounding, fonts, rendering and the TeX bundle can affect byte comparisons on another system.

## License

Copyright © 2026 Ronak Patel, Avon Labs. The code and scripts use the [MIT License](https://opensource.org/license/mit). The manuscript, figures and data tables use [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE) for the terms.
