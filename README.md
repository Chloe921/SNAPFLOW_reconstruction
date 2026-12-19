# SNAPFLOW Reconstruction

MATLAB code for reconstructing intracranial vessel and blood flow images from SNAPFLOW MRI data.

[**Paper** · Han et al., *Magnetic Resonance in Medicine*](https://doi.org/10.1002/mrm.70615) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/42806868/)

The repository contains reconstruction examples for:

- SNAPFLOW integrated acquisition;
- conventional three-directional 3D phase-contrast (3D PC) MRI; and
- conventional SNAP imaging.

The code is intended for research use and method reproducibility. It is not
medical software and must not be used for clinical diagnosis or patient
management.

## Repository structure

```text
SNAPFLOW-reconstruction/
├── snapflow_recon.m       # SNAPFLOW reconstruction
├── PC_recon.m             # conventional 3D PC reconstruction
├── snap_recon.m           # conventional SNAP reconstruction
├── utils/                 # raw-data reader and reconstruction utilities
└── third_party/arrShow/   # multidimensional visualization dependency
```

No volunteer, patient, or raw MRI data are included.

## Requirements

- MATLAB R2025b (the version used for the reported reconstruction);
- MATLAB Image Processing Toolbox;
- a matching Philips `.list`/`.data` raw-data pair compatible with
  `utils/readraw_r5_acc.m`;
- sufficient memory for the selected 3D dataset.

Compatibility with other MATLAB releases, scanner software releases, raw-data
formats, and computing platforms has not been systematically evaluated.

## Input data

The reconstruction scripts prompt the user to select the `.list` member of a
matching Philips `.list`/`.data` raw-data pair. Both files must:

1. have the same filename stem; and
2. be stored in the same directory.

Example:

```text
raw_001.list
raw_001.data
```

Raw-data files are intentionally excluded from this repository.

## Usage

1. Download the repository and open MATLAB.

2. Navigate to the repository root.

3. Run the appropriate script:

   ```matlab
   snapflow_recon
   ```

   or:

   ```matlab
   PC_recon
   snap_recon
   ```

4. Select the appropriate `.list` file when prompted.

The scripts add the local `utils` and `third_party/arrShow` directories to the
MATLAB path automatically.

## Main reconstruction steps

The example pipeline includes:

- three-dimensional inverse Fourier reconstruction;
- sensitivity-weighted coil combination;
- PSIR-based SNAP-like reconstruction;
- large-slab/small-slab subtraction for ASL-like angiography;
- phase-difference reconstruction for PC velocity encoding; and
- slice-wise first-order two-dimensional background phase-plane correction.

The code reflects the reconstruction used for the associated feasibility study.
Users should verify acquisition ordering, array dimensions, velocity-encoding
settings, and phase-reference pairing before applying it to another protocol.

## Data privacy

Do not commit raw MRI data, DICOM files, reconstructed subject images, scan
logs, or files containing protected health information. The supplied
`.gitignore` excludes common imaging-data extensions, but repository owners
remain responsible for checking every commit.

## Third-party software

This repository includes
[arrShow](https://github.com/tsumpf/arrShow) for multidimensional MATLAB image
visualization. arrShow retains its original copyright notices and is distributed
under the Boost Software License 1.0. See
`third_party/arrShow/LICENSE_1_0.txt` and `THIRD_PARTY_NOTICES.md`.

Files retaining separate authorship or license notices are not relicensed by
the repository-level MIT License.

## Citation

If you use this code in your research, please cite the SNAPFLOW paper.

Han Z, Wen S, Chen Y, Li H, Sun H, Wu P, Chen Z, Zhao X. [SNAPFLOW: A Novel Integrated MRI Sequence for Simultaneous Intracranial Vessel and Blood Flow Assessment](https://doi.org/10.1002/mrm.70615). *Magnetic Resonance in Medicine*. 2027;97(2):516–528. [doi:10.1002/mrm.70615](https://doi.org/10.1002/mrm.70615).

## License

The SNAPFLOW-specific code in this repository is released under the MIT
License. Third-party components remain subject to their original copyright and
license terms. See `LICENSE` and `THIRD_PARTY_NOTICES.md`.

## Disclaimer

The software is provided as-is, without warranty. The authors do not guarantee
compatibility with all acquisitions or scanners. All outputs must be reviewed
and validated by qualified researchers before scientific interpretation.
