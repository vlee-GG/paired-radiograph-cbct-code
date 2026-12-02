# Paired radiograph–CBCT: code and validation

Code and technical-validation evidence for 2,229 paired rabbit/mouse records: five physically acquired radiographs and one local CBCT crop per record. The imaging data and consolidated reuse metadata are being prepared for separate deposition in Zenodo. The pairs describe approximate local anatomical correspondence.

```text
scripts/       CBCT cropping and five-view retrieval programs
validation/
  release_qc/            Release checks and provenance
  coordinate_review/    Within-observer detector-centre repeatability
  multiview_retrieval/   Independent retrieval at five angles
  anatomical_review/    Blinded clinician review and author re-examination
```

## Imaging-data access

The version 1.0.0 imaging-data package is being prepared for deposition in Zenodo. Its access policy is open download under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The imaging package consists of one archive, `paired-radiograph-cbct-affine-corrected.zip` (49,858,770,102 bytes; 46.43 GiB). Extract it before running the programs and use the extracted `paired-radiograph-cbct/` directory as the dataset root. The archive contains 14,052 files: 11,145 DICOM radiographs, 2,229 local NIfTI crops, 335 source NIfTI volumes, 335 coordinate TXT files, seven metadata/documentation files and the root README.

Each crop stores qform and sform transforms that place it in the reference space of its source CBCT. Crop origins and retained dimensions remain available in `metadata/metadata.csv`. The affine correction preserves the stored voxels and intensity scaling.

The archive MD5 is `9b4fc76bafcb4675bec54857e398061b`. Verify individual imaging and coordinate files against the paths, byte sizes and SHA-256 values in `metadata/files.csv`. The current English dictionary is `metadata/data_dictionary.csv`. Keep linked observations together using `metadata/partition_units.csv`; `metadata/splits/` provides an example five-fold allocation.

Code is licensed under [MIT](LICENSE). Imaging data and [dataset-derived validation records](validation/DATA_LICENSE.txt) are licensed under CC BY 4.0.

## Run

Python 3.10+:

```bash
pip install -r scripts/requirements.txt
python scripts/five_view_retrieval.py --dataset /path/to/dataset --out /path/to/results
python scripts/cbct_cut_1.py --dataset /path/to/dataset --out /path/to/crops
```

The retrieval program uses the reorganized published dataset layout and fixed candidate sets in this repository. It recomputes image features and scores, using output outside the dataset. The cropping program accepts the published dataset through `--dataset`: it re-extracts the recorded voxel boxes as float32 NIfTI files and translates each coded spatial transform to the recorded crop origin, without overwriting files. These outputs preserve scaled source intensities and are not byte-identical copies of the quantized published crops. The acquisition-folder interface uses the same spatial-transform update. See `scripts/METHODS.md` for its coordinate and axis conventions.

The four validation directories contain protocols, inputs, per-record results and summaries. They replace validation evidence previously bundled in the imaging deposit. `release_qc/metadata_snapshot/` preserves the pre-consolidation tables for interpretation of frozen validation inputs. Current dataset metadata consolidate these fields into `metadata.csv` and `files.csv`. Scientific results are unchanged by relocation. Historical input fingerprints describe their recorded snapshots; current repository checksums are in `validation/MANIFEST_SHA256.txt`.

## Citation and fixed code release
Cite the dataset alongside the code/validation version used. The fixed code and validation snapshot is [v1.1.1](https://github.com/vlee-GG/paired-radiograph-cbct-code/releases/tag/v1.1.1).

